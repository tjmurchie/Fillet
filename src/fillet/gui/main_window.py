"""Fillet main application window — MEGAN7-style aDNA browser."""
from __future__ import annotations

import hashlib
import math
import json
from pathlib import Path
from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QTreeWidget, QTreeWidgetItem, QTableWidget, QTableWidgetItem,
    QListWidget, QListWidgetItem,
    QDockWidget, QLabel, QComboBox, QFrame, QSizePolicy,
    QPushButton, QToolBar, QFileDialog, QMessageBox,
    QScrollArea, QHeaderView, QAbstractItemView,
    QStackedWidget, QTextEdit, QApplication,
    QCheckBox, QProgressBar, QLineEdit,
    QShortcut, QSpinBox, QDoubleSpinBox, QInputDialog, QMenu, QAction,
    QDialog, QDialogButtonBox, QFormLayout, QGroupBox, QTabWidget,
    QPlainTextEdit, QSplitter, QTabBar, QToolButton, QSlider,
)
from qtpy.QtGui import (
    QIcon, QPixmap, QPainter, QColor, QBrush, QPen,
    QFont, QKeySequence, QDesktopServices, QTextDocument,
)
from qtpy.QtCore import Qt, QSize, QRect, QPoint, QSettings, Signal, QTimer, QUrl, QObject, QThread, QEvent

from .explainer_widgets import ExplainerButton, ExplainerHub, attach_explainer, explainer_label   # W41a
from fillet.authenticity_spokes import worst_sample_tier_and_badge
from fillet.tier_symbols import html_glyph as _tier_html_glyph  # noqa: F401
from fillet import tier_symbols as _tier_symbols_mod
from fillet.authenticity_spokes import (
    TIER_SHORT as _TIER_SHORT, TIER_GLYPHS as _TIER_GLYPHS, TIER_LEGACY_NOTE as _TIER_LEGACY_NOTE,
    tier_legend_text as _tier_legend_text, tier_tooltip_text as _tier_tooltip_text,
    tier_fraction_text as _tier_fraction_text,
    terminal_damage_summary, peak_rate_text, mean_damage_score_text,
)
from fillet.sim_colors import (
    SIM_FP_MODERATE_SPECIES as _FP_MODERATE_SPECIES_HEX,
    SIM_FP_MODERATE_ANCESTRAL as _FP_MODERATE_ANCESTRAL_HEX,
    SIM_FP_SEVERE_SPECIES as _FP_SEVERE_SPECIES_HEX,
    SIM_FP_SEVERE_ANCESTRAL as _FP_SEVERE_ANCESTRAL_HEX,
    SIM_TP_EXACT as _TP_EXACT_HEX,
    SIM_TP_CONSERVATIVE as _TP_CONSERVATIVE_HEX,
    SIM_PTP as _PTP_HEX,
    SIM_NEAR_TP as _NEAR_TP_HEX,
)


# ─── Colour scheme ────────────────────────────────────────────────────────────
C_BG      = QColor("#0d1220")   # deep navy — logo background
C_PANEL   = QColor("#131a28")   # slightly lighter navy — panel surfaces
C_BORDER  = QColor("#2c3a4a")   # blue-grey border
C_TEXT    = QColor("#e6edf3")   # near-white text
C_DIM     = QColor("#7890a0")   # muted blue-grey — empty/unclassified nodes
C_BLUE    = QColor("#3498e0")   # logo blue (mammoth / left DNA strand)
C_GREEN   = QColor("#50b840")   # logo green (plant / upper DNA strand)
C_YELLOW  = QColor("#c8a010")   # logo gold (chanterelle mushroom)
C_ORANGE  = QColor("#e08028")   # logo orange (ant / fish highlight accents)
C_RED     = QColor("#e03838")   # logo red (Amanita mushroom cap)
C_PURPLE  = QColor("#20c0b0")   # logo teal (right DNA strand / teal fish)

# --simulation "colour by simulation truth" mode -- a dedicated palette, not
# reusing the logo colours above. Computed (not hand-picked) via the dataviz
# skill's categorical-color method: OKLCH lightness/chroma bands, then
# validated for CVD (protan/deutan) and normal-vision separation against this
# app's real tree-canvas surface (C_BG "#0d1220"), all-pairs, using a Python
# port of the skill's validator (no node runtime available here). Full report
# logged in project_pending_decisions.md item 24.
#
# The prior palette had a real, undocumented collision: SIM_FP_MODERATE_ANCESTRAL
# (#ffe066) and SIM_FP_SEVERE_ANCESTRAL (#e8c547) were both yellow, sitting right
# next to SIM_NEAR_TP's yellow-green (#a8c93a) -- exactly the "too similar to tell
# apart" complaint. This palette re-derives every slot from scratch instead of
# patching individual hexes.
#
# Six macro families, each validated all-pairs on the real dark surface:
#   green (TP_exact/TP_conservative/pTP, one hue, ordinal light->dark: pTP is
#     the darkest/most desaturated step, matching "pTP is a darker, more
#     muted ancestor call" -- TP_exact/TP_conservative are lighter,
#     more saturated steps of the SAME hue, not a hue change)
#   near_TP: its own yellow-green hue, distinct from both the TP-green and the
#     FP-orange families. Note: near_TP cannot clear the full CVD/normal-vision
#     floor against BOTH its green and orange neighbors simultaneously -- it sits
#     mathematically between them by semantic necessity (right genus, wrong
#     species -- literally "between good and off-lineage"), so a color exactly
#     between two well-separated hues is bounded in how far it can sit from
#     either. Documented tradeoff, not an oversight; mitigated by the same
#     secondary encoding (legend, hover tooltips, node labels) the skill
#     requires for its own floor-band pairs.
#   FP_moderate (orange) / FP_severe (red), each split ordinal light->dark into
#     ancestral (lighter/less saturated -- a vaguer wrong call) vs species
#     (darker/more saturated -- a concrete wrong-organism claim, the real
#     severity signal)
#   TN: a blue-violet, deliberately OUTSIDE the green-yellow-orange-red
#     spectrum entirely (an earlier grey-green candidate collided with the
#     green family on exactly the same axis the original palette already
#     got wrong) -- reads as "a different kind of good," never confusable
#     with the correctness gradient.
#   unclassified: unchanged, reuses the existing C_DIM ("no evidence" grey) --
#     deliberately exempt from the chroma-floor check like a status/structural
#     color, not a real categorical competitor for hue-identity space.
SIM_TP_EXACT         = QColor(_TP_EXACT_HEX)         # brightest/most saturated green -- exact species match
SIM_TP_CONSERVATIVE  = QColor(_TP_CONSERVATIVE_HEX)  # mid green -- true taxon below species, call stops at parent species
SIM_PTP              = QColor(_PTP_HEX)              # darkest/most desaturated green -- correct ancestor call
SIM_NEAR_TP          = QColor(_NEAR_TP_HEX)          # distinct yellow-green hue -- right genus, wrong species
SIM_FP_MODERATE      = QColor(_FP_MODERATE_SPECIES_HEX)   # orange -- off-lineage, same order/class (alias of _SPECIES below)
SIM_FP_SEVERE        = QColor(_FP_SEVERE_SPECIES_HEX)     # red -- genuinely wrong, different phylum/kingdom (alias of _SPECIES below)
# Call-specificity sub-split of FP_moderate/FP_severe (fp_specificity()): does the
# CALL ITSELF make a concrete organism claim (species-rank) or a vague one
# (ancestor-rank)? Species = darker/more saturated step of the same hue as its
# parent category (the real severity signal); ancestral = lighter/less
# saturated step (milder -- no one could misread a vague ancestor call as a
# specific organism). Both consumers of this split (simulation_explorer.py's
# Scorecard, and item 18 #1's tree-coloring mode via _SIM_CATEGORY_COLORS
# below) key off these same four values now.
SIM_FP_MODERATE_SPECIES   = QColor(_FP_MODERATE_SPECIES_HEX)
SIM_FP_MODERATE_ANCESTRAL = QColor(_FP_MODERATE_ANCESTRAL_HEX)
SIM_FP_SEVERE_SPECIES     = QColor(_FP_SEVERE_SPECIES_HEX)
SIM_FP_SEVERE_ANCESTRAL   = QColor(_FP_SEVERE_ANCESTRAL_HEX)
SIM_TN           = QColor("#4c53a8")   # blue-violet -- correctly-recognized PCR duplicate, deliberately outside the TP/FP hue spectrum
SIM_UNCLASSIFIED = C_DIM               # no call reached this read at all

_SIM_CATEGORY_COLORS = {
    "TP_exact": SIM_TP_EXACT,
    "TP_conservative": SIM_TP_CONSERVATIVE,
    "pTP": SIM_PTP,
    "near_TP": SIM_NEAR_TP,
    "FP_moderate": SIM_FP_MODERATE,
    "FP_severe": SIM_FP_SEVERE,
    "TN": SIM_TN,
    "unclassified": SIM_UNCLASSIFIED,
    # fp_specificity variants (item 18 #1) -- looked up first by tree-node
    # coloring when a node has a dominant specificity; base FP_moderate/
    # FP_severe above stay as the fallback for nodes/older data with no
    # specificity split available.
    "FP_moderate_species": SIM_FP_MODERATE_SPECIES,
    "FP_moderate_ancestral": SIM_FP_MODERATE_ANCESTRAL,
    "FP_severe_species": SIM_FP_SEVERE_SPECIES,
    "FP_severe_ancestral": SIM_FP_SEVERE_ANCESTRAL,
}

# Tree-panel-specific color overrides (can differ from main panel theme)
# apply_tree_style() mutates these; tree_graphics.py imports and uses them.
C_TREE_BG   = QColor("#0d1220")
C_TREE_TEXT = QColor("#e6edf3")
C_TREE_DIM  = QColor("#7890a0")

# Simulation-truth colour modes: self-explanatory labels (internal keys "simulation" / "simulation_flat" and the
# saved QSettings values are unchanged).
SIM_LABEL_PIE = "Simulation truth (pie per node)"
SIM_LABEL_FLAT = "Simulation truth (dominant outcome)"
SIM_TIP_PIE = ("Grades the simulated reads called at each node against ground truth. A node whose reads have "
               "mixed outcomes is drawn as a pie of the proportions.")
SIM_TIP_FLAT = ("Same grading, but every node is ONE flat colour: the outcome of most of its called reads "
                "(no pies).")

# Sample colours follow the logo's visual circuit: blue → teal → green → orange
# → gold → red, then lighter muted variants for samples 7-12.
SAMPLE_PALETTE = [
    QColor("#3498e0"),   # logo blue
    QColor("#20c0b0"),   # logo teal
    QColor("#50b840"),   # logo green
    QColor("#e08028"),   # logo orange
    QColor("#c8a010"),   # logo gold
    QColor("#e03838"),   # logo red
    QColor("#6ab8ec"),   # light blue
    QColor("#78d490"),   # light green
    QColor("#f0a858"),   # light orange
    QColor("#50d0c0"),   # light teal
    QColor("#a8c840"),   # yellow-green
    QColor("#e88888"),   # light red
]

# Per-node overlay palette — 8 distinct colors for multi-node inspector overlay
OVERLAY_PALETTE: List[str] = [
    "#4e9fd5",  # sky blue
    "#e06840",  # coral
    "#50b840",  # green
    "#e0c040",  # gold
    "#a060d0",  # purple
    "#d05080",  # pink
    "#40c8c0",  # teal
    "#c09040",  # amber
]

# ─── Colour themes ────────────────────────────────────────────────────────────
# Each theme mutates the QColor singletons above in-place, so imported
# references in tree_graphics.py etc. see the change without re-import.

THEMES: Dict[str, dict] = {
    "Dark Navy": {
        "C_BG":    "#0d1220", "C_PANEL": "#131a28",
        "C_BORDER":"#2c3a4a", "C_TEXT":  "#e6edf3", "C_DIM": "#7890a0",
        "qt_window":"#1c1c2a", "qt_base": "#16161f", "qt_alt": "#23233a",
        "qt_tip":  "#2c2c3e", "qt_btn":  "#2c2c3e",
        "qt_high": "#0078d7", "qt_text": "#dcdce0",
    },
    "Dark Graphite": {
        "C_BG":    "#1e1e1e", "C_PANEL": "#252526",
        "C_BORDER":"#4a4a4a", "C_TEXT":  "#d4d4d4", "C_DIM": "#858585",
        "qt_window":"#252526", "qt_base": "#1e1e1e", "qt_alt": "#2a2a2b",
        "qt_tip":  "#3c3c3c", "qt_btn":  "#3c3c3c",
        "qt_high": "#007acc", "qt_text": "#d4d4d4",
    },
    "Solarized Dark": {
        "C_BG":    "#002b36", "C_PANEL": "#073642",
        "C_BORDER":"#586e75", "C_TEXT":  "#eee8d5", "C_DIM": "#93a1a1",
        "qt_window":"#073642", "qt_base": "#002b36", "qt_alt": "#073642",
        "qt_tip":  "#0a4555", "qt_btn":  "#0a4555",
        "qt_high": "#268bd2", "qt_text": "#eee8d5",
    },
    "Dracula": {
        "C_BG":    "#282a36", "C_PANEL": "#313244",
        "C_BORDER":"#44475a", "C_TEXT":  "#f8f8f2", "C_DIM": "#8f9bc7",   # W33: #6272a4 was 2.6:1 on the panel
        "qt_window":"#313244", "qt_base": "#282a36", "qt_alt": "#343645",
        "qt_tip":  "#3c3e4e", "qt_btn":  "#44475a",
        "qt_high": "#bd93f9", "qt_text": "#f8f8f2",
    },
    "Light Classic": {
        "C_BG":    "#ffffff", "C_PANEL": "#f5f7fa",
        "C_BORDER":"#d0d7de", "C_TEXT":  "#24292f", "C_DIM": "#6e7781",
        "qt_window":"#f0f2f5", "qt_base": "#ffffff", "qt_alt": "#f6f8fa",
        "qt_tip":  "#fffbe6", "qt_btn":  "#eaeef2",
        "qt_high": "#0969da", "qt_text": "#24292f",
    },
    "Solarized Light": {
        "C_BG":    "#fdf6e3", "C_PANEL": "#eee8d5",
        "C_BORDER":"#cdc9bc", "C_TEXT":  "#073642", "C_DIM": "#657b83",   # W33: #93a1a1 was 2.6:1 on the page
        "qt_window":"#eee8d5", "qt_base": "#fdf6e3", "qt_alt": "#f4efdc",
        "qt_tip":  "#fdf6e3", "qt_btn":  "#e5dfc8",
        "qt_high": "#268bd2", "qt_text": "#073642",
    },
}

# Theme used on a fresh profile (no saved display/theme). A saved choice always wins (W33).
DEFAULT_THEME = "Solarized Dark"

# Per-panel tree view style presets — override C_TREE_BG/TEXT/DIM independent of main theme.
_TREE_STYLES: Dict[str, Optional[dict]] = {
    "Auto (match theme)": None,
    "White":             {"bg": "#ffffff", "text": "#24292f", "dim": "#6e7781"},
    "Light grey":        {"bg": "#f0f2f5", "text": "#24292f", "dim": "#6e7781"},
    "Dark navy":         {"bg": "#0d1220", "text": "#e6edf3", "dim": "#7890a0"},
    "Dark graphite":     {"bg": "#1e1e1e", "text": "#d4d4d4", "dim": "#858585"},
}


def apply_theme(name: str) -> None:
    """Mutate the module-level QColor singletons to match the named theme and update Qt palette."""
    t = THEMES.get(name, THEMES[DEFAULT_THEME])
    C_BG.setNamedColor(t["C_BG"])
    C_PANEL.setNamedColor(t["C_PANEL"])
    C_BORDER.setNamedColor(t["C_BORDER"])
    C_TEXT.setNamedColor(t["C_TEXT"])
    C_DIM.setNamedColor(t["C_DIM"])
    # Default: tree panel follows main theme (apply_tree_style may override afterward)
    C_TREE_BG.setNamedColor(t["C_BG"])
    C_TREE_TEXT.setNamedColor(t["C_TEXT"])
    C_TREE_DIM.setNamedColor(t["C_DIM"])

    from qtpy.QtWidgets import QApplication
    from qtpy.QtGui import QPalette
    app = QApplication.instance()
    if app is None:
        return
    pal = QPalette()
    pal.setColor(QPalette.Window,          QColor(t["qt_window"]))
    pal.setColor(QPalette.WindowText,      QColor(t["qt_text"]))
    pal.setColor(QPalette.Base,            QColor(t["qt_base"]))
    pal.setColor(QPalette.AlternateBase,   QColor(t["qt_alt"]))
    pal.setColor(QPalette.ToolTipBase,     QColor(t["qt_tip"]))
    pal.setColor(QPalette.ToolTipText,     QColor(t["qt_text"]))
    pal.setColor(QPalette.Text,            QColor(t["qt_text"]))
    pal.setColor(QPalette.Button,          QColor(t["qt_btn"]))
    pal.setColor(QPalette.ButtonText,      QColor(t["qt_text"]))
    pal.setColor(QPalette.BrightText,      QColor("#ff6464"))
    pal.setColor(QPalette.Link,            QColor("#4fc3f7"))
    pal.setColor(QPalette.Highlight,       QColor(t["qt_high"]))
    pal.setColor(QPalette.HighlightedText, QColor("#ffffff"))
    pal.setColor(QPalette.Mid,             QColor(t["qt_btn"]))
    pal.setColor(QPalette.Shadow,          QColor("#000000"))
    app.setPalette(pal)


def apply_tree_style(style: str, theme_name: str = DEFAULT_THEME) -> None:
    """Mutate C_TREE_BG/TEXT/DIM to reflect the chosen tree-panel style.

    Call this after apply_theme() so overrides take effect.
    'Auto (match theme)' syncs to whatever the main theme set.
    """
    ts = _TREE_STYLES.get(style)
    if ts is None:
        # Auto: re-sync from main theme (apply_theme already did this, nothing extra needed)
        t = THEMES.get(theme_name, THEMES[DEFAULT_THEME])
        C_TREE_BG.setNamedColor(t["C_BG"])
        C_TREE_TEXT.setNamedColor(t["C_TEXT"])
        C_TREE_DIM.setNamedColor(t["C_DIM"])
    else:
        C_TREE_BG.setNamedColor(ts["bg"])
        C_TREE_TEXT.setNamedColor(ts["text"])
        C_TREE_DIM.setNamedColor(ts["dim"])


RANK_ORDER = [
    "no rank", "root", "superkingdom", "kingdom", "subkingdom", "infrakingdom",
    "superphylum", "phylum", "subphylum", "infraphylum", "superclass", "class",
    "subclass", "infraclass", "cohort", "superorder", "order", "suborder",
    "infraorder", "parvorder", "superfamily", "family", "subfamily", "tribe",
    "subtribe", "genus", "subgenus", "section", "subsection",
    "species group", "species subgroup", "species", "subspecies",
    "varietas", "forma", "strain",
]


def _after(owner, ms: int, fn) -> None:
    """``QTimer.singleShot`` that cannot outlive *owner*: the one-shot timer is a child of the owner, so it is deleted
    with it (and stopped by the main window's closeEvent), never calling into a half-destroyed window. A bare
    ``singleShot(ms, lambda: self....)`` that fires after the window was deleted raises RuntimeError inside a Qt slot,
    which PyQt5 turns into abort()."""
    t = QTimer(owner)
    t.setSingleShot(True)
    t.timeout.connect(fn)
    t.timeout.connect(t.deleteLater)
    t.start(int(ms))


def _apply_colour_mode_fallback(owner, combo) -> None:
    """Never leave the tree on a colour mode with no data in this file.

    If the selected Colour-by entry is disabled (e.g. a saved 'Simulation
    truth' preference opened on a file without simulation rows, which would
    paint every node grey), switch to 'tier' and remember the preference in
    ``owner._color_fallback_from`` so it is neither persisted away nor lost:
    it is restored when a file that supports it is opened. A manual choice
    (``_on_color_by_changed`` outside a fallback) clears the memory."""
    model = combo.model()

    def _enabled(i: int) -> bool:
        it = model.item(i) if hasattr(model, "item") else None
        return it.isEnabled() if it is not None else True

    pref = getattr(owner, "_color_fallback_from", None)
    if pref:
        pi = combo.findData(pref)
        if pi >= 0 and _enabled(pi):                     # a file supporting it is open again: restore
            owner._color_fallback_applying = True
            try:
                combo.setCurrentIndex(pi)
            finally:
                owner._color_fallback_applying = False
            owner._color_fallback_from = None
            return
    cur = combo.currentIndex()
    if cur >= 0 and not _enabled(cur):
        ti = combo.findData("tier")
        if ti >= 0 and _enabled(ti):
            owner._color_fallback_from = pref or combo.itemData(cur)
            owner._color_fallback_applying = True
            try:
                combo.setCurrentIndex(ti)               # fires _on_color_by_changed -> tree + legend
            finally:
                owner._color_fallback_applying = False


def _rank_idx(rank: str) -> int:
    try:
        return RANK_ORDER.index(rank or "")
    except ValueError:
        return -1  # "clade", etc. — treated as too broad


def _support_color(flags: list, hard_reads: int) -> QColor:
    if hard_reads <= 0:
        return C_BORDER
    # "phylo_isolated" removed: relic_lca.py's summarize_assignments() never
    # writes that flag (same dead-flag finding fixed in tree_graphics.py) --
    # low_read_support is the only real flag this check ever caught.
    if "low_read_support" in flags:
        return C_RED
    if "conflicted_reads_present" in flags or "incongruent_with_dominant" in flags:
        return C_ORANGE
    if hard_reads >= 100:
        return C_GREEN
    if hard_reads >= 10:
        return C_YELLOW
    return C_ORANGE


def _node_radius(reads: int, max_reads: int, r_min: int = 5, r_max: int = 14) -> int:
    if max_reads <= 0 or reads <= 0:
        return r_min
    return int(r_min + (r_max - r_min) * math.sqrt(reads) / math.sqrt(max_reads))


def _make_node_icon(reads: int, max_reads: int, color: QColor,
                    by_sample: Dict[str, int],
                    sample_colors: Dict[str, QColor],
                    size: int = 28) -> QPixmap:
    pm = QPixmap(size, size)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    r = _node_radius(reads, max_reads, r_min=4, r_max=size // 2 - 2)
    cx, cy = size // 2, size // 2
    rect = QRect(cx - r, cy - r, r * 2, r * 2)

    sample_counts = [(sid, cnt) for sid, cnt in by_sample.items() if cnt > 0]
    if len(sample_counts) <= 1 or not sample_colors:
        p.setBrush(QBrush(color))
        p.setPen(QPen(color.darker(140), 1))
        p.drawEllipse(rect)
    else:
        total = sum(cnt for _, cnt in sample_counts)
        angle = 90 * 16
        for sid, cnt in sample_counts:
            span = int(round(360 * 16 * cnt / total))
            sc = sample_colors.get(sid, color)
            p.setBrush(QBrush(sc))
            p.setPen(QPen(Qt.NoPen))
            p.drawPie(rect, angle, span)
            angle += span
        p.setBrush(Qt.NoBrush)
        p.setPen(QPen(color.darker(140), 1))
        p.drawEllipse(rect)
    p.end()
    return pm


# ─── Tree widget ──────────────────────────────────────────────────────────────

class TaxonTreeItem(QTreeWidgetItem):
    def __init__(self, node: dict, parent=None):
        super().__init__(parent)
        self.node = node
        self.taxid = str(node.get("taxid", ""))
        self._reads = int((node.get("metrics") or {}).get("hard_reads") or 0)
        self._wt = float((node.get("metrics") or {}).get("weighted_reads") or 0)

    def reads(self) -> int:
        return self._reads

    def weighted(self) -> float:
        return self._wt


class TaxonTreeWidget(QTreeWidget):
    node_selected = Signal(dict)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setColumnCount(4)
        self.setHeaderLabels(["Taxon", "Rank", "Reads", "Weighted"])
        self.setAlternatingRowColors(True)
        self.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.setUniformRowHeights(False)
        self.setAnimated(True)
        self.setIconSize(QSize(28, 28))
        self.header().setSectionResizeMode(0, QHeaderView.Stretch)
        self.header().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.header().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        self.header().setSectionResizeMode(3, QHeaderView.ResizeToContents)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.itemSelectionChanged.connect(self._on_selection)
        self._items: Dict[str, TaxonTreeItem] = {}
        self._max_reads = 1
        self._sample_colors: Dict[str, QColor] = {}

    def load_tree(self, tree: dict, samples: List[str]) -> None:
        self.clear()
        self._items.clear()
        self._sample_colors = {sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, sid in enumerate(samples)}
        self._max_reads = max(1, _max_reads_in_tree(tree))
        root_item = self._build_item(tree, None)
        if root_item:
            self.addTopLevelItem(root_item)
            self._auto_expand(root_item)

    def _build_item(self, node: dict, parent: Optional[QTreeWidgetItem]) -> Optional[TaxonTreeItem]:
        reads = int((node.get("metrics") or {}).get("hard_reads") or 0)
        item = TaxonTreeItem(node, parent)
        self._items[str(node.get("taxid", ""))] = item
        flags = node.get("flags") or []
        color = _support_color(flags, reads)
        by_sample = (node.get("metrics") or {}).get("by_sample") or {}
        by_sample_reads = {sid: int((m or {}).get("hard_reads") or 0) for sid, m in by_sample.items()}
        icon_pm = _make_node_icon(reads, self._max_reads, color, by_sample_reads, self._sample_colors)
        item.setIcon(0, QIcon(icon_pm))
        name = node.get("name") or node.get("taxid") or "?"
        rank = node.get("rank") or "no rank"
        item.setText(0, name)
        item.setText(1, rank)
        item.setText(2, str(reads) if reads > 0 else "—")
        wt = float((node.get("metrics") or {}).get("weighted_reads") or 0)
        item.setText(3, f"{wt:.1f}" if wt > 0 else "—")
        for col in range(4):
            item.setForeground(col, QBrush(color if reads > 0 else C_DIM))
        if flags:
            item.setToolTip(0, "Flags: " + ", ".join(flags))
        for child in (node.get("children") or []):
            self._build_item(child, item)
        return item

    def _auto_expand(self, item: QTreeWidgetItem, depth: int = 0) -> bool:
        has_reads = isinstance(item, TaxonTreeItem) and item.reads() > 0
        child_has_reads = False
        for i in range(item.childCount()):
            child_has_reads |= self._auto_expand(item.child(i), depth + 1)
        if has_reads or child_has_reads:
            item.setExpanded(True)
            return True
        return False

    def _on_selection(self) -> None:
        items = self.selectedItems()
        if items and isinstance(items[0], TaxonTreeItem):
            self.node_selected.emit(items[0].node)

    def select_taxid(self, taxid: str) -> None:
        item = self._items.get(str(taxid))
        if item:
            self.setCurrentItem(item)
            self.scrollToItem(item)

    def get_selected_taxids(self) -> List[str]:
        return [item.taxid for item in self.selectedItems() if isinstance(item, TaxonTreeItem)]


def _max_reads_in_tree(node: dict) -> int:
    r = int((node.get("metrics") or {}).get("hard_reads") or 0)
    for child in (node.get("children") or []):
        r = max(r, _max_reads_in_tree(child))
    return r


# ─── Top taxa list ────────────────────────────────────────────────────────────

class TopTaxaTable(QTableWidget):
    node_selected = Signal(dict)
    show_in_tree_requested = Signal(str)  # taxid
    extract_requested = Signal(str)       # taxid
    open_alignment_requested = Signal(str, str)   # W41a: taxid, name

    def __init__(self, parent=None):
        super().__init__(parent)
        self._nodes: List[dict] = []
        self._rank_filter = "family"
        self._name_filter = ""
        self._min_reads = 0
        self._min_damage = 0.0
        self._norm_mode = "reads"   # "reads" | "rpm" | "rel_abund"
        self._sample_colors: Dict[str, QColor] = {}
        self._review_marks: Dict[str, str] = {}
        self.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.setAlternatingRowColors(True)
        self.itemSelectionChanged.connect(self._on_sel)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.customContextMenuRequested.connect(self._show_context_menu)

    def _show_context_menu(self, pos) -> None:
        from qtpy.QtWidgets import QAction, QMenu
        rows = self.selectedItems()
        if not rows:
            return
        node = rows[0].data(Qt.UserRole)
        if not node:
            return
        taxid = str(node.get("taxid") or "")
        name = node.get("name") or taxid
        menu = QMenu(self)
        act_tree = QAction(f"Show '{name}' in tree", self)
        act_tree.triggered.connect(lambda: self.show_in_tree_requested.emit(taxid))
        menu.addAction(act_tree)
        act_extract = QAction(f"Extract reads for '{name}'…", self)
        act_extract.triggered.connect(lambda: self.extract_requested.emit(taxid))
        menu.addAction(act_extract)
        act_aln = QAction("Open large alignment window", self)      # W41a
        act_aln.triggered.connect(lambda: self.open_alignment_requested.emit(taxid, name))
        menu.addAction(act_aln)
        menu.addSeparator()
        act_copy_name = QAction("Copy name", self)
        act_copy_name.triggered.connect(lambda: QApplication.clipboard().setText(name))
        menu.addAction(act_copy_name)
        act_copy_id = QAction("Copy taxid", self)
        act_copy_id.triggered.connect(lambda: QApplication.clipboard().setText(taxid))
        menu.addAction(act_copy_id)
        act_ncbi = QAction("View on NCBI Taxonomy…", self)
        act_ncbi.triggered.connect(
            lambda: QDesktopServices.openUrl(
                QUrl(f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={taxid}")
            )
        )
        menu.addAction(act_ncbi)
        menu.exec(self.viewport().mapToGlobal(pos))

    def load(self, tree: dict, samples: List[str], rank_filter: str = "family",
             support_filter: str = "all") -> None:
        self._rank_filter = rank_filter
        self._support_filter = support_filter
        self._sample_colors = {sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)] for i, sid in enumerate(samples)}
        self._total_reads = int((tree.get("metrics") or {}).get("hard_reads") or 0)
        self._nodes = []
        _collect_nodes(tree, self._nodes)
        self._render()

    def _render(self) -> None:
        min_rank_idx = _rank_idx(self._rank_filter)
        sf = getattr(self, "_support_filter", "all")

        def _passes_support(n: dict) -> bool:
            # W41a: the list view applies the SAME rule as the tree (tree_graphics._SUPPORT_LEVELS /
            # _node_passes_support), on the taxon's own clade-level numbers. (It used to treat only
            # Confident/High/Flagged and silently show everything for Moderate, 3 reads and 10 reads.)
            if sf == "all":
                return True
            from .tree_graphics import _LayoutNode, _node_passes_support
            try:
                return _node_passes_support(_LayoutNode(n, 0), sf)
            except Exception:
                return True

        nm = self._name_filter
        min_r = self._min_reads
        min_d = self._min_damage
        ev = getattr(self, "_evidence_filter", None)

        def _passes_evidence(n: dict) -> bool:
            # Toolbar "Min. evidence tier" + minimum reads: each row passes or fails on its own numbers (no ancestor rule).
            if ev is None:
                return True
            from .evidence_filter import node_passes_evidence
            try:
                # read the three numbers straight from the metrics (same rule as a tree layout node, without building one per row)
                m = n.get("metrics") or {}
                reads = int(m.get("hard_reads") or 0)
                direct_reads = int(m.get("direct_hard_reads") or 0)
                tier = m.get("authenticity_tier")
                if tier is None:
                    tier = worst_sample_tier_and_badge(m.get("by_sample") or {})[0]
                direct = direct_reads if (direct_reads or n.get("children")) else reads
                return node_passes_evidence(int(tier) if tier is not None else None, direct, reads, *ev)
            except Exception:
                return True

        def _node_damage(n: dict) -> float:
            m = n.get("metrics") or {}
            from ..authenticity_spokes import node_mean_damage_score   # W41b (B7): pooled, non-blank, hard-read-weighted
            return node_mean_damage_score(m)

        filtered = [
            n for n in self._nodes
            if int((n.get("metrics") or {}).get("hard_reads") or 0) > 0
            and (min_r <= 0 or int((n.get("metrics") or {}).get("hard_reads") or 0) >= min_r)
            and (min_d <= 0 or _node_damage(n) >= min_d)
            and (self._rank_filter == "all" or _rank_idx(n.get("rank") or "") >= min_rank_idx)
            and _passes_support(n)
            and _passes_evidence(n)
            and (not nm or nm in (n.get("name") or "").lower())
        ]
        norm = getattr(self, "_norm_mode", "reads")
        _norm_key = {"reads": "hard_reads", "rpm": "reads_per_million", "rel_abund": "relative_abundance"}
        sort_key = _norm_key.get(norm, "hard_reads")
        filtered.sort(key=lambda n: float((n.get("metrics") or {}).get(sort_key) or 0), reverse=True)
        filtered = filtered[:100]
        total = getattr(self, "_total_reads", 0)
        self.clear()
        _count_col = {"reads": "Hard reads", "rpm": "RPM", "rel_abund": "Rel. abund."}
        cols = ["Taxon", "Rank", _count_col.get(norm, "Hard reads"), "%", "Weighted", "Mark", "Flags"]
        self.setColumnCount(len(cols))
        self.setHorizontalHeaderLabels(cols)
        self.setRowCount(len(filtered))
        _mark_labels = {"reviewed": "✓", "uncertain": "?", "rejected": "✗", "contaminant": "C"}
        _mark_colors = {"reviewed": C_GREEN, "uncertain": C_YELLOW, "rejected": C_RED, "contaminant": C_DIM}
        for row, n in enumerate(filtered):
            reads = int((n.get("metrics") or {}).get("hard_reads") or 0)
            wt = float((n.get("metrics") or {}).get("weighted_reads") or 0)
            flags = n.get("flags") or []
            color = _support_color(flags, reads)
            taxid = str(n.get("taxid") or "")
            mark = self._review_marks.get(taxid, "")
            mark_lbl = _mark_labels.get(mark, "")
            mark_color = _mark_colors.get(mark, C_DIM)
            # Count column and % column vary by norm_mode
            m = n.get("metrics") or {}
            if norm == "rpm":
                rpm = float(m.get("reads_per_million") or 0)
                count_str = f"{rpm:.1f}"
                pct_str = f"{rpm:.1f}"
            elif norm == "rel_abund":
                rel = float(m.get("relative_abundance") or 0)
                count_str = f"{rel:.4f}"
                pct_str = f"{rel * 100:.2f}%"
            else:
                count_str = str(reads)
                pct_str = f"{reads / total * 100:.2f}%" if total > 0 else ""
            items = [
                QTableWidgetItem(n.get("name") or "?"),
                QTableWidgetItem(n.get("rank") or ""),
                QTableWidgetItem(count_str),
                QTableWidgetItem(pct_str),
                QTableWidgetItem(f"{wt:.2f}"),
                QTableWidgetItem(mark_lbl),
                QTableWidgetItem("; ".join(flags)),
            ]
            for col, it in enumerate(items):
                if col == 5:  # Mark column — the same vector glyph the tree strip draws (badges.py), text as fallback
                    it.setForeground(QBrush(mark_color))
                    it.setTextAlignment(Qt.AlignCenter)
                    if mark in ("reviewed", "uncertain", "rejected", "contaminant"):
                        try:
                            from .. import badges as _bd
                            it.setIcon(QIcon(QPixmap.fromImage(_bd.badge_image("review", mark, 14, 2.0))))
                            it.setText("")
                            it.setToolTip(_bd.state_label("review", mark))
                        except Exception:
                            pass
                else:
                    it.setForeground(QBrush(color if reads > 0 else C_DIM))
                it.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled)
                it.setData(Qt.UserRole, n)
                self.setItem(row, col, it)
        self.resizeColumnsToContents()
        self.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)

    def _on_sel(self) -> None:
        rows = self.selectedItems()
        if rows:
            n = rows[0].data(Qt.UserRole)
            if n:
                self.node_selected.emit(n)

    def set_rank_filter(self, rank: str) -> None:
        self._rank_filter = rank
        self._render()

    def set_support_filter(self, support: str) -> None:
        self._support_filter = support
        self._render()

    def set_evidence_filter(self, max_tier: int = 6, min_reads: int = 0, basis: str = "direct") -> None:
        """Toolbar evidence-tier / minimum-read display filter (None = show everything)."""
        from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads, is_active
        mt, mr, bs = clean_max_tier(max_tier), clean_min_reads(min_reads), clean_basis(basis)
        self._evidence_filter = (mt, mr, bs) if is_active(mt, mr) else None
        self._render()

    def set_name_filter(self, text: str) -> None:
        self._name_filter = text.lower()
        self._render()

    def set_min_reads(self, min_reads: int) -> None:
        self._min_reads = min_reads
        self._render()

    def set_min_damage(self, min_damage: float) -> None:
        self._min_damage = min_damage
        self._render()

    def set_norm_mode(self, mode: str) -> None:
        """Set display normalisation: 'reads', 'rpm', or 'rel_abund'."""
        if mode != self._norm_mode:
            self._norm_mode = mode
            self._render()

    def set_review_marks(self, marks: Dict[str, str]) -> None:
        self._review_marks = dict(marks)
        self._render()

    def select_first(self) -> None:
        if self.rowCount() > 0:
            self.selectRow(0)
            self._on_sel()


def _collect_nodes(node: dict, out: list) -> None:
    out.append(node)
    for child in (node.get("children") or []):
        _collect_nodes(child, out)


def _hash_path(path: str) -> str:
    return hashlib.md5(path.encode()).hexdigest()[:12]


def _render_scene_to_svg(scene, rect, path: str, background=None) -> None:
    """Render a QGraphicsScene to an SVG file via QSvgGenerator.

    ``background`` (QColor, optional): paint a full-page background rect first (QSvgGenerator output is
    transparent otherwise, which leaves light-coloured labels unreadable on a white page)."""
    from qtpy.QtSvg import QSvgGenerator
    gen = QSvgGenerator()
    gen.setFileName(path)
    gen.setSize(QSize(max(1, int(rect.width())), max(1, int(rect.height()))))
    gen.setViewBox(rect)
    gen.setTitle("Fillet taxonomy tree")
    gen.setDescription("Generated by Fillet")
    painter = QPainter(gen)
    painter.setRenderHint(QPainter.Antialiasing)
    if background is not None:
        painter.fillRect(rect, background)
    scene.render(painter, source=rect)
    painter.end()


def export_scene_themed(scene_getter, path: str, theme: Optional[str] = None, refresh=None,
                        rect_fn=None, title: str = "Fillet taxonomy tree") -> None:
    """Export a QGraphicsScene as PNG/SVG on the export-theme background (white by default).
    Thin wrapper over :func:`fillet.export_theme.export_scene_themed`."""
    from ..export_theme import export_scene_themed as _impl
    _impl(scene_getter, path, theme, refresh=refresh, rect_fn=rect_fn, title=title)


# ─── Taxon detail panel ───────────────────────────────────────────────────────

class _ElidedLabel(QLabel):
    """W39: single-line label that elides with '…' instead of forcing the column wider.
    The full text is always available as a tooltip (plus any extra tip text), so a long
    row header can never push the value column off-screen."""

    def __init__(self, text: str = "", max_width: int = 130, parent=None):
        super().__init__(text, parent)
        self._full = text
        self._extra_tip = ""
        self._max_w = int(max_width)
        self.setWordWrap(False)
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def full_text(self) -> str:
        return self._full

    def setExtraTip(self, tip: str) -> None:
        self._extra_tip = tip or ""
        QLabel.setToolTip(self, self._extra_tip)   # keep toolTip() truthful; display is handled in event()

    def is_elided(self) -> bool:
        return self.fontMetrics().horizontalAdvance(self._full) > self._avail_width()

    def _avail_width(self) -> int:
        w = self.width() if self.width() > 0 else self._max_w
        return max(10, min(w, self._max_w) - 2 * self.margin() - 2)

    def sizeHint(self) -> QSize:
        fm = self.fontMetrics()
        w = min(fm.horizontalAdvance(self._full) + 4, self._max_w)
        return QSize(w, super().sizeHint().height())

    def minimumSizeHint(self) -> QSize:
        return QSize(36, super().minimumSizeHint().height())

    def paintEvent(self, ev) -> None:
        p = QPainter(self)
        p.setPen(self.palette().color(self.foregroundRole()))
        p.setFont(self.font())
        txt = self.fontMetrics().elidedText(self._full, Qt.ElideRight, max(10, self.width() - 2))
        p.drawText(self.rect(), int(Qt.AlignLeft | Qt.AlignTop), txt)
        p.end()

    def fillet_tooltip_text(self) -> str:
        """Text for the application-wide tooltip popup (gui/tooltip_manager.py): the full text when elided, plus the extra tip."""
        parts = []
        if self.fontMetrics().horizontalAdvance(self._full) > max(10, self.width() - 2):
            parts.append(self._full)
        if self._extra_tip:
            parts.append(self._extra_tip)
        return "\n\n".join(parts)

    def event(self, ev) -> bool:
        if ev.type() == QEvent.ToolTip:
            from qtpy.QtWidgets import QToolTip
            parts = []
            if self.fontMetrics().horizontalAdvance(self._full) > max(10, self.width() - 2):
                parts.append(self._full)
            if self._extra_tip:
                parts.append(self._extra_tip)
            if parts:
                QToolTip.showText(ev.globalPos(), "\n\n".join(parts), self)
            else:
                QToolTip.hideText()
            ev.accept()
            return True
        return super().event(ev)


class TaxonDetailPanel(QWidget):
    navigate_requested = Signal(str)  # taxid — emitted when a breadcrumb link is clicked

    # Field tooltip definitions — shown when tips are enabled
    _FIELD_TIPS: Dict[str, str] = {
        "Direct reads":
            "Number of reads assigned directly to this taxon (not inherited from its children). "
            "A read counts here only when RELIC-LCA's final LCA descent stops at exactly this node.",
        "Clade reads":
            "Reads assigned to this taxon plus all of its descendants (the clade total). "
            "Always at least as large as the direct reads.",
        "Hard reads":
            "Reads counted whole: one read = one count, whatever its posterior. A read is never split between "
            "taxa: it sits at exactly one node. Weighted reads differ only in that each read adds its posterior "
            "(0-1) instead of 1.",
        "Weighted reads":
            "CLADE total (this taxon plus everything below it, like Clade reads) in which each read adds its whole "
            "posterior (0-1) instead of 1: a read assigned with posterior 0.7 adds 0.7 to its node and to every "
            "ancestor. Reads are not split between candidate taxa. Weighted below Clade reads = some reads were "
            "assigned with less than full confidence.",
        "Mean posterior":
            "Plain (unweighted) mean of the per-read posteriors over ALL clade reads of this taxon (direct reads "
            "plus every descendant, pooled across the ranks where reads stopped). It is a score share among "
            "near-best hits, not the probability that the call is right. The LCA descent already requires 0.65-0.78 "
            "per read, so values sit high (most taxa 0.96-1.00). The Posterior spoke rescales it as (mean - 0.80) / "
            "0.20; the evidence tier's posterior line passes at mean >= 0.90. In a multi-sample view the highest "
            "value across the samples is shown.",
        "Conflicted reads":
            "CLADE count: reads of this taxon and its descendants whose status mentions any conflict between "
            "candidate taxa. Not the same as Conflicted fraction, which counts only cross-clade conflicts among "
            "this node's DIRECT reads.",
        "Conflicted fraction":
            "Share of this taxon's DIRECT reads flagged conflicted_cross_clade (candidate taxa in different, "
            "unrelated branches of the tree). Narrower than Conflicted reads (any conflict, whole clade). '-' means "
            "the node has no direct reads, so the fraction is undefined. At 50% or more a [~] marker is shown: treat "
            "the call as tentative. In a multi-sample view the highest value across samples is shown.",
        "Covered windows":
            "Number of distinct 50-base stretches of reference sequence (summed over all references) that "
            "received at least one read. Real genomes are hit in many places; a false positive from one "
            "conserved locus is hit in only a few.",
        "Win/ref (mean)":
            "Covered windows divided by the number of unique references: the average number of distinct "
            "50-base stretches hit per reference. Very low values together with a high stack score point to "
            "a single conserved locus rather than a genome.",
        "Max per-ref SES":
            "Stack excess score of the worst reference: how much more concentrated the reads are in the "
            "busiest 50-base stretch than an even spread would predict (about 1 = evenly spread; large = "
            "pile-up on one spot, a classic false-positive sign).",
        "Blank fraction":
            "Contamination SHARE: fraction of this taxon's weighted reads that come from negative controls "
            "(extraction blanks, field blanks, library blanks). Values >0.1 suggest laboratory contamination. "
            "The Blank ctrl spoke is NOT built on this number but on the Blank rate ratio.",
        "Blank rate ratio":
            "Blank/sample read-rate ratio: how common the taxon is per read in the blank relative to the sample. "
            "This is the quantity the Blank ctrl spoke is built on (log scale: ratio 1 or more = as common in the "
            "blank as in the sample = spoke 0; ratio 0.01 or less = spoke 1). Shown only when a blank control is "
            "in the run.",
        "Why":
            "Why this node is not tier 1: the cap that applied (for example an undamaged library or a stacking "
            "warning), the evidence lines that were unmet, or the T1-guard reason. For a taxon you marked T6 it is "
            "the reason for the computed tier.",
        "Best breadth":
            "Fraction of the best-covered reference sequence covered by at least one read. "
            "Values near 1.0 = reads spread across the reference (genuine signal); "
            "near 0 = pile-up on one region (suspicious).",
        "Mean breadth":
            "Average reference breadth across all reference sequences for this taxon.",
        "Max stack depth":
            "Maximum number of reads covering any single nucleotide position on any reference. "
            "High depth with low breadth indicates pile-up artefact.",
        "Stack concentration":
            "Peak stack depth divided by total evidence reads. "
            "Near 1 = almost all reads pile on one locus (suspicious); "
            "near 0 = reads spread evenly (credible).",
        "Unique refs":
            "Number of distinct reference sequences that received at least one aligned read.",
        # W23: units are PERCENT in this pane (same as the spoke popup and the damage plots).
        "Mean damage (%)":
            "Mean per-read damage score, in percent: for each read, the mean of its C→T rate over the first 5 "
            "aligned positions and its G→A rate over the last 5 (a window with no reference C or G counts as 0), "
            "averaged over this taxon's reads (hard-read-weighted pool across samples). It is diluted: about "
            "0.6-0.85x the pooled terminal rate (see the Peak rows) and about 0.4x the position-1 rate, and it "
            "also counts ordinary sequencing differences. It is NOT the Damage spoke, which tests the terminal "
            "excess above the interior background. There is no universal cut-off for 'genuine aDNA': bacteria "
            "in a damaged library sit at about 5-9% and a divergent modern taxon in an undamaged library can "
            "reach 3%, so judge it against the library (Damage spoke and library tick), not against a fixed value.",
        "Peak C→T 5' (%)":
            "Pooled C→T rate over the first 5 aligned positions of the reads of this taxon (and its descendants; "
            "sum of C→T counts over sum of reference-C observations), in percent. Shown only when it exceeds the "
            "interior (positions 11-20) background significantly (exact binomial test, Sidak-corrected); otherwise "
            "n/a. 95% LB = one-sided Wilson lower bound (shown when the peak was measured on this taxon itself). "
            "Position 1 alone is not used: it is 0 under local alignment (-T 0) and about 1.5x this value under "
            "whole-read alignment (-T 1).",
        "Peak G→A 3' (%)":
            "Pooled G→A rate over the last 5 aligned positions of the reads of this taxon (and its descendants), in "
            "percent. Shown only when it exceeds the interior background significantly (exact binomial test, "
            "Sidak-corrected); otherwise n/a. 95% LB = one-sided Wilson lower bound (shown when the peak was "
            "measured on this taxon itself). Position 1 alone is not used (0 under -T 0, about 1.5x under -T 1).",
        "Authenticity":
            "Damage scores and the evidence tier (hexagon, pentagon, square, diamond, triangle, X). The tier is a yes/no tally of evidence lines, "
            "not an authenticity verdict.",
        "Evidence tier": _tier_legend_text(None) + "\n" + _TIER_LEGACY_NOTE,
        "RPM":
            "Reads per million — hard reads normalised by total input reads × 10⁶. "
            "Enables comparison across libraries with different sequencing depths.",
        "Rel. abundance":
            "This taxon's weighted reads as a fraction of all assigned weighted reads in the sample.",
        "Eco support":
            "yes = this taxon (or an ancestor) is on the regional reference list. checked: no = the group was "
            "checked against the list and is absent from it. not checked = no regional data covers this group, so "
            "absence says nothing.",
        "Pal support":
            "Whether palynological evidence (pollen/spore identifications from the same core) "
            "supports this taxon's presence.",
        "Fos support":
            "Whether this taxon has a fossil record consistent with the sample's estimated age "
            "and geographic location.",
        "Bayes proportion":
            "Bayesian posterior mean proportion of this taxon in the sample, with 95% credible interval. "
            "Computed using a Dirichlet-multinomial model from the experimental "
            "--dirichlet-alpha EM extension.",
        "Est. damage rate":
            "Per-taxon C→T damage rate estimated from high-confidence read assignments during the "
            "EM refinement pass. Only present when --damage-weight > 0.",
        "Deconvolution":
            "Within-clade mixture model result (from post-classification deconvolution). "
            "Shows which species within this genus/family are most probable and at what proportions, "
            "with Bayes factor relative to a uniform prior.",
        "Child distribution":
            "Fraction of this taxon's cumulative reads in each direct child sub-clade. "
            "Only shown for LCA-collapsed nodes where most reads were assigned to a higher rank "
            "because they matched multiple sub-clades equally. "
            "A high fraction for one child (e.g. Mustelidae 72%) suggests that clade is the "
            "likely source, but the LCA algorithm conservatively collapsed to the parent rank "
            "because reads also hit sister clades.",
        "Simulated reads":
            "Total number of ART/gargammel-simulated reads whose true source taxon (recovered "
            "from the read header's embedded accession) is this taxon, per fillet score-simulation.",
        "Recall":
            "Fraction of this taxon's eligible simulated reads (excluding correctly-recognized "
            "PCR duplicates) that received any classification call at all, rather than going unclassified. "
            "Does NOT mean those calls were correct -- a taxon can show Recall = 1.0 while every call is "
            "FP severe. See Divergence / Mean TAS for whether the calls were actually right.",
        "Divergence":
            "Mean taxonomic-lineage distance between each simulated read's call and its true source "
            "taxon. 0 = every call was an exact species match.",
        "Mean TAS":
            "Mean Taxonomic Accuracy Score across this taxon's simulated reads — combines recall "
            "and divergence into a single 0-1 score (1 = perfect recall with zero divergence).",
    }

    def __init__(self, parent=None):
        super().__init__(parent)
        self._sample_colors: Dict[str, QColor] = {}
        self._tips_enabled: bool = True
        self._field_labels: Dict[str, QLabel] = {}
        self._field_values: Dict[str, QLabel] = {}   # row name -> its value label (tests, screenshots)
        self._row_tips: Dict[str, str] = {}          # tips of rows that are not in _FIELD_TIPS (taxon_detail_rows)
        self._settings = QSettings("TackleBox", "Fillet")
        self._notes_taxid: Optional[str] = None
        self._notes_db_hash: str = ""
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(8, 8, 8, 8)
        outer.setSpacing(3)

        # Collapsible lineage breadcrumb
        _bc_row = QHBoxLayout()
        _bc_row.setContentsMargins(0, 0, 0, 0)
        _bc_row.setSpacing(2)
        self._breadcrumb_toggle = QPushButton("▶ Lineage")
        self._breadcrumb_toggle.setFlat(True)
        self._breadcrumb_toggle.setFixedHeight(18)
        self._breadcrumb_toggle.setStyleSheet(
            "color: #5a7090; font-size: 8pt; text-align: left; padding: 0;"
        )
        self._breadcrumb_toggle.setToolTip("Click to show/hide taxonomic lineage")
        self._breadcrumb_toggle.setVisible(False)
        self._breadcrumb_toggle.clicked.connect(self._toggle_breadcrumb)
        _bc_row.addWidget(self._breadcrumb_toggle)
        _bc_row.addStretch()
        outer.addLayout(_bc_row)

        self._breadcrumb = QLabel()
        self._breadcrumb.setWordWrap(True)
        self._breadcrumb.setOpenExternalLinks(False)
        self._breadcrumb.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self._breadcrumb.linkActivated.connect(self.navigate_requested.emit)
        self._breadcrumb.setStyleSheet("color: #7890a0; font-size: 8pt; padding-left: 10px;")
        self._breadcrumb.setVisible(False)
        outer.addWidget(self._breadcrumb)

        self._title = QLabel("No selection")
        self._title.setFont(QFont("Segoe UI", 12, QFont.Bold))
        self._title.setWordWrap(True)
        _title_row = QHBoxLayout()      # W41a: title + "?" button for the details table
        _title_row.setContentsMargins(0, 0, 0, 0)
        _title_row.setSpacing(4)
        _title_row.addWidget(self._title, 1)
        self._details_explainer_btn = ExplainerButton("details.table")
        _title_row.addWidget(self._details_explainer_btn, 0, Qt.AlignTop)
        outer.addLayout(_title_row)

        # Scroll area holds the dynamic content rebuilt on each show_node()
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._scroll.setMinimumHeight(60)

        # W13: the details table (top) and the spider chart (bottom) share the dock height through a vertical
        # QSplitter so the chart can use much more of the space; the divider position is remembered (QSettings).
        self._detail_splitter = QSplitter(Qt.Vertical)
        self._detail_splitter.setObjectName("detail_splitter")
        self._detail_splitter.setChildrenCollapsible(False)
        self._detail_splitter.setHandleWidth(7)
        self._detail_splitter.setStyleSheet("QSplitter::handle { background:#2c3a4a; margin:1px 40px; border-radius:2px; }"
                                            "QSplitter::handle:hover { background:#5588aa; }")
        self._detail_splitter.addWidget(self._scroll)
        _spider_box = QWidget()
        _spider_box_lay = QVBoxLayout(_spider_box)
        _spider_box_lay.setContentsMargins(0, 0, 0, 0)
        _spider_box_lay.setSpacing(0)
        self._detail_splitter.addWidget(_spider_box)
        self._detail_splitter.setStretchFactor(0, 11)    # default split: details ~48%, chart ~52% of the height
        self._detail_splitter.setStretchFactor(1, 12)
        self._detail_splitter.splitterMoved.connect(self._save_detail_splitter)
        outer.addWidget(self._detail_splitter, 1)
        _st = self._settings.value(self.SPLITTER_KEY)
        if _st:
            try:
                self._detail_splitter.restoreState(_st)
            except Exception:
                pass

        # Spider graph — authenticity radar chart (updates on each node selection)
        _spider_hdr_row = QHBoxLayout()
        _spider_hdr_row.setContentsMargins(0, 2, 0, 0)
        _spider_hdr_row.setSpacing(4)
        _spider_hdr_row.addStretch()
        self._spider_refresh_btn = QPushButton("↻ Refresh chart")
        self._spider_refresh_btn.setFlat(True)
        self._spider_refresh_btn.setFixedHeight(18)
        self._spider_refresh_btn.setStyleSheet(
            "color: #7890a0; font-size: 8pt; text-align: right; padding: 0;"
        )
        self._spider_refresh_btn.setToolTip(
            "Re-render this panel (spider chart + metrics above) for the last "
            "selected taxon/taxa. Use this if a plot stops updating after a lot "
            "of rapid clicking/view switching."
        )
        self._spider_refresh_btn.clicked.connect(self._refresh_display)
        _spider_hdr_row.addWidget(self._spider_refresh_btn)
        _spider_box_lay.addLayout(_spider_hdr_row)

        from .spider_widget import SpiderGraphWidget
        self._spider = SpiderGraphWidget()
        self._spoke_ctx = None   # authenticity_spokes.SpokeContext, set per opened .fillet
        _spider_box_lay.addWidget(self._spider, 1)

        # Cache of the last real show_node()/show_multi_nodes() call, so the
        # refresh button above can replay it without needing fresh data from
        # the main window (band-aid for 2026-09-22: after enough rapid
        # clicking/view-switching, this panel and/or the Inspector panels can
        # stop updating on new selections -- see main_window.py's
        # _on_node_selected_impl / coverage_panel.py, damage_panel.py,
        # alignment_panel.py for the suspected root cause, a likely thread
        # pile-up under rapid re-selection against a large/NFS-hosted .fillet
        # file. This button is a manual escape hatch, not a fix for that.)
        self._last_show_mode: Optional[str] = None   # "single" | "multi" | None
        self._last_shown_node: Optional[dict] = None
        self._last_shown_lineage: Optional[List[dict]] = None
        self._last_shown_multi_nodes: Optional[List[dict]] = None

        # Notes section — collapsible single-line header with ▶/▼ expand arrow
        notes_hdr_row = QHBoxLayout()
        notes_hdr_row.setContentsMargins(0, 2, 0, 0)
        notes_hdr_row.setSpacing(4)
        self._notes_toggle = QPushButton("▶ Notes")
        self._notes_toggle.setFlat(True)
        self._notes_toggle.setFixedHeight(18)
        self._notes_toggle.setStyleSheet(
            "color: #7890a0; font-size: 8pt; text-align: left; padding: 0;"
        )
        self._notes_toggle.setToolTip("Click to expand/collapse notes")
        self._notes_toggle.clicked.connect(self._toggle_notes)
        notes_hdr_row.addWidget(self._notes_toggle)
        notes_hdr_row.addStretch()
        outer.addLayout(notes_hdr_row)

        self._notes_edit = QPlainTextEdit()
        self._notes_edit.setPlaceholderText("Type notes about this taxon here…")
        self._notes_edit.setMaximumHeight(70)
        self._notes_edit.setMinimumHeight(0)
        self._notes_edit.setStyleSheet(
            "background: #131a28; color: #e6edf3; "
            "border: 1px solid #2c3a4a; font-size: 8pt; border-radius: 3px;"
        )
        self._notes_edit.textChanged.connect(self._save_notes)
        self._notes_edit.setVisible(False)   # collapsed by default
        outer.addWidget(self._notes_edit)

        # Placeholder inner widget — replaced on each show_node()
        self._inner = QWidget()
        self._scroll.setWidget(self._inner)

    SPLITTER_KEY = "taxonDetails/splitterState"
    DEFAULT_CHART_FRACTION = 0.52     # share of the splitter height given to the chart when there is no saved state

    def showEvent(self, e) -> None:
        super().showEvent(e)
        if not getattr(self, "_split_default_done", False):
            self._split_default_done = True
            if not self._settings.value(self.SPLITTER_KEY):
                _after(self, 0, self._apply_default_split)

    def _apply_default_split(self) -> None:
        h = self._detail_splitter.height()
        if h > 0:
            chart = int(h * self.DEFAULT_CHART_FRACTION)
            self._detail_splitter.setSizes([h - chart, chart])

    def _save_detail_splitter(self, *_a) -> None:
        """Remember the details/chart divider between sessions."""
        try:
            self._settings.setValue(self.SPLITTER_KEY, self._detail_splitter.saveState())
        except Exception:
            pass

    def set_sample_colors(self, colors: Dict[str, QColor]) -> None:
        self._sample_colors = colors

    def set_db_hash(self, db_hash: str) -> None:
        """Set the current DB hash for notes persistence scoping."""
        self._notes_db_hash = db_hash

    def _toggle_breadcrumb(self) -> None:
        visible = not self._breadcrumb.isVisible()
        self._breadcrumb.setVisible(visible)
        self._breadcrumb_toggle.setText("▼ Lineage" if visible else "▶ Lineage")

    def _toggle_notes(self) -> None:
        visible = not self._notes_edit.isVisible()
        self._notes_edit.setVisible(visible)
        self._notes_toggle.setText("▼ Notes" if visible else "▶ Notes")

    def _save_notes(self) -> None:
        if self._notes_taxid and self._notes_db_hash:
            key = f"taxonNotes/{self._notes_db_hash}/{self._notes_taxid}"
            self._settings.setValue(key, self._notes_edit.toPlainText())

    def _load_notes(self, taxid: str) -> str:
        if not taxid or not self._notes_db_hash:
            return ""
        key = f"taxonNotes/{self._notes_db_hash}/{taxid}"
        return self._settings.value(key, "")

    def set_spoke_context(self, ctx) -> None:
        """Register the per-file SpokeContext (alignment mode, UDG, blank
        control, library damage) used for every spider render of this .fillet."""
        self._spoke_ctx = ctx

    def update_spider_terminus_ct(self, metrics: dict, name: str, terminus_ct: float) -> None:
        """DEPRECATED no-op. The spider's Damage value used to be overridden here
        with the live per-position C->T from DmgWorker, which made the GUI differ
        from the PDF. The spoke now comes only from the shared stored-metrics
        computation (authenticity_spokes.spoke_panel); the live computation keeps
        feeding the Damage PANEL only."""
        return

    def set_tips_enabled(self, enabled: bool) -> None:
        """Toggle hover tips on all currently-shown field name labels."""
        self._tips_enabled = enabled
        cursor = Qt.WhatsThisCursor if enabled else Qt.ArrowCursor
        for name, lbl in self._field_labels.items():
            _tip = self._tip_for(name) if enabled else ""
            if isinstance(lbl, _ElidedLabel):
                lbl.setExtraTip(_tip)      # W39: full text of an elided header is shown regardless
            else:
                lbl.setToolTip(_tip)
            lbl.setCursor(cursor)

    # ── helpers ────────────────────────────────────────────────────────────────

    def _make_field_label(self, name: str) -> QLabel:
        """Create a dim-coloured field-name label and register it for tip toggling."""
        # W39: elided (full text in tooltip), capped width, so a long header never widens the label column
        lbl = _ElidedLabel(name, max_width=self.LABEL_MAX_W)
        lbl.setStyleSheet("color: #7890a0; font-size: 9pt;")
        lbl.setMaximumWidth(self.LABEL_MAX_W)
        if self._tips_enabled:
            lbl.setExtraTip(self._tip_for(name))
            lbl.setCursor(Qt.WhatsThisCursor)
        self._field_labels[name] = lbl
        return lbl

    LABEL_MAX_W = 130

    @staticmethod
    def _make_value_label(text: str) -> QLabel:
        # W39: left-aligned directly beside its header; long values wrap (no horizontal scrolling)
        lbl = QLabel(text)
        lbl.setStyleSheet(
            "color: palette(window-text); font-family: Consolas, monospace; font-size: 9pt;"
        )
        lbl.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        lbl.setWordWrap(True)
        lbl.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        lbl.setMinimumWidth(40)
        lbl.setTextInteractionFlags(
            Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard
        )
        return lbl

    @staticmethod
    def _make_section_header(title: str, tooltip: str = "", explainer_id: str = "") -> QWidget:
        """Thin rule + small-caps section label between metric groups."""
        w = QWidget()
        row = QHBoxLayout(w)
        row.setContentsMargins(0, 6, 0, 2)
        row.setSpacing(6)
        lbl = QLabel(title)
        lbl.setStyleSheet(
            "color: #3d5570; font-size: 7pt; letter-spacing: 1px; text-transform: uppercase;"
        )
        lbl.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Preferred)
        if tooltip:
            lbl.setToolTip(tooltip)
            w.setToolTip(tooltip)
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setStyleSheet("background: #2c3a4a; max-height: 1px; margin-top: 4px;")
        row.addWidget(lbl)
        row.addWidget(line, 1)
        if explainer_id:      # W41a: "?" button opening the explainer page for this section
            row.addWidget(ExplainerButton(explainer_id))
        return w

    @staticmethod
    def _make_grid() -> QGridLayout:
        g = QGridLayout()
        g.setContentsMargins(0, 0, 0, 0)
        g.setHorizontalSpacing(10)
        g.setVerticalSpacing(2)
        g.setColumnMinimumWidth(0, 130)   # W39: uniform label column across sections (values line up)
        g.setColumnStretch(0, 0)
        g.setColumnStretch(1, 1)
        return g

    @staticmethod
    def _make_separator() -> QFrame:
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setFrameShadow(QFrame.Plain)
        line.setStyleSheet("color: #2c3a4a;")
        return line

    def _tip_for(self, name: str) -> str:
        return self._FIELD_TIPS.get(name) or self._row_tips.get(name, "")

    def _add_metric_row(self, grid: QGridLayout, row: int, name: str, value: str, tip: str = "") -> None:
        if tip and name not in self._FIELD_TIPS:
            self._row_tips[name] = tip
        fl = self._make_field_label(name)
        vl = self._make_value_label(value)
        self._field_values[name] = vl
        tip = self._tip_for(name)
        if tip:
            vl.setToolTip(tip)
        grid.addWidget(fl, row, 0)
        grid.addWidget(vl, row, 1)

    # ── collapsible group + numeric spoke strip (taxon_detail_rows) ─────────────────────────────────────────────

    COLLAPSE_KEY = "taxonDetails/collapsedGroups"

    def _collapsed_groups(self) -> set:
        try:
            v = self._settings.value(self.COLLAPSE_KEY, "")
            return {s for s in str(v or "").split("|") if s}
        except Exception:
            return set()

    def _add_collapsible_group(self, vbox: QVBoxLayout, title: str, tooltip: str, rows) -> None:
        """A section header that folds its rows away (state remembered in QSettings). ``rows`` = [(label, value, tip)]."""
        body = QWidget()
        g = self._make_grid()
        for i, (nm, val, tp) in enumerate(rows):
            self._add_metric_row(g, i, nm, val, tp)
        body.setLayout(g)
        collapsed = title in self._collapsed_groups()
        btn = QPushButton(("▶ " if collapsed else "▼ ") + title)
        btn.setFlat(True)
        btn.setFixedHeight(18)
        btn.setCursor(Qt.PointingHandCursor)
        btn.setStyleSheet("color: #5a7090; font-size: 8pt; text-align: left; padding: 0; margin-top: 4px;")
        btn.setToolTip((tooltip + "\n" if tooltip else "") + "Click to fold/unfold.")
        btn.setProperty("group_title", title)
        body.setVisible(not collapsed)

        def _toggle(_checked=False, b=btn, bd=body, t=title) -> None:
            now = bd.isHidden()            # isHidden, not isVisible: correct even before the dock is first shown
            bd.setVisible(now)
            b.setText(("▼ " if now else "▶ ") + t)
            cur = self._collapsed_groups()
            (cur.discard if now else cur.add)(t)
            try:
                self._settings.setValue(self.COLLAPSE_KEY, "|".join(sorted(cur)))
            except Exception:
                pass
        btn.clicked.connect(_toggle)
        vbox.addWidget(btn)
        vbox.addWidget(body)

    def _make_spoke_strip(self, m: dict) -> QWidget:
        """Seven small cells (Dmg Cov Post Rds Blk Rob Idn): the RELIC chart's own values and zone colours."""
        from .taxon_detail_rows import spoke_strip
        w = QWidget()
        w.setObjectName("spoke_strip")
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 2)
        h.setSpacing(2)
        for cell in spoke_strip(m, getattr(self, "_spoke_ctx", None)):
            c = QWidget()
            c.setToolTip(cell["tip"] if self._tips_enabled else "")
            cl = QVBoxLayout(c)
            cl.setContentsMargins(0, 0, 0, 0)
            cl.setSpacing(0)
            t = QLabel(cell["short"])
            t.setAlignment(Qt.AlignCenter)
            t.setStyleSheet("color: #7890a0; font-size: 7pt;")
            v = QLabel(cell["text"])
            v.setAlignment(Qt.AlignCenter)
            v.setObjectName("spoke_val_" + cell["name"].replace(" ", "_"))
            v.setStyleSheet(f"color: {cell['colour']}; font-family: Consolas, monospace; font-size: 9pt; font-weight: bold;")
            cl.addWidget(t)
            cl.addWidget(v)
            h.addWidget(c, 1)
        return w

    # ── main rebuild ───────────────────────────────────────────────────────────

    def show_node(self, node: dict, lineage: List[dict] = None) -> None:
        self._last_show_mode = "single"
        self._last_shown_node = node
        self._last_shown_lineage = lineage
        self._ensure_notes_enabled()
        name = node.get("name") or node.get("taxid") or "?"
        rank = node.get("rank") or "no rank"
        taxid = node.get("taxid") or "?"
        self._title.setText(f"{name}\n{rank}  ·  taxid {taxid}")

        # Load persisted notes for this taxon (block signals to avoid saving empty note)
        self._notes_taxid = str(taxid)
        self._notes_edit.blockSignals(True)
        self._notes_edit.setPlainText(self._load_notes(str(taxid)))
        self._notes_edit.blockSignals(False)

        if lineage:
            crumbs = " › ".join(
                f'<a href="{n.get("taxid", "")}" style="color:#7890a0; text-decoration:none;">'
                f'{n.get("name") or n.get("taxid", "?")}</a>'
                for n in lineage
                if n.get("name") or n.get("taxid")
            )
            self._breadcrumb.setText(crumbs)
            self._breadcrumb.setVisible(False)  # collapsed by default; toggle button reveals it
            self._breadcrumb_toggle.setVisible(bool(crumbs))
            self._breadcrumb_toggle.setText("▶ Lineage")
        else:
            self._breadcrumb.setVisible(False)
            self._breadcrumb_toggle.setVisible(False)

        # Clear registered field labels — they'll be rebuilt below
        self._field_labels.clear()
        self._field_values.clear()

        m = node.get("metrics") or {}
        flags = node.get("flags") or []
        by_sample = m.get("by_sample") or {}

        top_dmg = float(m.get("mean_damage_score") or 0)
        if top_dmg == 0 and by_sample:
            # W23: hard_reads-weighted pool of the non-blank samples (the same pooling as the
            # terminal rates and as ViewerDB.payload()), not an unweighted mean or a maximum.
            _dv = [(float((sm or {}).get("mean_damage_score") or 0),
                    float((sm or {}).get("hard_reads") or (sm or {}).get("cumulative_hard_reads") or 0))
                   for sm in by_sample.values() if not (sm or {}).get("is_negative_control")]
            _tw = sum(w for _v, w in _dv)
            top_dmg = (sum(v * w for v, w in _dv) / _tw if _tw > 0
                       else (sum(v for v, _w in _dv) / len(_dv) if _dv else 0))
        _tdmg = terminal_damage_summary(m, taxid)

        stk = float(m.get("stack_concentration") or m.get("top_locus_fraction") or 0)

        # ── Build new inner widget ────────────────────────────────────────────
        inner = QWidget()
        inner.setStyleSheet("background: #131a28;")
        vbox = QVBoxLayout(inner)
        vbox.setContentsMargins(4, 4, 4, 8)
        vbox.setSpacing(2)

        # ── Spoke values (numeric strip: same values/zones as the chart below) ──
        vbox.addWidget(self._make_section_header(
            "Spoke values",
            "The seven RELIC chart spokes as numbers (0-1, same values and colour zones as the chart; N/A = not "
            "measurable for this taxon). Hover a value for its meaning.",
        ))
        vbox.addWidget(self._make_spoke_strip(m))

        # ── Classification ────────────────────────────────────────────────────
        vbox.addWidget(self._make_section_header(
            "Classification",
            "RELIC-LCA classification metrics: read counts and posterior probability "
            "scores from the read-evidence-weighted LCA algorithm.",
            "details.reads",
        ))
        g1 = self._make_grid()
        r = 0
        clade_reads  = int(m.get('hard_reads') or 0)
        direct_reads = int(m.get('direct_hard_reads') or 0)
        if direct_reads == 0 and clade_reads > 0:
            # Infer for old SQLite files: if no child has any reads, all clade reads are direct
            children_with_reads = [
                c for c in (node.get("children") or [])
                if int((c.get("metrics") or {}).get("hard_reads") or 0) > 0
            ]
            if not children_with_reads:
                direct_reads = clade_reads
        self._add_metric_row(g1, r, "Direct reads",
                             f"{direct_reads:,}"); r += 1
        self._add_metric_row(g1, r, "Clade reads",
                             f"{clade_reads:,}"); r += 1
        self._add_metric_row(g1, r, "Weighted reads",
                             f"{float(m.get('weighted_reads') or 0):.3f}"); r += 1
        self._add_metric_row(g1, r, "Mean posterior",
                             f"{float(m.get('mean_posterior') or 0):.3f}  (clade mean)"); r += 1
        self._add_metric_row(g1, r, "Conflicted reads",
                             f"{int(m.get('conflicted_reads') or 0):,}  (clade)"); r += 1
        from .taxon_detail_rows import (
            conflicted_fraction_text, tier_text as _tier_row_text, tier_why as _tier_row_why,
            extra_groups as _extra_groups, blank_rows as _blank_rows,
        )
        dcf_label = conflicted_fraction_text(m, direct_reads)
        if dcf_label:
            self._add_metric_row(g1, r, "Conflicted fraction", dcf_label); r += 1
        vbox.addLayout(g1)

        # ── Coverage / Quality ────────────────────────────────────────────────
        vbox.addWidget(self._make_section_header(
            "Coverage",
            "Reference genome coverage metrics: how evenly reads spread across "
            "the reference sequence (breadth) and read pile-up depth.",
            "details.coverage",
        ))
        g2 = self._make_grid()
        r = 0
        self._add_metric_row(g2, r, "Best breadth",
                             f"{float(m.get('best_reference_breadth') or 0):.4f}"); r += 1
        self._add_metric_row(g2, r, "Mean breadth",
                             f"{float(m.get('mean_reference_breadth') or 0):.4f}"); r += 1
        self._add_metric_row(g2, r, "Max stack depth",
                             str(int(m.get('max_stack_depth') or 0))); r += 1
        self._add_metric_row(g2, r, "Stack concentration",
                             f"{stk:.3f}"); r += 1
        self._add_metric_row(g2, r, "Unique refs",
                             str(int(m.get('unique_references') or 0))); r += 1
        self._add_metric_row(g2, r, "Covered windows",
                             str(int(m.get('n_covered_windows') or 0))); r += 1
        self._add_metric_row(g2, r, "Win/ref (mean)",
                             f"{float(m.get('mean_windows_per_ref') or 0):.2f}"); r += 1
        self._add_metric_row(g2, r, "Max per-ref SES",
                             f"{float(m.get('max_per_ref_ses') or 0):.1f}"); r += 1
        vbox.addLayout(g2)

        # ── Blank control (moved out of Coverage: it is a contamination measure, not a coverage one) ──
        vbox.addWidget(self._make_section_header(
            "Blank control",
            "Contamination check against the negative controls: the blank fraction (share of this taxon's weighted "
            "reads that come from blanks) and, when the run has a blank, the blank/sample rate ratio that the Blank "
            "ctrl spoke is built on.",
        ))
        g_bl = self._make_grid()
        for i, (nm, val, tp) in enumerate(_blank_rows(m, getattr(self, "_spoke_ctx", None))):
            self._add_metric_row(g_bl, i, nm, val, tp)
        vbox.addLayout(g_bl)

        # ── Further measures that help interpret a call (only those present in the stored metrics) ──
        _groups = _extra_groups(m, getattr(self, "_spoke_ctx", None))
        for _title, _gtip, _grows in _groups:
            if _title == "Plausibility":
                continue                      # placed after the evidence tier below
            self._add_collapsible_group(vbox, _title, _gtip, _grows)

        # ── Damage (only if > 0) ──────────────────────────────────────────────
        _raw_tier = m.get("authenticity_tier")
        auth_badge = str(m.get("authenticity_badge") or "")
        if _raw_tier is None:
            # Same worst-sample rule as the tree, spider chart and payload
            # rollup (tier 0 "Rejected" counts as the worst), with the badge
            # taken from that sample.
            _raw_tier, _sample_badge = worst_sample_tier_and_badge(by_sample)
            if not auth_badge:
                auth_badge = _sample_badge
        elif not auth_badge:
            _, auth_badge = worst_sample_tier_and_badge({
                sid: sm for sid, sm in by_sample.items()
                if (sm or {}).get("authenticity_tier") is not None
                and int(sm["authenticity_tier"]) == int(_raw_tier)
            })
        # Keep auth_tier as Optional[int] -- tier 0 ("Rejected") is a real,
        # meaningful classification (relic_lca.py), not an absence of data,
        # so it must stay distinguishable from "no tier assessed at all".
        auth_tier = int(_raw_tier) if _raw_tier is not None else None
        rpm = float(m.get("reads_per_million") or 0)
        rel_ab = float(m.get("relative_abundance") or 0)
        eco = bool(m.get("eco_support"))
        pal = bool(m.get("pal_support"))
        fos = bool(m.get("fos_support"))
        bayes_mean = float(m.get("proportion_posterior_mean") or 0)
        est_dmg = float(m.get("estimated_damage_rate") or 0)

        if top_dmg > 0 or (auth_tier is not None and auth_badge):
            vbox.addWidget(self._make_section_header(
                "Damage and evidence",
                "Damage scores (C→T deamination), the evidence tier (hexagon = tier 1 = every assessable evidence line "
                "met;a yes/no tally, not an authenticity verdict), and the estimated damage rate.",
                "details.damage",
            ))
            g3 = self._make_grid()
            r = 0
            if top_dmg > 0:
                self._add_metric_row(g3, r, "Mean damage (%)", mean_damage_score_text(top_dmg)); r += 1
                # W23: replaces "Max damage" (a per-read maximum over the ~1% of reads with >= 3
                # reference C and G at the ends: noise that grows with depth) by the significance-gated
                # pooled terminal rates (first/last 5 positions), with a 95% lower bound.
                self._add_metric_row(g3, r, "Peak C→T 5' (%)",
                                     peak_rate_text(_tdmg["peak_ct"], _tdmg["lb_ct"])); r += 1
                self._add_metric_row(g3, r, "Peak G→A 3' (%)",
                                     peak_rate_text(_tdmg["peak_ga"], _tdmg["lb_ga"])); r += 1
                if _tdmg["from_descendant"] and _tdmg["source_name"]:
                    self._add_metric_row(g3, r, "Peak measured on", _tdmg["source_name"]); r += 1
            if auth_tier is not None and auth_badge:
                self._add_metric_row(g3, r, "Evidence tier",
                                     _tier_row_text(auth_tier, _TIER_GLYPHS.get(auth_tier, auth_badge), m,
                                                    _tier_fraction_text(m, getattr(self, '_spoke_ctx', None)))); r += 1
                _tt = _tier_tooltip_text(m, getattr(self, "_spoke_ctx", None))
                _fl = self._field_labels.get("Evidence tier")
                if _fl is not None and self._tips_enabled:
                    if isinstance(_fl, _ElidedLabel):
                        _fl.setExtraTip(_tt)
                    else:
                        _fl.setToolTip(_tt)
                _it = g3.itemAtPosition(r - 1, 1)
                if _it is not None and _it.widget() is not None:
                    _it.widget().setToolTip(_tt)
                g3.addWidget(ExplainerButton("tier.evidence"), r - 1, 2)      # W41a
                _why = _tier_row_why(m, getattr(self, "_spoke_ctx", None))
                if _why:
                    self._add_metric_row(g3, r, "Why", _why); r += 1          # visible, wrapped (was tooltip-only)
            if est_dmg > 0:
                self._add_metric_row(g3, r, "Est. damage rate", f"{est_dmg:.4f}"); r += 1
            vbox.addLayout(g3)

        for _title, _gtip, _grows in _groups:
            if _title == "Plausibility":
                self._add_collapsible_group(vbox, _title, _gtip, _grows)

        # ── Simulation Ground Truth (only when this run has simulation data) ──
        sim_n = int(m.get("simulation_n_simulated") or 0)
        sim_called = {
            str(k): int(v) for k, v in (m.get("simulation_called") or {}).items() if int(v) > 0
        }
        if sim_n > 0 or sim_called:
            vbox.addWidget(self._make_section_header(
                "Simulation Ground Truth",
                "Grading against known simulated-read ground truth (fillet score-simulation / "
                "--simulation). Two views: the reads CALLED at this node by outcome (what drives "
                "the node colour/pie in 'Simulation truth' colouring), and the reads that TRULY "
                "come from this taxon by fate (wherever they were called), plus recall/"
                "divergence/mean TAS."
            ))
            g_sim = self._make_grid()
            r = 0
            if sim_called:
                called_n = sum(sim_called.values())
                self._add_metric_row(
                    g_sim, r, "Reads called here by outcome",
                    f"{called_n:,}  (drives node colour; TN/unclassified have no node)"); r += 1
                for label, key, color in (
                    ("  called: exact species",     "TP_exact",        SIM_TP_EXACT),
                    ("  called: stopped at species","TP_conservative", SIM_TP_CONSERVATIVE),
                    ("  called: correct ancestor",  "pTP",             SIM_PTP),
                    ("  called: right genus, wrong species", "near_TP", SIM_NEAR_TP),
                    ("  called: wrong, same order/class",    "FP_moderate", SIM_FP_MODERATE),
                    ("  called: wrong, other phylum/kingdom", "FP_severe", SIM_FP_SEVERE),
                ):
                    cnt = sim_called.get(key, 0)
                    if cnt == 0:
                        continue
                    fl = self._make_field_label(label)
                    vl = self._make_value_label(f"{cnt:,}  ({cnt / called_n * 100:.1f}%)")
                    vl.setStyleSheet(
                        f"color: {color.name()}; font-family: Consolas, monospace; font-size: 9pt;"
                    )
                    g_sim.addWidget(fl, r, 0)
                    g_sim.addWidget(vl, r, 1)
                    r += 1
            elif str(m.get("simulation_colour_basis") or "") == "truth":
                self._add_metric_row(
                    g_sim, r, "Node colour basis",
                    "legacy truth-based; re-score to enable called-here colouring"); r += 1
            if sim_n > 0:
                self._add_metric_row(g_sim, r, "Simulated reads",
                                     f"{sim_n:,}  (truly from this taxon, by fate)"); r += 1
            for label, field, color in (
                ("TP exact",      "simulation_n_TP_exact",        SIM_TP_EXACT),
                ("TP conservative","simulation_n_TP_conservative", SIM_TP_CONSERVATIVE),
                ("pTP (ancestor)", "simulation_n_pTP",          SIM_PTP),
                ("Near TP",        "simulation_n_near_TP",      SIM_NEAR_TP),
                ("TN (dedup)",     "simulation_n_TN",           SIM_TN),
                ("FP moderate",    "simulation_n_FP_moderate",  SIM_FP_MODERATE),
                ("FP severe",      "simulation_n_FP_severe",    SIM_FP_SEVERE),
                ("Unclassified",   "simulation_n_unclassified", SIM_UNCLASSIFIED),
            ):
                cnt = int(m.get(field) or 0)
                if cnt == 0:
                    continue
                pct = cnt / sim_n * 100 if sim_n else 0.0
                fl = self._make_field_label(label)
                vl = self._make_value_label(f"{cnt:,}  ({pct:.1f}%)")
                vl.setStyleSheet(
                    f"color: {color.name()}; font-family: Consolas, monospace; font-size: 9pt;"
                )
                g_sim.addWidget(fl, r, 0)
                g_sim.addWidget(vl, r, 1)
                r += 1
            if sim_n > 0:
                self._add_metric_row(g_sim, r, "Recall",
                                     f"{float(m.get('simulation_recall') or 0):.3f}"); r += 1
                self._add_metric_row(g_sim, r, "Divergence",
                                     f"{float(m.get('simulation_divergence') or 0):.3f}"); r += 1
                self._add_metric_row(g_sim, r, "Mean TAS",
                                     f"{float(m.get('simulation_mean_tas') or 0):.3f}"); r += 1
            vbox.addLayout(g_sim)

        # ── Normalisation + Evidence ──────────────────────────────────────────
        if rpm > 0 or rel_ab > 0 or pal or fos or bayes_mean > 0:
            vbox.addWidget(self._make_section_header(
                "Abundance",
                "Normalised abundance metrics: reads-per-million (RPM) for cross-library "
                "comparison, relative abundance within this sample, and external support evidence "
                "(ecological reference, palynology, fossil record).",
                "details.support",
            ))
            g4 = self._make_grid()
            r = 0
            if rpm > 0:
                self._add_metric_row(g4, r, "RPM", f"{rpm:.2f}"); r += 1
            if rel_ab > 0:
                self._add_metric_row(g4, r, "Rel. abundance",
                                     f"{rel_ab:.6f}"); r += 1
            if bayes_mean > 0:
                ci_lo = float(m.get("proportion_ci_low") or 0)
                ci_hi = float(m.get("proportion_ci_high") or 0)
                self._add_metric_row(g4, r, "Bayes proportion",
                                     f"{bayes_mean:.4f}  [{ci_lo:.4f}–{ci_hi:.4f}]"); r += 1
            # Eco support now lives in the Plausibility group (tri-state: yes / checked: no / not checked).
            # The data model records no 'checked' flag for palynology or fossils, so those stay yes-only.
            if pal:
                self._add_metric_row(g4, r, "Pal support", "yes"); r += 1
            if fos:
                self._add_metric_row(g4, r, "Fos support", "yes"); r += 1
            vbox.addLayout(g4)

        # ── Deconvolution (only if present) ───────────────────────────────────
        deconv = node.get("deconvolution")
        if deconv:
            vbox.addWidget(self._make_section_header(
                "Deconvolution",
                "Within-clade mixture model: species-level proportions within this genus/family, "
                "inferred by comparing alignment scores against a per-clade mini reference database."
            ))
            deconv_grid = QGridLayout()
            deconv_grid.setContentsMargins(0, 0, 0, 0)
            deconv_grid.setHorizontalSpacing(10)
            deconv_grid.setVerticalSpacing(2)
            deconv_grid.setColumnMinimumWidth(0, 130)   # W39
            deconv_grid.setColumnStretch(1, 1)
            for di, drow in enumerate(deconv):
                sp_name = str(drow.get("name") or "?")
                prop = float(drow.get("proportion") or 0)
                ci_lo = float(drow.get("ci_low") or 0)
                ci_hi = float(drow.get("ci_high") or 0)
                bf = float(drow.get("bayes_factor") or 0)
                name_lbl = _ElidedLabel(sp_name, max_width=self.LABEL_MAX_W)
                name_lbl.setStyleSheet("color: #7890a0; font-size: 9pt;")
                name_lbl.setMaximumWidth(self.LABEL_MAX_W)
                val_lbl = self._make_value_label(
                    f"{prop:.3f}  [{ci_lo:.3f}–{ci_hi:.3f}]  BF={bf:.1f}"
                )
                deconv_grid.addWidget(name_lbl, di, 0)
                deconv_grid.addWidget(val_lbl, di, 1)
                # Register "Deconvolution" tip on the first entry's label only
                if di == 0:
                    self._field_labels["Deconvolution"] = name_lbl
                    if self._tips_enabled:
                        name_lbl.setExtraTip(self._FIELD_TIPS.get("Deconvolution", ""))
                        name_lbl.setCursor(Qt.WhatsThisCursor)
            vbox.addLayout(deconv_grid)

        # ── Child distribution (LCA soft-call) ────────────────────────────────
        # Show when cumulative >> direct (reads collapsed to this rank by LCA)
        child_dist_raw = m.get("child_distribution") or ""
        top_child_name = str(m.get("top_child_name") or "")
        top_child_frac = float(m.get("top_child_fraction") or 0)
        if child_dist_raw and top_child_frac > 0:
            import json as _json
            try:
                child_dist = _json.loads(child_dist_raw)
            except (ValueError, TypeError):
                child_dist = {}
            if child_dist:
                vbox.addWidget(self._make_section_header(
                    "Child distribution",
                    "Fraction of this taxon's clade reads in each direct child sub-clade. "
                    "High values indicate a probable sub-clade source despite conservative LCA assignment."
                ))
                # Register tip on the section header's label
                cd_grid = QGridLayout()
                cd_grid.setContentsMargins(0, 0, 0, 0)
                cd_grid.setHorizontalSpacing(8)
                cd_grid.setVerticalSpacing(3)
                cd_grid.setColumnStretch(2, 1)
                # Resolve child taxid → name from node children if available
                children_by_taxid: Dict[str, str] = {}
                for c in (node.get("children") or []):
                    ctid = str(c.get("taxid") or "")
                    cname = str(c.get("name") or ctid)
                    if ctid:
                        children_by_taxid[ctid] = cname
                for ci, (taxid, frac) in enumerate(
                    sorted(child_dist.items(), key=lambda kv: -kv[1])
                ):
                    child_name = children_by_taxid.get(taxid, taxid)
                    name_lbl = _ElidedLabel(child_name, max_width=110)
                    name_lbl.setStyleSheet("color: #7890a0; font-size: 9pt;")
                    name_lbl.setMaximumWidth(110)
                    if ci == 0:
                        # Register tip on first entry
                        self._field_labels["Child distribution"] = name_lbl
                        if self._tips_enabled:
                            name_lbl.setExtraTip(self._FIELD_TIPS.get("Child distribution", ""))
                            name_lbl.setCursor(Qt.WhatsThisCursor)
                    # Proportional bar
                    bar_outer = QFrame()
                    bar_outer.setFixedHeight(10)
                    bar_outer.setFixedWidth(72)
                    bar_outer.setStyleSheet("background: #1e2a38; border-radius: 3px;")
                    bar_inner = QFrame(bar_outer)
                    bar_inner.setFixedHeight(10)
                    bar_w = max(4, int(frac * 70))   # W39: was 120 (forced horizontal scrolling)
                    bar_inner.setFixedWidth(bar_w)
                    hue = int(200 - frac * 140)  # blue→orange as fraction increases
                    bar_inner.setStyleSheet(
                        f"background: hsl({hue}, 70%, 55%); border-radius: 3px;"
                    )
                    pct_lbl = QLabel(f"{frac * 100:.1f}%")
                    pct_lbl.setStyleSheet(
                        "color: palette(window-text); font-family: Consolas, monospace; font-size: 9pt;"
                    )
                    pct_lbl.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
                    cd_grid.addWidget(name_lbl,  ci, 0)
                    cd_grid.addWidget(bar_outer,  ci, 1)
                    cd_grid.addWidget(pct_lbl,    ci, 2)
                vbox.addLayout(cd_grid)

        # ── Flags ──────────────────────────────────────────────────────────────
        vbox.addWidget(self._make_section_header("Flags"))
        if flags:
            for flag in flags:
                fl_lbl = QLabel(flag)
                fl_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; margin-left: 8px;")
                vbox.addWidget(fl_lbl)
        else:
            no_flags = QLabel("No flags.")
            no_flags.setStyleSheet("color: #7890a0; font-style: italic; font-size: 9pt;")
            vbox.addWidget(no_flags)

        # ── Per-sample reads ───────────────────────────────────────────────────
        sample_rows_with_reads = [
            (sid, int((sm or {}).get("hard_reads") or 0),
             float((sm or {}).get("mean_damage_score") or 0))
            for sid, sm in sorted(by_sample.items())
        ]
        sample_rows_with_reads = [(s, r2, d) for s, r2, d in sample_rows_with_reads if r2 > 0]
        if sample_rows_with_reads:
            vbox.addWidget(self._make_section_header("Per Sample"))

            max_sr = max(r2 for _, r2, _ in sample_rows_with_reads)
            samp_grid = QGridLayout()
            samp_grid.setContentsMargins(0, 2, 0, 2)
            samp_grid.setHorizontalSpacing(6)
            samp_grid.setVerticalSpacing(3)
            samp_grid.setColumnStretch(3, 1)

            BAR_MAX_W = 50   # W39: narrower so a per-sample row fits a ~240 px dock without horizontal scrolling

            for si, (sid, sr, dmg_s) in enumerate(sample_rows_with_reads):
                col_qc = self._sample_colors.get(sid, C_BLUE)
                col_hex = col_qc.name()

                # Colour dot
                dot = QLabel()
                dot.setFixedSize(10, 10)
                dot.setStyleSheet(
                    f"background-color: {col_hex}; border-radius: 2px;"
                )
                samp_grid.addWidget(dot, si, 0, Qt.AlignCenter)

                # Sample name — elided to avoid expanding the panel
                name_lbl = _ElidedLabel(sid, max_width=80)   # W39: real elision (was hard-clipped)
                name_lbl.setStyleSheet(f"color: {col_hex}; font-size: 9pt;")
                name_lbl.setMaximumWidth(80)
                samp_grid.addWidget(name_lbl, si, 1)

                # Read count; damage moved to tooltip to keep column narrow
                count_lbl = QLabel(f"{sr:,}")
                count_lbl.setStyleSheet(
                    "color: palette(window-text); font-family: Consolas, monospace; font-size: 9pt;"
                )
                count_lbl.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
                count_lbl.setMaximumWidth(75)
                if dmg_s > 0:
                    count_lbl.setToolTip(f"dmg = {dmg_s:.3f}")
                samp_grid.addWidget(count_lbl, si, 2)

                # Horizontal bar (styled QFrame, width proportional to reads)
                bar_w = max(2, int(BAR_MAX_W * sr / max_sr)) if max_sr > 0 else 2
                bar = QFrame()
                bar.setFixedHeight(8)
                bar.setFixedWidth(bar_w)
                bar.setStyleSheet(
                    f"background-color: {col_hex}; border-radius: 2px;"
                )
                samp_grid.addWidget(bar, si, 3, Qt.AlignLeft | Qt.AlignVCenter)

            vbox.addLayout(samp_grid)

        vbox.addStretch()

        # Swap in the new inner widget
        self._inner = inner
        self._scroll.setWidget(inner)

        # Update spider graph with this node's metrics
        self._spider.set_node(m, label=name, ctx=getattr(self, "_spoke_ctx", None))

    def show_multi_nodes(self, nodes: List[dict]) -> None:
        """Show aggregate stats for multiple selected taxa."""
        self._last_show_mode = "multi"
        self._last_shown_multi_nodes = nodes
        n = len(nodes)
        self._title.setText(f"{n} taxa selected")
        self._notes_taxid = ""
        self._notes_edit.blockSignals(True)
        self._notes_edit.clear()
        self._notes_edit.blockSignals(False)
        self._notes_edit.setEnabled(False)
        self._notes_edit.setPlaceholderText("Notes not available for multi-selection.")
        self._breadcrumb.setVisible(False)
        self._breadcrumb_toggle.setVisible(False)
        self._field_labels.clear()

        # Aggregate totals
        total_reads = sum(int((n_.get("metrics") or {}).get("hard_reads") or 0) for n_ in nodes)
        total_weighted = sum(float((n_.get("metrics") or {}).get("weighted_reads") or 0) for n_ in nodes)
        # W23: read-weighted (a plain mean of node means over-weights tiny taxa)
        _dw = [(float((n_.get("metrics") or {}).get("mean_damage_score") or 0),
                float((n_.get("metrics") or {}).get("hard_reads") or 0)) for n_ in nodes]
        _dtw = sum(w for _v, w in _dw)
        mean_dmg = (sum(v * w for v, w in _dw) / _dtw if _dtw > 0
                    else (sum(v for v, _w in _dw) / len(_dw) if _dw else 0.0))

        inner = QWidget()
        inner.setStyleSheet("background: #131a28;")
        vbox = QVBoxLayout(inner)
        vbox.setContentsMargins(4, 4, 4, 8)
        vbox.setSpacing(2)

        vbox.addWidget(self._make_section_header("Selection Summary"))
        g = self._make_grid()
        self._add_metric_row(g, 0, "Total reads", f"{total_reads:,}")
        self._add_metric_row(g, 1, "Total weighted", f"{total_weighted:.1f}")
        self._add_metric_row(g, 2, "Mean damage (%)", mean_damage_score_text(mean_dmg))
        vbox.addLayout(g)

        vbox.addWidget(self._make_section_header("Selected Taxa"))

        # Per-node table: name | rank | reads | damage | tier
        tbl = QTableWidget(n, 5)
        tbl.setHorizontalHeaderLabels(["Name", "Rank", "Reads", "Mean damage (%)", "Tier"])
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        tbl.setSelectionMode(QAbstractItemView.NoSelection)
        tbl.verticalHeader().setVisible(False)
        tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        tbl.setAlternatingRowColors(True)
        tbl.setStyleSheet(
            "font-size: 8pt; color: #e6edf3; background: #131a28; alternate-background-color: #192030;"
        )
        # Let the table expand to fill available scroll area (no hard max)
        tbl.setMinimumHeight(min(n * 24 + 32, 120))

        for row, nd in enumerate(nodes):
            m = nd.get("metrics") or {}
            nd_reads = int(m.get("hard_reads") or 0)
            nd_dmg = float(m.get("mean_damage_score") or 0)
            nd_tier = m.get("authenticity_tier")
            nd_badge = m.get("authenticity_badge") or ""
            tier_str = f"{nd_tier}{_TIER_GLYPHS.get(nd_tier, '') if nd_badge else ''}" if nd_tier is not None else "—"
            from ..tier_symbols import tier_hex_map as _tier_hex_map   # the unified T1-T6 symbol palette
            color_hex = _tier_hex_map(include_zero=True).get(nd_tier if nd_tier is not None else -1, "#e6edf3")
            cells = [
                nd.get("name") or str(nd.get("taxid") or "?"),
                nd.get("rank") or "no rank",
                f"{nd_reads:,}",
                mean_damage_score_text(nd_dmg) if nd_dmg > 0 else "—",
                tier_str,
            ]
            for col, txt in enumerate(cells):
                item = QTableWidgetItem(txt)
                if col == 4 and nd_tier is not None:
                    item.setForeground(QBrush(QColor(color_hex)))
                tbl.setItem(row, col, item)

        vbox.addWidget(tbl)
        # No addStretch() — table expands to fill the scroll area

        self._inner = inner
        self._scroll.setWidget(inner)

        # Update spider with averaged metrics across selected nodes
        all_metrics = [nd.get("metrics") or {} for nd in nodes]
        self._spider.set_nodes(all_metrics, ctx=getattr(self, "_spoke_ctx", None))

    def _ensure_notes_enabled(self) -> None:
        """Re-enable notes area (called when single node shown after multi-select)."""
        self._notes_edit.setEnabled(True)
        self._notes_edit.setPlaceholderText("Type notes about this taxon here…")

    def clear(self) -> None:
        """Reset panel to 'No selection' state."""
        self._last_show_mode = None
        self._last_shown_node = None
        self._last_shown_lineage = None
        self._last_shown_multi_nodes = None
        self._title.setText("No selection")
        self._breadcrumb.setText("")
        self._breadcrumb.setVisible(False)
        self._breadcrumb_toggle.setVisible(False)
        self._breadcrumb_toggle.setText("▶ Lineage")
        self._notes_taxid = None
        self._notes_edit.blockSignals(True)
        self._notes_edit.clear()
        self._notes_edit.blockSignals(False)
        self._ensure_notes_enabled()
        self._spider.clear()
        inner = QWidget()
        self._scroll.setWidget(inner)
        self._inner = inner

    def _refresh_display(self) -> None:
        """Manually re-render the panel (spider + metrics) from the last real
        selection. Band-aid escape hatch for 2026-09-22's reported case where
        this panel stops updating on new tree clicks after heavy rapid
        clicking/view-switching -- does not fix the underlying cause, just
        gives a way to force a fresh render without re-clicking the taxon."""
        if self._last_show_mode == "single" and self._last_shown_node is not None:
            self.show_node(self._last_shown_node, lineage=self._last_shown_lineage)
        elif self._last_show_mode == "multi" and self._last_shown_multi_nodes is not None:
            self.show_multi_nodes(self._last_shown_multi_nodes)


# ─── Sample metadata dialog ───────────────────────────────────────────────────

_META_FIELDS = [
    ("depth",        "Depth (m)",         "Sediment depth or stratigraphic position (metres)"),
    ("age",          "Age (BP)",          "Radiocarbon / calibrated age before present"),
    ("site",         "Site / location",   "Site name or geographic location"),
    ("type",         "Sample type",       "e.g. sediment, bone, environmental, coprolite"),
    ("notes",        "Notes",             "Free-text notes"),
]


class _SampleMetadataDialog(QDialog):
    """View and edit per-sample metadata stored in QSettings."""

    def __init__(self, sample_id: str, db_hash: str,
                 settings: QSettings, parent=None) -> None:
        super().__init__(parent)
        self._sample_id = sample_id
        self._db_hash = db_hash
        self._settings = settings
        self.setWindowTitle(f"Metadata — {sample_id}")
        self.setMinimumWidth(420)

        layout = QVBoxLayout(self)
        layout.setSpacing(8)

        title = QLabel(f"<b>{sample_id}</b>")
        title.setStyleSheet("font-size: 12pt;")
        layout.addWidget(title)

        form = QFormLayout()
        form.setLabelAlignment(Qt.AlignRight)
        form.setSpacing(6)

        self._edits: Dict[str, QLineEdit] = {}
        for key, label, tip in _META_FIELDS:
            edit = QLineEdit()
            edit.setToolTip(tip)
            edit.setPlaceholderText(tip)
            val = self._load(key)
            if val:
                edit.setText(val)
            self._edits[key] = edit
            form.addRow(f"{label}:", edit)

        layout.addLayout(form)

        btns = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        btns.accepted.connect(self._save)
        btns.rejected.connect(self.reject)
        layout.addWidget(btns)

    def _key(self, field: str) -> str:
        return f"sampleMeta/{self._db_hash}/{self._sample_id}/{field}"

    def _load(self, field: str) -> str:
        if not self._db_hash:
            return ""
        return self._settings.value(self._key(field), "")

    def _save(self) -> None:
        for key, edit in self._edits.items():
            val = edit.text().strip()
            if val:
                self._settings.setValue(self._key(key), val)
            else:
                self._settings.remove(self._key(key))
        self.accept()


# ─── Sample filter dock ───────────────────────────────────────────────────────

# ─── Sample panel column indices ──────────────────────────────────────────────
_COL_SAMPLE = 0   # sample name + checkbox
_COL_COLOR  = 1   # colour swatch (narrow, click to pick)
_COL_TYPE   = 2   # type badge
_COL_SITE   = 3
_COL_STRAT  = 4
_COL_DEPTH  = 5
_COL_AGE    = 6
_N_SAMPLE_COLS = 7
_COL_TO_META = {_COL_SITE: "site", _COL_STRAT: "stratum",
                _COL_DEPTH: "depth", _COL_AGE: "age"}
_META_TO_COL = {v: k for k, v in _COL_TO_META.items()}


class _SampleTreeWidget(QTreeWidget):
    """Sortable, drag-reorderable sample list with metadata columns."""

    order_changed = Signal(list)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setHeaderLabels(
            ["Sample", "", "Type", "Site", "Stratum/Unit", "Depth (m)", "Age (cal BP)"]
        )
        self.setColumnCount(_N_SAMPLE_COLS)
        self.setDragDropMode(QAbstractItemView.InternalMove)
        self.setDefaultDropAction(Qt.MoveAction)
        self.setSortingEnabled(False)
        self.setIndentation(0)
        self.setRootIsDecorated(False)
        self.setAlternatingRowColors(True)
        self.setSelectionMode(QAbstractItemView.NoSelection)
        self.setFrameShape(QFrame.NoFrame)
        hdr = self.header()
        hdr.setStretchLastSection(False)
        hdr.setSectionResizeMode(QHeaderView.Interactive)
        hdr.setMinimumSectionSize(14)
        self.setColumnWidth(_COL_SAMPLE, 150)
        self.setColumnWidth(_COL_COLOR, 18)
        hdr.setSectionResizeMode(_COL_COLOR, QHeaderView.Fixed)
        # W57: widths that fit the header text (was 34 px for "Type" -> "Typ"; Stratum/Unit and Age clipped);
        # the columns stay user-resizable, the dock scrolls horizontally, and every header has a tooltip.
        _fm = hdr.fontMetrics()
        for _c, _txt, _w in ((_COL_TYPE, "Type", 48), (_COL_SITE, "Site", 56), (_COL_STRAT, "Stratum/Unit", 96),
                             (_COL_DEPTH, "Depth (m)", 74), (_COL_AGE, "Age (cal BP)", 92)):
            self.setColumnWidth(_c, max(_w, _fm.horizontalAdvance(_txt) + 16))
        hdr.setMinimumSectionSize(14)
        _tips = {_COL_SAMPLE: "Sample name (drag rows to reorder)", _COL_COLOR: "Sample colour",
                 _COL_TYPE: "Sample type (click a badge to cycle)", _COL_SITE: "Site / location",
                 _COL_STRAT: "Stratum / unit", _COL_DEPTH: "Depth (m)", _COL_AGE: "Age (cal BP)"}
        _hi = self.headerItem()
        for _c, _t in _tips.items():
            _hi.setToolTip(_c, _t)

    def dropEvent(self, event) -> None:
        super().dropEvent(event)
        order = [
            self.topLevelItem(i).data(_COL_SAMPLE, Qt.UserRole)
            for i in range(self.topLevelItemCount())
        ]
        self.order_changed.emit([s for s in order if s])


class _SampleTypePickerDialog(QDialog):
    """Modal type-picker: scrollable grid of badge + name + description."""

    def __init__(self, current_type: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Select Sample Type")
        self.setMinimumWidth(500)
        self._chosen = current_type

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(6)

        lbl = QLabel("Choose a sample type:")
        lbl.setFont(QFont("Segoe UI", 9))
        layout.addWidget(lbl)

        self._list = QListWidget()
        self._list.setAlternatingRowColors(True)
        self._list.setFrameShape(QFrame.NoFrame)
        self._list.setSpacing(1)

        for key, badge, color, desc in SampleFilterPanel._SAMPLE_TYPES:
            if key == "unset":
                continue
            item = QListWidgetItem()
            item.setData(Qt.UserRole, key)

            row = QWidget()
            rl = QHBoxLayout(row)
            rl.setContentsMargins(4, 3, 4, 3)
            rl.setSpacing(8)

            bdg = QLabel(badge)
            bdg.setFixedSize(32, 18)
            bdg.setAlignment(Qt.AlignCenter)
            bdg.setStyleSheet(
                f"background:{color}; color:#000; border-radius:3px; "
                f"font-size:7pt; font-weight:bold;"
            )
            rl.addWidget(bdg)

            name_lbl = QLabel(key.replace("_", " ").title())
            name_lbl.setFixedWidth(150)
            name_lbl.setFont(QFont("Segoe UI", 9, QFont.Bold))
            rl.addWidget(name_lbl)

            desc_lbl = QLabel(desc)
            desc_lbl.setStyleSheet(f"color:{C_DIM.name()}; font-size:8pt;")
            desc_lbl.setWordWrap(True)
            rl.addWidget(desc_lbl, 1)

            item.setSizeHint(QSize(0, 28))
            self._list.addItem(item)
            self._list.setItemWidget(item, row)

            if key == current_type:
                self._list.setCurrentItem(item)

        self._list.itemDoubleClicked.connect(self._on_double_click)
        layout.addWidget(self._list)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(self._on_ok)
        btns.rejected.connect(self.reject)
        layout.addWidget(btns)

    def _on_double_click(self, item) -> None:
        self._chosen = item.data(Qt.UserRole)
        self.accept()

    def _on_ok(self) -> None:
        item = self._list.currentItem()
        if item:
            self._chosen = item.data(Qt.UserRole)
        self.accept()

    def chosen_type(self) -> str:
        return self._chosen


class SampleFilterPanel(QWidget):
    filter_changed = Signal()
    types_changed = Signal()
    order_changed = Signal(list)

    # Each entry: (key, badge_text, hex_color, description)
    _SAMPLE_TYPES = [
        ("unset",              "?",   "#7890a0", "Not yet assigned"),
        # ── Skeletal / hard tissue ──────────────────────────────────────────
        ("bone",               "BON", "#e08028", "Cortical or trabecular bone; primary aDNA substrate in bioarchaeology"),
        ("tooth",              "TOO", "#d4a040", "Dental tissue (cementum, dentine, enamel); often better-preserved than bone"),
        ("dental_calculus",    "CAL", "#c8b830", "Calcified dental plaque; direct source of ancient oral microbiome"),
        ("eggshell",           "EGG", "#a8c870", "Archaeological or sub-fossil eggshell; inorganic carbonate matrix"),
        # ── Soft / preserved tissue ─────────────────────────────────────────
        ("mummified_tissue",   "MUM", "#9050c8", "Desiccated, frozen, or chemically preserved soft tissue"),
        ("hair",               "HAI", "#20b8c0", "Keratinous hair or feather; good for mitochondrial DNA"),
        ("coprolite",          "COP", "#8b4513", "Fossilised or desiccated feces; dietary and gut microbiome evidence"),
        ("intestinal_content", "INT", "#c03820", "Gut content from mummified or frozen specimens"),
        # ── Plant material ───────────────────────────────────────────────────
        ("seed",               "SEE", "#50b840", "Archaeobotanical seeds or grains"),
        ("leaf",               "LEA", "#38a030", "Herbarium specimen or sub-fossil leaf"),
        ("wood",               "WOD", "#9c6020", "Timber, charred, or waterlogged wood"),
        ("plant_tissue",       "PLT", "#60c850", "General plant tissue — root, tuber, fruit, or stem"),
        ("bark",               "BRK", "#7a5030", "Bark or bark-derived product"),
        # ── Environmental substrates ─────────────────────────────────────────
        ("sediment",           "SED", "#3498e0", "Lake, marine, or cave sediment; palaeoenvironmental archive"),
        ("soil",               "SOI", "#5870a0", "Pedogenic soil or archaeological fill; higher microbial background than sediment"),
        ("ice",                "ICE", "#a0d8f0", "Ice core or permafrost cryogenic sample"),
        ("water",              "WAT", "#2870c0", "Filtered lake, river, or marine water; environmental DNA survey"),
        ("air_filter",         "AIR", "#8898b0", "Aerosol filtration membrane; airborne eDNA, pollen, or fungal spores"),
        ("speleothem",         "SPL", "#b0c8d8", "Cave speleothem with trapped biological particles (stalagmite/stalactite)"),
        ("web",                "WEB", "#e8d840", "Spider web as passive environmental collector for airborne eDNA"),
        # ── Archaeological residues ──────────────────────────────────────────
        ("ceramic_residue",    "CER", "#c07850", "Organic residue from ceramic vessel interior (food, drink, processing)"),
        ("lithic_residue",     "LIT", "#909090", "Protein or DNA residue on stone tool surfaces (use-wear analysis)"),
        ("parchment",          "PRC", "#d4c090", "Parchment or vellum; mammalian skin-derived writing substrate"),
        ("adhesive",           "ADH", "#b87020", "Ancient adhesive — birch tar, mastic, pitch, or plant resin"),
        # ── Controls ────────────────────────────────────────────────────────
        ("positive_ctrl",      "POS", "#20c0b0", "Known positive control with defined reference taxa"),
        ("negative_ctrl",      "NEG", "#e03838", "Extraction blank or PCR negative control; no expected biological signal"),
        ("environmental_ctrl", "ENC", "#3060c0", "Field blank or environmental swab; background contamination reference"),
        # ── Catch-all ───────────────────────────────────────────────────────
        ("other",              "OTH", "#c8a010", "Custom or unclassified sample type"),
    ]
    _COLOR_BY_OPTIONS = [
        ("manual",  "Manual"),
        ("type",    "By type"),
        ("site",    "By site"),
        ("stratum", "By stratum"),
        ("depth",   "By depth"),
        ("age",     "By age"),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)
        self._settings = QSettings("TackleBox", "Fillet")
        self._db_hash: str = ""
        self._db_path: str = ""
        self._samples: List[str] = []
        self._colors: Dict[str, QColor] = {}
        self._items: Dict[str, QTreeWidgetItem] = {}
        self._groups: Dict[str, List[str]] = {}
        self._active_group: Optional[str] = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)

        # ── Header ────────────────────────────────────────────────────────────
        hdr = QHBoxLayout()
        lbl = QLabel("Samples")
        lbl.setFont(QFont("Segoe UI", 10, QFont.Bold))
        hdr.addWidget(lbl)
        hdr.addWidget(ExplainerButton("samples.types"))      # W41a
        hdr.addStretch()
        btn_sheet = QPushButton("Add Samples…")
        btn_sheet.setFixedHeight(22)
        btn_sheet.setToolTip(
            "Load TSV/CSV with columns: sample_id, type, site, stratum, depth, age, group"
        )
        btn_sheet.clicked.connect(self._load_samplesheet)
        hdr.addWidget(btn_sheet)
        layout.addLayout(hdr)

        # ── Sort / Color-by controls ──────────────────────────────────────────
        ctrl = QHBoxLayout()
        ctrl.setSpacing(4)
        _dim = f"color: {C_DIM.name()}; font-size: 8pt;"
        lbl_s = QLabel("Sort:")
        lbl_s.setStyleSheet(_dim)
        ctrl.addWidget(lbl_s)
        self._sort_combo = QComboBox()
        self._sort_combo.setFixedHeight(20)
        self._sort_combo.setToolTip("Sort order (Manual = drag to reorder)")
        for label, col in [("Manual", -1), ("Sample", _COL_SAMPLE), ("Site", _COL_SITE),
                            ("Stratum", _COL_STRAT), ("Depth", _COL_DEPTH), ("Age", _COL_AGE)]:
            self._sort_combo.addItem(label, col)
        self._sort_combo.currentIndexChanged.connect(self._on_sort_by_changed)
        ctrl.addWidget(self._sort_combo)
        ctrl.addSpacing(6)
        lbl_c = QLabel("Color:")
        lbl_c.setStyleSheet(_dim)
        ctrl.addWidget(lbl_c)
        self._color_by_combo = QComboBox()
        self._color_by_combo.setFixedHeight(20)
        self._color_by_combo.setToolTip(
            "Auto-assign sample colours based on a metadata field.\n"
            "Affects the tree colour-by-sample view, damage overlay, and all other plots."
        )
        for key, label in self._COLOR_BY_OPTIONS:
            self._color_by_combo.addItem(label, key)
        self._color_by_combo.currentIndexChanged.connect(self._on_color_by_changed)
        ctrl.addWidget(self._color_by_combo)
        ctrl.addStretch()
        # W39: let the combos shrink (they set the left dock's minimum width to ~300 px)
        for _cb in (self._sort_combo, self._color_by_combo):
            _cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            _cb.setMinimumContentsLength(4)
            _cb.setMinimumWidth(62)
        layout.addLayout(ctrl)

        # ── Group filter row ──────────────────────────────────────────────────
        self._group_row = QHBoxLayout()
        self._group_row.setSpacing(3)
        layout.addLayout(self._group_row)

        # ── Tree widget ───────────────────────────────────────────────────────
        self._tree = _SampleTreeWidget()
        self._tree.order_changed.connect(self._on_order_changed)
        self._tree.itemChanged.connect(self._on_item_changed)
        self._tree.itemClicked.connect(self._on_item_clicked)
        self._tree.itemDoubleClicked.connect(self._on_item_double_clicked)
        self._tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self._tree.customContextMenuRequested.connect(self._on_tree_context_menu)
        layout.addWidget(self._tree)

        # ── Bottom buttons ────────────────────────────────────────────────────
        btn_row = QHBoxLayout()
        btn_all = QPushButton("All")
        btn_all.setFixedHeight(20)
        btn_all.clicked.connect(self._select_all)
        btn_none = QPushButton("None")
        btn_none.setFixedHeight(20)
        btn_none.clicked.connect(self._select_none)
        btn_new_grp = QPushButton("+ Group")
        btn_new_grp.setFixedHeight(20)
        btn_new_grp.setToolTip("Create a named group from checked samples")
        btn_new_grp.clicked.connect(self._new_group_from_selection)
        btn_row.addWidget(btn_all)
        btn_row.addWidget(btn_none)
        btn_row.addStretch()
        btn_row.addWidget(btn_new_grp)
        layout.addLayout(btn_row)

        self._rebuild_group_row()

    # ── Backward-compat shim so external code can test `sid in _checks` ───────
    @property
    def _checks(self):
        return self._items

    # ── Public API ────────────────────────────────────────────────────────────

    def set_samples(self, samples: List[str], colors: Dict[str, QColor],
                    db_path: str = "") -> None:
        self._db_hash = _hash_path(db_path) if db_path else ""
        self._db_path = db_path
        self._samples = list(samples)
        self._colors = dict(colors)
        self._groups = {}
        if self._db_hash:
            raw = self._settings.value(f"sampleMeta/{self._db_hash}/groups", None)
            if raw:
                try:
                    self._groups = json.loads(raw)
                except Exception:
                    pass
        self._active_group = None
        self._rebuild_sample_rows()
        self._rebuild_group_row()

    def selected_samples(self) -> Optional[List[str]]:
        """Checked sample IDs, or None if there are no known samples at all
        (e.g. a legacy `.fillet` file predating the "samples" meta key, or a
        genuinely empty/all-unclassified run -- self._samples/the checkbox
        tree itself has zero rows). This is deliberately distinct from an
        empty LIST, which means real rows exist and the user explicitly
        unchecked every one of them. Every downstream consumer treats None
        as "no filter active" and [] as "show nothing" -- collapsing the
        "nothing to filter" case into [] would make it indistinguishable
        from a genuine all-unchecked selection and wrongly hide real data."""
        if self._tree.topLevelItemCount() == 0:
            return None
        return [
            self._tree.topLevelItem(i).data(_COL_SAMPLE, Qt.UserRole)
            for i in range(self._tree.topLevelItemCount())
            if (self._tree.topLevelItem(i).checkState(_COL_SAMPLE) == Qt.Checked
                and bool(self._tree.topLevelItem(i).flags() & Qt.ItemIsEnabled))
        ]

    def get_typed_colors(self) -> Dict[str, QColor]:
        mode = self._color_by_combo.currentData()
        if mode == "type":
            type_map = {k: QColor(c) for k, _, c, *__ in self._SAMPLE_TYPES if k != "unset"}
            return {sid: type_map.get(self._get_type(sid), self._colors.get(sid, C_BLUE))
                    for sid in self._samples}
        if mode in ("site", "stratum", "depth", "age"):
            unique: List[str] = []
            for sid in self._samples:
                v = self._get_meta(sid, mode) or ""
                if v not in unique:
                    unique.append(v)
            val_col = {v: QColor(SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)])
                       for i, v in enumerate(unique)}
            return {sid: val_col.get(self._get_meta(sid, mode) or "", C_BLUE)
                    for sid in self._samples}
        # "manual"
        return {sid: self._colors.get(sid, C_BLUE) for sid in self._samples}

    # ── Internal build / update ───────────────────────────────────────────────

    def _rebuild_sample_rows(self) -> None:
        self._tree.blockSignals(True)
        self._tree.clear()
        self._items.clear()
        effective = self.get_typed_colors()
        for sid in self._samples:
            item = QTreeWidgetItem()
            item.setData(_COL_SAMPLE, Qt.UserRole, sid)
            item.setText(_COL_SAMPLE, sid)
            item.setCheckState(_COL_SAMPLE, Qt.Checked)
            item.setFlags(
                Qt.ItemIsEnabled | Qt.ItemIsUserCheckable
                | Qt.ItemIsDragEnabled | Qt.ItemIsDropEnabled
            )
            # Color swatch column — background filled, click to pick
            c = effective.get(sid, C_BLUE)
            item.setBackground(_COL_COLOR, QBrush(c))
            item.setToolTip(_COL_COLOR, "Click to change sample colour")
            item.setForeground(_COL_SAMPLE, QBrush(c))
            # Type badge
            type_key = self._get_type(sid)
            badge_text, badge_color = self._type_info(type_key)
            item.setText(_COL_TYPE, badge_text)
            item.setTextAlignment(_COL_TYPE, Qt.AlignCenter)
            item.setBackground(_COL_TYPE, QBrush(QColor(badge_color)))
            item.setForeground(_COL_TYPE, QBrush(QColor("#000000")))
            item.setToolTip(_COL_TYPE, f"Type: {type_key} — click to cycle")
            # Metadata columns
            for col, field in _COL_TO_META.items():
                item.setText(col, self._get_meta(sid, field))
                item.setForeground(col, QBrush(C_DIM))
            self._tree.addTopLevelItem(item)
            self._items[sid] = item
        self._tree.blockSignals(False)

    def _update_swatches(self) -> None:
        """Repaint all colour-column cells to reflect the current Color-by setting."""
        effective = self.get_typed_colors()
        self._tree.blockSignals(True)
        for sid, item in self._items.items():
            c = effective.get(sid, C_BLUE)
            item.setBackground(_COL_COLOR, QBrush(c))
            item.setForeground(_COL_SAMPLE, QBrush(c))
        self._tree.blockSignals(False)

    # ── Item event handlers ───────────────────────────────────────────────────

    def _on_item_changed(self, item, col: int) -> None:
        if col == _COL_SAMPLE:
            self.filter_changed.emit()

    def _on_item_clicked(self, item, col: int) -> None:
        sid = item.data(_COL_SAMPLE, Qt.UserRole)
        if not sid:
            return
        if col == _COL_COLOR:
            self._pick_sample_color(sid)
        elif col == _COL_TYPE:
            self._show_type_dialog(sid)

    def _on_item_double_clicked(self, item, col: int) -> None:
        sid = item.data(_COL_SAMPLE, Qt.UserRole)
        if not sid or col not in _COL_TO_META:
            return
        field = _COL_TO_META[col]
        field_name = self._tree.headerItem().text(col)
        new_val, ok = QInputDialog.getText(
            self, f"Edit {field_name}", f"{field_name} for {sid}:",
            text=item.text(col),
        )
        if not ok:
            return
        self._tree.blockSignals(True)
        item.setText(col, new_val)
        self._tree.blockSignals(False)
        self._set_meta(sid, field, new_val)
        if self._color_by_combo.currentData() == field:
            self._update_swatches()
            self.filter_changed.emit()

    def _on_tree_context_menu(self, pos) -> None:
        item = self._tree.itemAt(pos)
        if not item:
            return
        sid = item.data(_COL_SAMPLE, Qt.UserRole)
        if sid:
            self._sample_context_menu(sid, self._tree.viewport().mapToGlobal(pos))

    def _on_order_changed(self, new_order: list) -> None:
        self._samples = new_order
        self.order_changed.emit(new_order)
        self.filter_changed.emit()

    def _on_sort_by_changed(self) -> None:
        col = self._sort_combo.currentData()
        if col == -1:
            self._tree.setSortingEnabled(False)
            self._tree.setDragDropMode(QAbstractItemView.InternalMove)
        else:
            self._tree.setDragDropMode(QAbstractItemView.NoDragDrop)
            self._tree.setSortingEnabled(True)
            self._tree.sortItems(col, Qt.AscendingOrder)
        self.filter_changed.emit()

    def _on_color_by_changed(self) -> None:
        self._update_swatches()
        self.filter_changed.emit()

    # ── Metadata get / set (stored in QSettings) ─────────────────────────────

    def _get_meta(self, sample_id: str, field: str) -> str:
        if not self._db_hash:
            return ""
        return self._settings.value(f"sampleMeta/{self._db_hash}/{sample_id}/{field}", "") or ""

    def _set_meta(self, sample_id: str, field: str, value: str) -> None:
        if self._db_hash:
            self._settings.setValue(f"sampleMeta/{self._db_hash}/{sample_id}/{field}", value)
        item = self._items.get(sample_id)
        if item and field in _META_TO_COL:
            self._tree.blockSignals(True)
            item.setText(_META_TO_COL[field], value)
            self._tree.blockSignals(False)

    # ── Group row ─────────────────────────────────────────────────────────────

    def _rebuild_group_row(self) -> None:
        while self._group_row.count():
            w_item = self._group_row.takeAt(0)
            w = w_item.widget()
            if w:
                w.deleteLater()

        all_btn = QPushButton("All")
        all_btn.setFixedHeight(20)
        all_btn.setCheckable(True)
        all_btn.setChecked(self._active_group is None)
        all_btn.clicked.connect(lambda: self._activate_group(None))
        self._group_row.addWidget(all_btn)

        for gname in self._groups:
            gbtn = QPushButton(gname)
            gbtn.setFixedHeight(20)
            gbtn.setCheckable(True)
            gbtn.setChecked(self._active_group == gname)
            gbtn.setContextMenuPolicy(Qt.CustomContextMenu)
            gbtn.customContextMenuRequested.connect(
                lambda pos, g=gname, b=gbtn: self._group_context_menu(g, b.mapToGlobal(pos))
            )
            gbtn.clicked.connect(lambda _c, g=gname: self._activate_group(g))
            self._group_row.addWidget(gbtn)

        self._group_row.addStretch()

    def _activate_group(self, group_name: Optional[str]) -> None:
        self._active_group = group_name
        self._rebuild_group_row()
        self._tree.blockSignals(True)
        if group_name is None:
            for item in self._items.values():
                item.setFlags(item.flags() | Qt.ItemIsEnabled)
        else:
            members = set(self._groups.get(group_name, []))
            for sid, item in self._items.items():
                if sid in members:
                    item.setFlags(item.flags() | Qt.ItemIsEnabled)
                    item.setCheckState(_COL_SAMPLE, Qt.Checked)
                else:
                    item.setFlags(item.flags() & ~Qt.ItemIsEnabled)
        self._tree.blockSignals(False)
        self.filter_changed.emit()

    def _group_context_menu(self, group_name: str, global_pos) -> None:
        menu = QMenu(self)
        act_del = QAction(f"Delete '{group_name}'", self)
        act_del.triggered.connect(lambda: self._delete_group(group_name))
        menu.addAction(act_del)
        menu.exec(global_pos)

    def _delete_group(self, group_name: str) -> None:
        self._groups.pop(group_name, None)
        self._save_groups()
        if self._active_group == group_name:
            self._active_group = None
        self._rebuild_group_row()

    # ── Type helpers ──────────────────────────────────────────────────────────

    def _get_type(self, sample_id: str) -> str:
        if not self._db_hash:
            return "unset"
        return self._settings.value(f"sampleMeta/{self._db_hash}/{sample_id}/type", "unset") or "unset"

    def _set_type(self, sample_id: str, type_key: str) -> None:
        if self._db_hash:
            self._settings.setValue(f"sampleMeta/{self._db_hash}/{sample_id}/type", type_key)
        item = self._items.get(sample_id)
        if item:
            badge_text, badge_color = self._type_info(type_key)
            self._tree.blockSignals(True)
            item.setText(_COL_TYPE, badge_text)
            item.setBackground(_COL_TYPE, QBrush(QColor(badge_color)))
            item.setToolTip(_COL_TYPE, f"Type: {type_key} — click to cycle")
            self._tree.blockSignals(False)
        if self._color_by_combo.currentData() == "type":
            self._update_swatches()
        self.types_changed.emit()

    def _type_info(self, type_key: str):
        for key, badge, color, *_ in self._SAMPLE_TYPES:
            if key == type_key:
                return badge, color
        return "?", "#7890a0"

    def _show_type_dialog(self, sample_id: str) -> None:
        dlg = _SampleTypePickerDialog(self._get_type(sample_id), self)
        if dlg.exec() == QDialog.Accepted:
            self._set_type(sample_id, dlg.chosen_type())

    def _type_context_menu(self, sample_id: str, global_pos) -> None:
        menu = QMenu(self)
        current = self._get_type(sample_id)
        for key, badge, color, *_ in self._SAMPLE_TYPES:
            act = QAction(f"{badge}  {key.replace('_', ' ')}", self)
            if key == current:
                act.setCheckable(True)
                act.setChecked(True)
            act.triggered.connect(lambda _c, k=key: self._set_type(sample_id, k))
            menu.addAction(act)
        menu.exec(global_pos)

    # ── Sample context menu ───────────────────────────────────────────────────

    def _sample_context_menu(self, sample_id: str, global_pos) -> None:
        menu = QMenu(self)

        act_copy_path = QAction("Copy SQLite path", self)
        act_copy_path.setToolTip("Copy the path to the open SQLite database to clipboard")
        act_copy_path.triggered.connect(lambda: QApplication.clipboard().setText(self._db_path))
        act_copy_path.setEnabled(bool(self._db_path))
        menu.addAction(act_copy_path)

        act_copy_id = QAction(f"Copy sample ID: {sample_id}", self)
        act_copy_id.triggered.connect(lambda: QApplication.clipboard().setText(sample_id))
        menu.addAction(act_copy_id)

        menu.addSeparator()

        act_color = QAction("Set color…", self)
        act_color.triggered.connect(lambda: self._pick_sample_color(sample_id))
        menu.addAction(act_color)

        menu.addSeparator()

        act_type_dlg = QAction("Set type…", self)
        act_type_dlg.triggered.connect(lambda: self._show_type_dialog(sample_id))
        menu.addAction(act_type_dlg)

        menu.addSeparator()

        act_check = QAction("Check only this sample", self)
        act_check.triggered.connect(lambda: self._check_only(sample_id))
        menu.addAction(act_check)

        act_meta = QAction("View / edit metadata…", self)
        act_meta.triggered.connect(lambda: self._open_metadata_dialog(sample_id))
        menu.addAction(act_meta)

        menu.exec(global_pos)

    def _check_only(self, sample_id: str) -> None:
        self._tree.blockSignals(True)
        for sid, item in self._items.items():
            if item.flags() & Qt.ItemIsEnabled:
                item.setCheckState(_COL_SAMPLE,
                                   Qt.Checked if sid == sample_id else Qt.Unchecked)
        self._tree.blockSignals(False)
        self.filter_changed.emit()

    def _pick_sample_color(self, sample_id: str) -> None:
        from qtpy.QtWidgets import QColorDialog
        current = self._colors.get(sample_id, C_BLUE)
        new_color = QColorDialog.getColor(
            current, self, f"Pick color for {sample_id}",
            QColorDialog.ShowAlphaChannel,
        )
        if not new_color.isValid():
            return
        self._colors[sample_id] = new_color
        item = self._items.get(sample_id)
        if item and self._color_by_combo.currentData() == "manual":
            self._tree.blockSignals(True)
            item.setBackground(_COL_COLOR, QBrush(new_color))
            item.setForeground(_COL_SAMPLE, QBrush(new_color))
            self._tree.blockSignals(False)
        self.filter_changed.emit()

    def _open_metadata_dialog(self, sample_id: str) -> None:
        dlg = _SampleMetadataDialog(sample_id, self._db_hash, self._settings, self)
        dlg.exec()

    # ── Group management ──────────────────────────────────────────────────────

    def _new_group_from_selection(self) -> None:
        checked = [
            self._tree.topLevelItem(i).data(_COL_SAMPLE, Qt.UserRole)
            for i in range(self._tree.topLevelItemCount())
            if (self._tree.topLevelItem(i).checkState(_COL_SAMPLE) == Qt.Checked
                and bool(self._tree.topLevelItem(i).flags() & Qt.ItemIsEnabled))
        ]
        if not checked:
            QMessageBox.information(self, "No samples",
                                    "Check samples to include in the group first.")
            return
        name, ok = QInputDialog.getText(self, "New sample group", "Group name:")
        if not ok or not name.strip():
            return
        name = name.strip()
        self._groups[name] = checked
        self._save_groups()
        self._rebuild_group_row()

    def _save_groups(self) -> None:
        if self._db_hash:
            self._settings.setValue(f"sampleMeta/{self._db_hash}/groups",
                                    json.dumps(self._groups))

    # ── Samplesheet import ────────────────────────────────────────────────────

    def _load_samplesheet(self) -> None:
        import csv as _csv
        path, _ = QFileDialog.getOpenFileName(
            self, "Load samplesheet", "",
            "TSV/CSV (*.tsv *.csv *.txt);;All files (*)",
        )
        if not path:
            return
        try:
            delim = "\t" if path.lower().endswith((".tsv", ".txt")) else ","
            _type_aliases = {
                # skeletal
                "bone": "bone", "cortical": "bone", "trabecular": "bone",
                "tooth": "tooth", "teeth": "tooth", "dentine": "tooth",
                "enamel": "tooth", "cementum": "tooth",
                "dental_calculus": "dental_calculus", "calculus": "dental_calculus",
                "cal": "dental_calculus", "tartar": "dental_calculus",
                "eggshell": "eggshell", "egg": "eggshell",
                # soft tissue
                "mummified_tissue": "mummified_tissue", "mummy": "mummified_tissue",
                "mummified": "mummified_tissue", "soft_tissue": "mummified_tissue",
                "hair": "hair", "fur": "hair", "feather": "hair",
                "coprolite": "coprolite", "feces": "coprolite", "faeces": "coprolite",
                "intestinal_content": "intestinal_content", "gut": "intestinal_content",
                # plant
                "seed": "seed", "grain": "seed", "seeds": "seed",
                "leaf": "leaf", "leaves": "leaf",
                "wood": "wood", "charcoal": "wood", "timber": "wood",
                "plant_tissue": "plant_tissue", "plant": "plant_tissue",
                "bark": "bark",
                # environmental
                "sed": "sediment", "sediment": "sediment",
                "soil": "soil",
                "ice": "ice", "permafrost": "ice",
                "water": "water",
                "air_filter": "air_filter", "air": "air_filter", "filter": "air_filter",
                "speleothem": "speleothem", "stalagmite": "speleothem",
                "web": "web", "spider_web": "web",
                # residues
                "ceramic_residue": "ceramic_residue", "ceramic": "ceramic_residue",
                "lithic_residue": "lithic_residue", "lithic": "lithic_residue",
                "stone_tool": "lithic_residue",
                "parchment": "parchment", "vellum": "parchment",
                "adhesive": "adhesive", "tar": "adhesive", "resin": "adhesive",
                # controls
                "pos": "positive_ctrl", "positive": "positive_ctrl",
                "positive_ctrl": "positive_ctrl",
                "neg": "negative_ctrl", "negative": "negative_ctrl",
                "negative_ctrl": "negative_ctrl", "blank": "negative_ctrl",
                "env": "environmental_ctrl", "environmental": "environmental_ctrl",
                "environmental_ctrl": "environmental_ctrl", "field_blank": "environmental_ctrl",
                "enc": "environmental_ctrl",
                "other": "other",
            }
            # Accepted column name variants → internal field name
            _col_map = {
                "site": "site", "location": "site",
                "stratum": "stratum", "unit": "stratum", "stratum_unit": "stratum",
                "depth": "depth", "depth_m": "depth",
                "age": "age", "age_cal_bp": "age", "age_bp": "age",
            }
            with open(path, newline="", encoding="utf-8") as fh:
                reader = _csv.DictReader(fh, delimiter=delim)
                # Build a lowercase → actual header map once
                header_map = {h.lower().strip(): h for h in (reader.fieldnames or [])}
                for row in reader:
                    sid = (row.get("sample_id") or row.get("SampleID") or
                           row.get("sample") or "").strip()
                    if not sid or sid not in self._items:
                        continue
                    type_val = (row.get("type") or "").strip().lower()
                    if type_val:
                        self._set_type(sid, _type_aliases.get(type_val, "other"))
                    for col_lower, field in _col_map.items():
                        actual_col = header_map.get(col_lower)
                        if actual_col:
                            val = (row.get(actual_col) or "").strip()
                            if val:
                                self._set_meta(sid, field, val)
                    grp = (row.get("group") or "").strip()
                    if grp:
                        self._groups.setdefault(grp, [])
                        if sid not in self._groups[grp]:
                            self._groups[grp].append(sid)
            self._save_groups()
            self._rebuild_group_row()
            if self._color_by_combo.currentData() != "manual":
                self._update_swatches()
                self.filter_changed.emit()
        except Exception as exc:
            QMessageBox.critical(self, "Error loading samplesheet", str(exc))

    # ── Select all / none ─────────────────────────────────────────────────────

    def _select_all(self) -> None:
        self._tree.blockSignals(True)
        for item in self._items.values():
            if item.flags() & Qt.ItemIsEnabled:
                item.setCheckState(_COL_SAMPLE, Qt.Checked)
        self._tree.blockSignals(False)
        self.filter_changed.emit()

    def _select_none(self) -> None:
        self._tree.blockSignals(True)
        for item in self._items.values():
            if item.flags() & Qt.ItemIsEnabled:
                item.setCheckState(_COL_SAMPLE, Qt.Unchecked)
        self._tree.blockSignals(False)
        self.filter_changed.emit()


# ─── Organism lookup panel ────────────────────────────────────────────────────

class OrganismLookupPanel(QWidget):
    """Dock panel that fetches taxon summary from NCBI Taxonomy via eutils."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)

        hdr = QHBoxLayout()
        lbl = QLabel("Organism Lookup")
        lbl.setFont(QFont("Segoe UI", 10, QFont.Bold))
        hdr.addWidget(lbl)
        hdr.addStretch()
        self._btn_fetch = QPushButton("Fetch")
        self._btn_fetch.setFixedHeight(22)
        self._btn_fetch.setToolTip("Fetch NCBI summary for the current taxid")
        self._btn_fetch.clicked.connect(self._fetch)
        hdr.addWidget(self._btn_fetch)
        layout.addLayout(hdr)

        self._taxid_lbl = QLabel("No taxon selected")
        self._taxid_lbl.setStyleSheet("color: #7890a0; font-size: 8pt;")
        layout.addWidget(self._taxid_lbl)

        self._text = QTextEdit()
        self._text.setReadOnly(True)
        layout.addWidget(self._text)

        self._current_taxid: Optional[str] = None
        self._current_name: str = ""

    def set_taxon(self, taxid: str, name: str) -> None:
        self._current_taxid = taxid
        self._current_name = name
        self._taxid_lbl.setText(f"taxid {taxid}  ·  {name}")
        self._text.setPlainText("")

    def _fetch(self) -> None:
        if not self._current_taxid:
            return
        self._text.setPlainText("Fetching…")
        try:
            import urllib.request
            url = (
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                f"?db=taxonomy&id={self._current_taxid}&retmode=json"
            )
            with urllib.request.urlopen(url, timeout=8) as resp:  # noqa: S310
                data = json.loads(resp.read().decode())
            doc = data.get("result", {}).get(self._current_taxid, {})
            if not doc:
                self._text.setPlainText("No results from NCBI.")
                return
            lines = []
            for key in ("scientificname", "commonname", "rank", "division",
                        "lineage", "gencode", "mitogencode"):
                val = doc.get(key, "")
                if val:
                    lines.append(f"{key}: {val}")
            self._text.setPlainText("\n".join(lines) if lines else str(doc))
        except Exception as exc:
            self._text.setPlainText(f"Error: {exc}")


# ─── Bookmark panel ───────────────────────────────────────────────────────────

class BookmarkPanel(QWidget):
    """Dock panel for bookmarking taxa of interest for quick navigation."""

    navigate_requested = Signal(str)  # taxid

    def __init__(self, parent=None):
        super().__init__(parent)
        self._settings = QSettings("TackleBox", "Fillet")
        self._db_hash: str = ""
        self._bookmarks: List[dict] = []   # [{taxid, name}]

        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)

        hdr = QHBoxLayout()
        lbl = QLabel("Bookmarks")
        lbl.setFont(QFont("Segoe UI", 10, QFont.Bold))
        hdr.addWidget(lbl)
        hdr.addStretch()
        btn_clear = QPushButton("Clear all")
        btn_clear.setFixedHeight(20)
        btn_clear.clicked.connect(self._clear_all)
        hdr.addWidget(btn_clear)
        layout.addLayout(hdr)

        self._list = QListWidget()
        self._list.setFrameShape(QFrame.NoFrame)
        self._list.itemDoubleClicked.connect(self._on_double_click)
        self._list.setContextMenuPolicy(Qt.CustomContextMenu)
        self._list.customContextMenuRequested.connect(self._show_context_menu)
        self._list.setToolTip("Double-click to navigate to taxon in tree")
        layout.addWidget(self._list)

    def set_db_hash(self, db_hash: str) -> None:
        self._db_hash = db_hash
        self._load()

    def add_bookmark(self, taxid: str, name: str) -> None:
        if any(b["taxid"] == taxid for b in self._bookmarks):
            return
        self._bookmarks.append({"taxid": taxid, "name": name})
        _gui_log.info("Bookmark added: %s (taxid=%s)", name, taxid)
        self._save()
        self._rebuild()

    def _clear_all(self) -> None:
        _gui_log.info("Bookmarks cleared: %d removed", len(self._bookmarks))
        self._bookmarks.clear()
        self._save()
        self._rebuild()

    def _on_double_click(self, item: QListWidgetItem) -> None:
        taxid = item.data(Qt.UserRole)
        if taxid:
            _gui_log.info("Bookmark navigate: taxid=%s", taxid)
            self.navigate_requested.emit(taxid)

    def _show_context_menu(self, pos) -> None:
        item = self._list.itemAt(pos)
        if item is None:
            return
        taxid = item.data(Qt.UserRole)
        menu = QMenu(self)
        act_nav = QAction("Navigate to taxon in tree", self)
        act_nav.triggered.connect(lambda: self.navigate_requested.emit(taxid))
        menu.addAction(act_nav)
        act_del = QAction("Remove bookmark", self)
        act_del.triggered.connect(lambda: self._remove(taxid))
        menu.addAction(act_del)
        menu.exec(self._list.viewport().mapToGlobal(pos))

    def _remove(self, taxid: str) -> None:
        _gui_log.info("Bookmark removed: taxid=%s", taxid)
        self._bookmarks = [b for b in self._bookmarks if b["taxid"] != taxid]
        self._save()
        self._rebuild()

    def _rebuild(self) -> None:
        self._list.clear()
        for b in self._bookmarks:
            item = QListWidgetItem(b["name"])
            item.setData(Qt.UserRole, b["taxid"])
            item.setToolTip(f"taxid: {b['taxid']}")
            self._list.addItem(item)

    def _save(self) -> None:
        if self._db_hash:
            self._settings.setValue(
                f"bookmarks/{self._db_hash}",
                json.dumps(self._bookmarks)
            )

    def _load(self) -> None:
        if not self._db_hash:
            self._bookmarks = []
        else:
            raw = self._settings.value(f"bookmarks/{self._db_hash}", "[]")
            try:
                self._bookmarks = json.loads(raw)
            except Exception:
                self._bookmarks = []
        self._rebuild()


# ─── Dark Taxid panel ────────────────────────────────────────────────────────

class _DarkTaxaLoadWorker(QThread):
    """Loads the dark_taxon table off the UI thread. Opens its OWN sqlite
    connection from *db_path* rather than sharing the main thread's
    ViewerDB.con -- sqlite3 connections are not safe to use from a thread
    other than the one that created them."""
    finished = Signal(list, str)  # rows, error message

    def __init__(self, db_path: str):
        super().__init__()
        self._db_path = db_path

    def run(self) -> None:
        try:
            import sqlite3
            con = sqlite3.connect(self._db_path)
            try:
                rows = list(con.execute(
                    "SELECT taxid, reason, chunk_id FROM dark_taxon ORDER BY taxid"
                ))
            finally:
                con.close()
            self.finished.emit(rows, "")
        except Exception as exc:
            self.finished.emit([], str(exc))


class DarkTaxidPanel(QWidget):
    """Shows taxids that had no reference sequences in the DB during this run.

    Dark taxa have reads, but all reads were LCA-assigned to the nearest
    represented ancestor — no direct assignment is possible until a reference
    sequence is added for these organisms.
    """

    # Emitted right before/after the background load so MainWindow can drive
    # the shared status-bar loading indicator (2026-07-23: this table could
    # take minutes to populate with 100K+ rows and gave no indication a load
    # was even happening -- previously ALSO ran synchronously on the GUI
    # thread, freezing the whole app for that whole time).
    load_started = Signal()
    load_finished = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._rows: List[dict] = []
        self._worker: Optional[_DarkTaxaLoadWorker] = None

        lbl = QLabel("Dark Taxa — no reference sequences in DB")
        lbl.setStyleSheet("font-weight: bold; color: #7d8590;")

        self._table = QTableWidget(0, 3)
        self._table.setHorizontalHeaderLabels(["Taxid", "Reason", "Chunk"])
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setAlternatingRowColors(True)

        hint = QLabel(
            "These organisms have reads in this sample but no reference sequences\n"
            "were available in the DB. Re-run with an updated NT database or add\n"
            "custom reference sequences to get species-level resolution."
        )
        hint.setWordWrap(True)
        hint.setStyleSheet("color: #888888; font-size: 11px;")

        self._count_lbl = QLabel("0 dark taxa")
        self._count_lbl.setStyleSheet("color: #666666;")

        lay = QVBoxLayout(self)
        lay.addWidget(lbl)
        lay.addWidget(self._table)
        lay.addWidget(hint)
        lay.addWidget(self._count_lbl)

    def load_from_db_path(self, db_path: str) -> None:
        """Load dark taxa asynchronously from *db_path* (a .fillet SQLite file)."""
        if self._worker is not None and self._worker.isRunning():
            return
        self._count_lbl.setText("Loading…")
        self.load_started.emit()
        self._worker = _DarkTaxaLoadWorker(db_path)
        self._worker.finished.connect(self._on_loaded)
        self._worker.start()

    def _on_loaded(self, rows: list, error: str) -> None:
        self.load_finished.emit()
        if error:
            self._count_lbl.setText(f"Error loading dark taxa: {error}")
            return
        self._table.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, val in enumerate(row):
                self._table.setItem(i, j, QTableWidgetItem(str(val or "")))
        self._count_lbl.setText(f"{len(rows)} dark taxa")
        self._rows = [dict(zip(("taxid", "reason", "chunk_id"), r)) for r in rows]

    def clear(self) -> None:
        self._table.setRowCount(0)
        self._count_lbl.setText("0 dark taxa")
        self._rows = []


# ─── Sample metadata panel ────────────────────────────────────────────────────

class MetadataPanel(QWidget):
    """Scrollable, editable sample metadata table shown in the Metadata dock.

    Columns: Sample | Depth | Age | Site | Type | Notes (all editable inline).
    Data persists to QSettings keyed by db_hash.  An "Expand / Collapse" toggle
    doubles the dock width for easier editing.  Ctrl+C on a cell copies its value.
    """

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._settings = QSettings("TackleBox", "Fillet")
        self._db_hash: str = ""
        self._samples: List[str] = []

        from qtpy.QtWidgets import QTableWidget, QTableWidgetItem, QHeaderView
        self._QTableWidget = QTableWidget
        self._QTableWidgetItem = QTableWidgetItem
        self._QHeaderView = QHeaderView

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(3)

        # Header bar
        hdr = QHBoxLayout()
        lbl = QLabel("Sample Metadata")
        lbl.setStyleSheet("font-weight: bold; font-size: 9pt;")
        hdr.addWidget(lbl)
        hdr.addWidget(ExplainerButton("samples.sheet_metadata"))
        hdr.addStretch()
        btn_save = QPushButton("Save all")
        btn_save.setFixedHeight(22)
        btn_save.setMinimumWidth(max(60, btn_save.fontMetrics().horizontalAdvance("Save all") + 24))   # W57: was fixed 60 px ("Save al")
        btn_save.setToolTip("Save all metadata edits to persistent settings")
        btn_save.clicked.connect(self._save_all)
        hdr.addWidget(btn_save)
        layout.addLayout(hdr)

        # Wizard sample sheet (read-only): what was entered in the launch wizard for the samples of this file.
        self._sheet_label = QLabel("")
        self._sheet_label.setWordWrap(True)
        self._sheet_label.setStyleSheet("color: #7890a0; font-size: 7pt;")
        layout.addWidget(self._sheet_label)
        self._sheet_table = QTableWidget(0, 0)
        self._sheet_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._sheet_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self._sheet_table.setAlternatingRowColors(True)
        self._sheet_table.verticalHeader().setVisible(False)
        self._sheet_table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self._sheet_table.horizontalHeader().setStretchLastSection(True)
        self._sheet_table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._sheet_table.setStyleSheet(
            "QTableWidget { border: 1px solid #2c3a4a; gridline-color: #2c3a4a; "
            "alternate-background-color: #182030; font-size: 8pt; }"
            "QTableWidget::item { padding: 2px 4px; }"
            "QHeaderView::section { background: #1a2535; color: #90caf9; "
            "font-size: 8pt; border: 1px solid #2c3a4a; padding: 2px; }"
        )
        self._sheet_table.setToolTip("Read-only: the values entered for these samples in the launch wizard's sample sheet.")
        layout.addWidget(self._sheet_table, 2)
        self._sheet_info = None

        _mine = QLabel("Your own notes (editable, saved on this computer)")
        _mine.setStyleSheet("font-weight: bold; font-size: 8pt;")
        layout.addWidget(_mine)

        # Table
        self._table = QTableWidget(0, len(_META_FIELDS) + 1)
        self._table.setHorizontalHeaderLabels(["Sample"] + [f for _, f, _ in _META_FIELDS])
        # W57: user-resizable columns with defaults that fit their header text (Stretch columns were squeezed to
        # ":pth (" / "ge (Bl" in a narrow dock); the table scrolls horizontally instead.
        _mh = self._table.horizontalHeader()
        _mh.setSectionResizeMode(QHeaderView.Interactive)
        _mh.setMinimumSectionSize(48)
        _mh.setStretchLastSection(True)
        self._table.setColumnWidth(0, 120)
        _fm = _mh.fontMetrics()
        for i, (_k, _f, _tip) in enumerate(_META_FIELDS, start=1):
            self._table.setColumnWidth(i, max(80, _fm.horizontalAdvance(_f) + 28))
            self._table.horizontalHeaderItem(i).setToolTip(_tip)
        self._table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._table.verticalHeader().setVisible(False)
        self._table.setAlternatingRowColors(True)
        self._table.setSelectionMode(QAbstractItemView.SingleSelection)
        self._table.setEditTriggers(QAbstractItemView.AllEditTriggers)
        self._table.setStyleSheet(
            "QTableWidget { border: 1px solid #2c3a4a; gridline-color: #2c3a4a; "
            "alternate-background-color: #182030; font-size: 8pt; }"
            "QTableWidget::item { padding: 2px 4px; }"
            "QHeaderView::section { background: #1a2535; color: #90caf9; "
            "font-size: 8pt; border: 1px solid #2c3a4a; padding: 2px; }"
        )
        self._table.itemChanged.connect(self._on_item_changed)
        layout.addWidget(self._table, 1)

        # Hint
        hint = QLabel("Click a cell to edit. Changes auto-save when you press Enter or click away.")
        hint.setStyleSheet("color: #7890a0; font-size: 7pt;")
        hint.setWordWrap(True)
        layout.addWidget(hint)

    def set_sheet(self, info) -> None:
        """Show the wizard sample-sheet values (a ``fillet.sample_sheet.SheetInfo``) in the read-only table above the
        user's own notes; ``None`` or an info without data hides the table and says why."""
        self._sheet_info = info
        t = self._sheet_table
        t.clear()
        if info is None or not info.has_data():
            t.setRowCount(0)
            t.setColumnCount(0)
            t.hide()
            why = (getattr(info, "problem", "") or "No sample sheet was found for this file.") if info is not None else ""
            self._sheet_label.setText(why + " Your own notes are below." if why else "")
            return
        t.show()
        # Transposed (one row per field, one column per sample): the dock is narrow and a sheet has ~20 fields.
        samples = [s for s in self._samples if s in info.rows] or list(info.rows)
        t.setColumnCount(1 + len(samples))
        t.setHorizontalHeaderLabels(["Field"] + samples)
        t.setRowCount(len(info.columns))
        fm = t.horizontalHeader().fontMetrics()
        for r, (key, heading, tip) in enumerate(info.columns):
            it0 = self._QTableWidgetItem(heading)
            it0.setForeground(QColor("#90caf9"))
            it0.setToolTip(tip)
            it0.setFlags(it0.flags() & ~Qt.ItemIsEditable)
            t.setItem(r, 0, it0)
            for c, sid in enumerate(samples, start=1):
                val = info.rows.get(sid, {}).get(key, "")
                it = self._QTableWidgetItem(val)
                it.setToolTip(f"{heading}: {val}" if val else tip)
                it.setFlags(it.flags() & ~Qt.ItemIsEditable)
                t.setItem(r, c, it)
        t.setColumnWidth(0, 110)
        for c, sid in enumerate(samples, start=1):
            widest = max([fm.horizontalAdvance(sid)] + [fm.horizontalAdvance(info.rows.get(sid, {}).get(k, ""))
                                                       for k, _h, _t in info.columns])
            t.setColumnWidth(c, min(260, max(90, widest + 24)))
        t.verticalHeader().setVisible(False)
        n_missing = len([s for s in self._samples if s not in info.rows])
        src = "this file's sample table" if info.kind == "table" else f"the launch-wizard sample sheet ({info.source})"
        self._sheet_label.setText(f"From {src}. Read-only."
                                  + (f" {n_missing} sample(s) in this file have no row in it." if n_missing else ""))

    def populate(self, samples: List[str], db_hash: str) -> None:
        """Repopulate table from sample list and QSettings."""
        self._db_hash = db_hash
        self._samples = list(samples)
        self._table.blockSignals(True)
        self._table.setRowCount(len(samples))
        for row, sid in enumerate(samples):
            # Sample name (read-only)
            item0 = self._QTableWidgetItem(sid)
            item0.setFlags(item0.flags() & ~Qt.ItemIsEditable)
            item0.setForeground(QColor("#90caf9"))
            self._table.setItem(row, 0, item0)
            # Editable fields
            for col, (key, _label, tip) in enumerate(_META_FIELDS, start=1):
                val = self._settings.value(
                    f"sampleMeta/{db_hash}/{sid}/{key}", ""
                ) if db_hash else ""
                cell = self._QTableWidgetItem(str(val or ""))
                cell.setData(Qt.UserRole, (sid, key))
                cell.setToolTip(tip)
                self._table.setItem(row, col, cell)
        self._table.blockSignals(False)

    def _on_item_changed(self, item) -> None:
        info = item.data(Qt.UserRole)
        if not info or not self._db_hash:
            return
        sid, key = info
        val = item.text().strip()
        settings_key = f"sampleMeta/{self._db_hash}/{sid}/{key}"
        if val:
            self._settings.setValue(settings_key, val)
        else:
            self._settings.remove(settings_key)

    def _save_all(self) -> None:
        """Trigger a re-read and save of all visible cells."""
        for row in range(self._table.rowCount()):
            for col in range(1, self._table.columnCount()):
                item = self._table.item(row, col)
                if item:
                    self._on_item_changed(item)

    def clear(self) -> None:
        self._db_hash = ""
        self._samples = []
        self._table.setRowCount(0)
        self.set_sheet(None)


# ─── Color legend panel ───────────────────────────────────────────────────────

class ColorLegendPanel(QWidget):
    """Read-only dock showing sample→color mapping, the node-badge / tier / colour-mode key (every entry has a
    tool-tip; each section heading has its own '?' help button) and the node-size key with its scaling controls."""

    size_scale_changed = Signal(float)      # node-size slider (factor, 1.0 = standard)
    size_mode_changed = Signal(str)         # node-size scaling mode: linear | sqrt | log

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)
        lbl = QLabel("Legend")
        lbl.setFont(QFont("Segoe UI", 10, QFont.Bold))
        layout.addWidget(lbl)
        self._show_all_cb = QCheckBox("Show all entries")
        self._show_all_cb.setFont(QFont("Segoe UI", 8))
        self._show_all_cb.setToolTip(
            "Off (default): the badge and tier key lists only what occurs in the loaded file, with node counts.\n"
            "On: every badge and tier the viewer can draw, the ones not in this file dimmed."
        )
        layout.addWidget(self._show_all_cb)
        # "Colour tree by": a quick switch for the tree colour mode, kept in sync with the Display dialog's Color by.
        _cb_row = QHBoxLayout()
        _cb_row.setSpacing(4)
        _cb_lbl = QLabel("Colour tree by:")
        _cb_lbl.setFont(QFont("Segoe UI", 8))
        _cb_row.addWidget(_cb_lbl)
        self._colour_by_combo = QComboBox()
        self._colour_by_combo.setFont(QFont("Segoe UI", 8))
        self._colour_by_combo.setToolTip(
            "How the tree nodes are coloured. Same setting as Display, Color by; the key below follows it."
        )
        self._colour_by_combo.currentIndexChanged.connect(self._on_colour_combo)
        _cb_row.addWidget(self._colour_by_combo, 1)
        _cb_row.addWidget(ExplainerButton("tree.color_by"))
        layout.addLayout(_cb_row)
        from .legend_widgets import LegendText, NodeSizeLegend
        self._text = LegendText()
        self._text.setMinimumWidth(160)
        self._size_key = NodeSizeLegend()           # node-size key + scale slider + linear/sqrt/log selector
        self._size_key.scale_changed.connect(self.size_scale_changed)
        self._size_key.mode_changed.connect(self.size_mode_changed)
        # Legend entries above, Node size below, with a draggable splitter between them; the Node size block sits in
        # its own scroll area so it can be shrunk (it used to hold a fixed minimum height and steal room from the
        # Legend entries).  The splitter position is remembered (QSettings key legend/sizeSplitter).
        from .legend_widgets import FitScrollArea
        self._size_scroll = FitScrollArea(self._size_key)
        self._legend_split = QSplitter(Qt.Vertical)
        self._legend_split.setObjectName("LegendSizeSplitter")
        self._legend_split.setChildrenCollapsible(False)
        self._legend_split.setHandleWidth(6)
        self._legend_split.setStyleSheet("QSplitter::handle { background:#2c3a4a; margin:1px 30px; border-radius:2px; }"
                                         "QSplitter::handle:hover { background:#5588aa; }")
        self._legend_split.addWidget(self._text)
        self._legend_split.addWidget(self._size_scroll)
        self._legend_split.setStretchFactor(0, 1)
        self._legend_split.setStretchFactor(1, 0)
        self._legend_split.splitterMoved.connect(self._save_size_splitter)
        layout.addWidget(self._legend_split, 1)
        self._settings = None                       # QSettings (set_settings); persists legend/showAllEntries
        self._badge_counts: Optional[Dict[tuple, int]] = None   # {(family, state): nodes}; None = no file loaded
        self._show_all_cb.toggled.connect(self._on_show_all_toggled)
        self._sample_colors: Dict[str, QColor] = {}
        self._sample_types: Dict[str, str] = {}
        self._color_mode: str = "tier"
        # True when the loaded file lacks called-here simulation tallies, so
        # "Simulation truth" falls back to the legacy truth-based colouring.
        self._sim_legacy_basis: bool = False
        self._render({}, {})

    def set_settings(self, settings) -> None:
        """Attach the QSettings that persists the 'Show all entries' choice (key legend/showAllEntries, default off)."""
        self._settings = settings
        try:
            on = bool(settings.value("legend/showAllEntries", False, type=bool))
        except Exception:
            on = False
        self._show_all_cb.blockSignals(True)
        self._show_all_cb.setChecked(on)
        self._show_all_cb.blockSignals(False)
        try:
            st = settings.value("legend/sizeSplitter", None)
            if st:
                self._legend_split.restoreState(st)
        except Exception:
            pass
        self._render(self._sample_colors, self._sample_types)

    def _save_size_splitter(self, *_a) -> None:
        if self._settings is None:
            return
        try:
            self._settings.setValue("legend/sizeSplitter", self._legend_split.saveState())
        except Exception:
            pass

    def show_all_entries(self) -> bool:
        return self._show_all_cb.isChecked()

    def set_show_all_entries(self, on: bool) -> None:
        self._show_all_cb.setChecked(bool(on))

    def _on_show_all_toggled(self, checked: bool) -> None:
        if self._settings is not None:
            self._settings.setValue("legend/showAllEntries", bool(checked))
        self._render(self._sample_colors, self._sample_types)

    def set_badge_counts(self, counts: Optional[Dict[tuple, int]]) -> None:
        """Per-file badge/tier counts {(family, state): n nodes} from the tree (None = no file: list everything)."""
        counts = dict(counts) if counts is not None else None
        if counts != self._badge_counts:
            self._badge_counts = counts
            self._render(self._sample_colors, self._sample_types)

    def set_simulation_legacy_basis(self, legacy: bool) -> None:
        """Tell the legend whether simulation colouring is the legacy
        truth-based one (file predates called-here tallies and has no
        per-read grading to derive them from)."""
        legacy = bool(legacy)
        if legacy != self._sim_legacy_basis:
            self._sim_legacy_basis = legacy
            self._render(self._sample_colors, self._sample_types)

    def update_legend(self, sample_colors: Dict[str, QColor],
                      sample_types: Dict[str, str] = None) -> None:
        self._sample_colors = sample_colors
        self._sample_types = sample_types or {}
        self._render(self._sample_colors, self._sample_types)

    colour_mode_requested = Signal(str)     # the user picked a mode in the Legend's "Colour tree by" selector

    def set_colour_modes(self, items) -> None:
        """Fill the "Colour tree by" selector from [(label, key, enabled, tooltip)] (the Display dialog's options)."""
        cb = self._colour_by_combo
        cb.blockSignals(True)
        cb.clear()
        for label, key, enabled, tip in items:
            cb.addItem(label, key)
            idx = cb.count() - 1
            model = cb.model()
            it = model.item(idx) if hasattr(model, "item") else None
            if it is not None:
                it.setEnabled(bool(enabled))
            if tip:
                cb.setItemData(idx, tip, Qt.ToolTipRole)
        cb.blockSignals(False)
        self._select_colour_combo(self._color_mode)

    def _select_colour_combo(self, mode: str) -> None:
        cb = self._colour_by_combo
        idx = cb.findData(mode)
        if idx >= 0 and idx != cb.currentIndex():
            cb.blockSignals(True)
            cb.setCurrentIndex(idx)
            cb.blockSignals(False)

    def _on_colour_combo(self, _index: int = 0) -> None:
        key = self._colour_by_combo.currentData()
        if key:
            self.colour_mode_requested.emit(str(key))

    def set_color_mode(self, mode: str) -> None:
        """Called whenever the tree's "Color:" combo changes so the legend
        always shows what the CURRENT colouring means, instead of always
        showing the authenticity-tier key regardless of the active mode."""
        self._select_colour_combo(mode)
        if mode == self._color_mode:
            return
        self._color_mode = mode
        self._render(self._sample_colors, self._sample_types)

    # Evidence tier glyphs and colours (unified with relic_lca.py badges and the hover tooltip). The tier is a
    # yes/no tally of evidence lines (scheme c5: the lines assessable for the taxon), NOT an authenticity
    # verdict (that is the spider chart's A score). Glyphs come from authenticity_spokes.TIER_GLYPHS.
    _AUTH_TIERS = [
        (t, _TIER_GLYPHS[t], col, f"Evidence tier {t} — {_TIER_SHORT[t]}")
        for t, col in ((1, _tier_symbols_mod.fill_colour(1)), (2, _tier_symbols_mod.fill_colour(2)),
                       (3, _tier_symbols_mod.fill_colour(3)), (4, _tier_symbols_mod.fill_colour(4)),
                       (5, _tier_symbols_mod.fill_colour(5)), (6, _tier_symbols_mod.FLAG_RED))
    ]   # colours = the tier symbol palette: tier-mode node fill == symbol colour   # W24: scheme c6 numbers flagged as tier 6 (files made with c5/legacy use 0 for it; see _TIER_LEGACY_NOTE)

    # Simulation-truth categories (colours from _SIM_CATEGORY_COLORS, best-to-worst)
    _SIM_LEGEND = [
        ("TP_exact", "Exact species match"),
        ("TP_conservative", "Correct, stopped at parent species"),
        ("pTP", "Correct ancestor call (coarser than species)"),
        ("near_TP", "Right genus, wrong species"),
        ("FP_moderate", "Off-lineage, same order/class"),
        ("FP_severe", "Wrong — different phylum/kingdom"),
        ("TN", "Correctly-recognized PCR duplicate"),
        ("unclassified", "No call reached this read"),
    ]
    # TN/unclassified reads have no called node, so they never colour a node
    # (Details panel / simulation summary only).
    _SIM_LEGEND_NODE_CATS = frozenset({
        "TP_exact", "TP_conservative", "pTP", "near_TP", "FP_moderate", "FP_severe",
    })

    # Threshold-based legends for the remaining "Color:" combo modes -- kept in
    # sync with tree_graphics.py's _metric_color() branch for each mode.
    @staticmethod
    def _damage_legend_rows():
        """[(hex, label)] for the Damage colour mode: built from the Damage spoke's own scale
        (authenticity_spokes.damage_legend_rows) and the spider's zone colours, for this run's alignment mode."""
        from ..authenticity_spokes import damage_legend_rows
        from . import tree_graphics as _tg
        from .spider_widget import _ZONE_SOLID, _C_NA
        ctx = _tg._SPOKE_CTX[0]
        mode_key = getattr(ctx, "mode", None) or "whole_read"
        rows = []
        for key, label in damage_legend_rows(mode_key):
            if key == "basis":
                continue
            col = _C_NA if key == "na" else _ZONE_SOLID[key]
            rows.append((col.name(), label))
        return rows

    @staticmethod
    def _posterior_legend_rows():
        """Posterior colour mode: the RELIC Posterior spoke's zones, written as raw mean posteriors."""
        from ..posterior_zones import POSTERIOR_BANDS, band_label
        return [(col, "Mean posterior " + band_label(i).split(" ", 1)[1] + f" ({w.lower()})") for i, (_lo, w, col) in enumerate(POSTERIOR_BANDS)]

    _THRESHOLD_LEGENDS = {
        "damage": [],     # built live from the Damage spoke scale (_damage_legend_rows)
        "posterior": [],  # built live from the Posterior spoke's zones (_posterior_legend_rows)
        "blank": [
            ("#50b840", "0% blank/negative-control fraction"),
            ("#c8a010", "Blank fraction > 0%"),
            ("#e08028", "Blank fraction ≥ 10%"),
            ("#e03838", "Blank fraction ≥ 30%"),
        ],
        "support": [
            ("#50b840", "≥ 100 reads, no conflict flags"),
            ("#c8a010", "10–99 reads"),
            ("#e08028", "< 10 reads, or conflicted/incongruent reads present"),
            ("#e03838", "Low-read-support flag present"),
        ],
    }

    def _render(self, sample_colors: Dict[str, QColor],
                sample_types: Dict[str, str]) -> None:
        from .theme_sync import map_colour   # W33: legend follows the active theme (identity under Dark Navy)
        from .legend_widgets import with_tip
        from html import escape as _esc      # threshold labels contain '<' ("Mean posterior < 0.50")
        from ..badges import tier_tip as _bd_tier_tip
        BG  = map_colour("#131a28")
        DIM = map_colour("#7890a0")
        FG  = map_colour("#e6edf3")
        sections: List[tuple] = []        # (heading text, explainer id): one '?' help button per section heading

        imgs: Dict[str, object] = {}      # image resources used by this render (name -> QImage)
        sample_rows = []
        for sid, color in sample_colors.items():
            type_key = sample_types.get(sid, "unset")
            badge_html = ""
            type_note = ""
            if type_key != "unset":
                for k, badge, bc, desc_ in SampleFilterPanel._SAMPLE_TYPES:
                    if k == type_key:
                        badge_html = (
                            f' <span style="background:{bc}; color:#000; '
                            f'border-radius:2px; padding:0 3px; font-size:7pt;">{badge}</span>'
                        )
                        type_note = f" Sample type: {k.replace('_', ' ')} ({desc_})."
                        break
            sq = color.name()
            sample_rows.append(with_tip(
                f'<tr>'
                f'{self._circle_td(sq, imgs)}'
                f'<td style="color:{FG}; white-space:nowrap;">{sid}{badge_html}</td>'
                f'</tr>',
                f"Sample {sid}. This colour marks it on the tree when Colour by is Sample "
                f"(each sample is a sector of the node pie, and the dominant sample sets a flat node colour).{type_note}"
            ))

        # Only show the types that are actually in use for this dataset
        active_types = set((sample_types or {}).values()) - {"unset"}
        type_rows = []
        for key, badge, bc, desc in SampleFilterPanel._SAMPLE_TYPES:
            if key == "unset" or key not in active_types:
                continue
            type_rows.append(with_tip(
                f'<tr>'
                f'<td style="padding-right:6px; vertical-align:top;">'
                f'<span style="background:{bc}; color:#000; border-radius:2px; '
                f'padding:0 4px; font-size:7pt; font-weight:bold;">{badge}</span>'
                f'</td>'
                f'<td style="color:{FG}; font-size:8pt; font-weight:bold;">'
                f'{key.replace("_", " ").title()}</td>'
                f'<td style="color:{DIM}; font-size:7pt; padding-left:6px;">{desc}</td>'
                f'</tr>',
                f"Sample type: {key.replace('_', ' ')}. {desc} You set it in the Samples tab; it only labels "
                f"the sample and never changes a classification."
            ))

        # Second section reflects whichever "Color:" mode is currently active,
        # instead of always showing the authenticity-tier key regardless of
        # mode (2026-07-23 bug: selecting "Simulation truth" left the legend
        # showing the unrelated Tier 1-5 key with no indication of what the
        # tree's TP/FP/FN colours meant).
        mode = self._color_mode
        show_all = self._show_all_cb.isChecked()
        if mode in ("simulation", "simulation_flat"):
            mode_title = SIM_LABEL_PIE if mode == "simulation" else SIM_LABEL_FLAT
            if self._sim_legacy_basis:
                mode_note = (
                    "(legacy truth-based colouring: category of the reads truly from "
                    "this taxon, rolled up its lineage; re-score to enable called-here colouring)"
                )
            elif mode == "simulation":
                mode_note = (
                    "(outcome of the simulated reads CALLED AT this node, graded against "
                    "ground truth; a node with mixed outcomes is drawn as a pie of the "
                    "proportions)"
                )
            else:
                mode_note = (
                    "(outcome of the simulated reads CALLED AT this node, graded against "
                    "ground truth; flat colour = the dominant outcome)"
                )
            mode_rows = []
            for cat, label in self._SIM_LEGEND:
                if not self._sim_legacy_basis and cat not in self._SIM_LEGEND_NODE_CATS:
                    continue  # TN/unclassified reads have no called node
                color = _SIM_CATEGORY_COLORS.get(cat, "#7890a0")
                color = color.name() if hasattr(color, "name") else color
                mode_rows.append(with_tip(
                    f'<tr>{self._circle_td(color, imgs)}'
                    f'<td style="color:{FG}; font-size:8pt; white-space:nowrap;">{label}</td>'
                    f'</tr>',
                    self._SIM_TIPS.get(cat, "")
                ))
            # C_BORDER.name(), not a hardcoded hex literal -- _metric_color()'s
            # "simulation" branch paints an un-simulated node with the live
            # C_BORDER singleton, which apply_theme()/the Colours dialog mutate
            # in place for non-default themes/custom borders. A literal here
            # would silently stop matching the tree the moment either changes.
            mode_rows.append(with_tip(
                f'<tr>{self._circle_td(C_BORDER.name(), imgs)}'
                f'<td style="color:{DIM}; font-size:8pt; white-space:nowrap;">'
                f'No simulated read called here</td></tr>',
                self._SIM_TIPS["none"]
            ))
        elif mode == "sample":
            mode_title = None  # the "Samples" section above already covers this mode fully
            mode_note = ""
            mode_rows = []
        elif mode in self._THRESHOLD_LEGENDS:
            mode_title = {
                "damage": "Damage", "posterior": "Posterior", "blank": "Blank control",
                "support": "Support",
            }.get(mode, mode.title())
            mode_note = ""
            mode_rows = []
            _mode_tip = (f"Node colour when Colour by is {mode_title}. The cut-offs are display choices for quick "
                         f"scanning, not statistical tests.")
            _rows = (self._damage_legend_rows() if mode == "damage" else self._posterior_legend_rows() if mode == "posterior" else self._THRESHOLD_LEGENDS[mode])
            if mode == "posterior":
                mode_note = ("(the node's Posterior SPOKE zones, shown as raw mean posterior: RELIC scale, 0.80 = 0, 1.00 = 1; "
                             "same colours as the spider chart)")
            if mode == "damage":
                mode_note = ("(the node's Damage SPOKE value: the same quantity, thresholds and colours as the spider chart's "
                             "Damage spoke; grey = not assessable)")
                _mode_tip = ("Node colour when Colour by is Damage: the Damage spoke itself (lower 95% bound of the terminal "
                             "C->T / G->A excess over the interior background), coloured with the spoke's five zones. "
                             "The cut-offs are display choices, not statistical tests.")
            for color, label in _rows:
                mode_rows.append(with_tip(
                    f'<tr>{self._circle_td(color, imgs)}'
                    f'<td style="color:{FG}; font-size:8pt; white-space:nowrap;">{_esc(label, quote=False)}</td>'
                    f'</tr>',
                    f"{label}. {_mode_tip}"
                ))
            # Same live-singleton reasoning as the "simulation" branch above --
            # _metric_color() paints a zero-read node with C_BORDER itself.
            mode_rows.append(with_tip(
                f'<tr>{self._circle_td(C_BORDER.name(), imgs)}'
                f'<td style="color:{DIM}; font-size:8pt; white-space:nowrap;">No reads</td></tr>',
                "A node with no reads at all (a pass-through taxon in the lineage): drawn in the neutral border colour."
            ))
        else:  # "tier" (default) and any unrecognised mode fall back to the tier key
            mode_title = "Evidence-tier badges"
            mode_note = ("(node colour = the tier symbol's colour; shown on tree nodes; a yes/no tally of the evidence lines assessable for the taxon, one per spoke "
                         "(damage, Coverage, posterior, reads, blank control, Robustness, Identity) plus ecological plausibility. "
                         "Tier 1 is strongest; tier 6 is flagged. Provisional scheme; not the A score. " + _TIER_LEGACY_NOTE + ")")
            mode_rows = []
            n_hidden_tiers = 0
            for _tier, shape, color, label in self._AUTH_TIERS:
                n = self._count_of("tier", _tier)
                if not show_all and n == 0:
                    n_hidden_tiers += 1
                    continue
                dim = (n == 0)     # only reached in show-all mode
                mode_rows.append(with_tip(
                    f'<tr>'
                    f'{self._circle_td(color, imgs)}'
                    f'<td style="padding-right:6px;">{self._badge_img_tag("tier", _tier, imgs)}</td>'
                    f'<td style="color:{DIM if dim else FG}; font-size:8pt;">{label}</td>'
                    f'{self._count_td(n, DIM)}'
                    f'</tr>',
                    _bd_tier_tip(_tier)
                ))
            if n_hidden_tiers:
                mode_rows.append(self._hidden_note(n_hidden_tiers, DIM))

        html = (
            f'<html><body style="background:{BG}; color:{FG}; '
            f'font-family:Segoe UI,sans-serif; font-size:9pt; margin:0;">'
        )
        if sample_rows:
            sections.append(("Samples", "tree.color_by"))
            html += (
                f'<p style="color:{DIM}; margin:2px 0 4px 0; font-weight:bold;">Samples</p>'
                f'<table cellpadding="2" cellspacing="0">{"".join(sample_rows)}</table>'
            )
            if type_rows:
                html += (
                    f'<p style="color:{DIM}; margin:10px 0 4px 0; font-weight:bold;">'
                    f'Sample metadata types</p>'
                    f'<p style="color:{DIM}; font-size:7pt; margin:0 0 4px 0;">'
                    f'(badges shown on sample entries above)</p>'
                    f'<table cellpadding="2" cellspacing="0">{"".join(type_rows)}</table>'
                )
        if not sample_rows:
            html += f'<p style="color:{DIM}; font-style:italic;">No database loaded.</p>'

        # Node badges: grouped by family, REAL glyphs (the very painter the tree uses), per-file counts, only the
        # entries present in the loaded file unless "Show all entries" is ticked.
        from .. import badges as _bd
        html_badges = ""
        n_absent_total = 0
        for fam in _bd.FAMILIES:
            if fam == "tier" and mode not in ("simulation", "simulation_flat") and mode not in self._THRESHOLD_LEGENDS \
                    and mode != "sample":
                continue         # tier-colour mode: the tier key above already shows disc + symbol per tier
            title, expl, entries = _bd.LEGEND[fam]
            rows = []
            for state, label in entries:
                n = self._count_of(fam, state)
                if n == 0 and not show_all:
                    n_absent_total += 1
                    continue
                rows.append(with_tip(
                    f'<tr><td>{self._badge_img_tag(fam, state, imgs)}</td><td width="6"></td>'
                    f'<td style="color:{DIM if n == 0 else FG}; font-size:8pt;">{label}</td>'
                    f'{self._count_td(n, DIM)}</tr>',
                    _bd.badge_tip(fam, state)
                ))
            if not rows:
                continue
            if fam == "tier":
                sections.append((title, "tier.legend"))
            html_badges += (
                f'<p style="color:{FG}; margin:6px 0 0 0; font-size:8pt; font-weight:bold;">{title}</p>'
                f'<p style="color:{DIM}; font-size:7pt; margin:0 0 2px 0;">{expl}</p>'
                f'<table cellpadding="2" cellspacing="0">{"".join(rows)}</table>'
            )
        sections.append(("Node badges", "tree.badges"))
        html += (
            f'<p style="color:{DIM}; margin:10px 0 4px 0; font-weight:bold;">Node badges</p>'
            f'<p style="color:{DIM}; font-size:7pt; margin:0 0 4px 0;">'
            f'(small icons around each node\'s rim, regardless of Color-by mode: the tier symbol at the upper right, '
            f'then your review, context and read caveats clockwise)</p>'
            f'{html_badges}'
        )
        if n_absent_total:
            html += (f'<p style="color:{DIM}; font-size:7pt; margin:4px 0 0 0;">{n_absent_total} badge '
                     f'{"entry is" if n_absent_total == 1 else "entries are"} not in this file: tick '
                     f'"Show all entries" to list {"it" if n_absent_total == 1 else "them"}.</p>')

        if mode_title:
            sections.append((mode_title, "tier.legend" if mode_title == "Evidence-tier badges" else "tree.color_by"))
            note_html = (
                f'<p style="color:{DIM}; font-size:7pt; margin:0 0 4px 0;">{mode_note}</p>'
                if mode_note else ""
            )
            html += (
                f'<p style="color:{DIM}; margin:10px 0 4px 0; font-weight:bold;">{mode_title}</p>'
                f'{note_html}'
                f'<table cellpadding="2" cellspacing="0">{"".join(mode_rows)}</table>'
            )

        html += '</body></html>'
        doc = self._text.document()
        for name, img in imgs.items():       # register the glyph images the HTML refers to (same painter as the tree)
            doc.addResource(QTextDocument.ImageResource, QUrl(name), img)
        self._text.setHtml(html)
        for name, img in imgs.items():       # setHtml may drop resources: make sure they are there for layout
            doc.addResource(QTextDocument.ImageResource, QUrl(name), img)
        self._img_names = sorted(imgs)
        self._text.set_sections(sections)        # one '?' help button next to each section heading

    # --- node-size key (fed by the tree; see MainWindow._refresh_node_size_legend) ---
    def set_node_size_samples(self, samples, zoom: float) -> None:
        """[(reads, scene radius)] straight from the tree, drawn at radius * zoom screen pixels."""
        self._size_key.set_samples(samples, zoom)

    def set_node_size_controls(self, scale: float, mode: str) -> None:
        """Show the tree's current node-size scale (1.0 = standard) and scaling mode without emitting signals."""
        self._size_key.set_scale(scale)
        self._size_key.set_mode(mode)

    # --- legend helpers ---
    # Tool-tips of the simulation-truth rows (the outcome of reads CALLED AT the node, graded against ground truth).
    _SIM_TIPS = {
        "TP_exact": "The reads called here came from exactly this species: the best outcome.",
        "TP_conservative": "Correct but cautious: the call stopped at the parent of the species the reads truly came from.",
        "pTP": "A correct call at a coarser rank than species: the right lineage, just less specific.",
        "near_TP": "Right genus but the wrong species: a close miss, often a near relative missing from the database.",
        "FP_moderate": "A false positive off the true lineage but within the same order or class.",
        "FP_severe": "A false positive in a different phylum or kingdom: the worst kind of wrong call.",
        "TN": "A PCR duplicate that was correctly recognised and removed.",
        "unclassified": "A simulated read that no node called, so it does not colour any node.",
        "none": "No simulated read was called at this node (a pass-through taxon or a taxon with real reads only).",
    }

    @staticmethod
    def _circle_td(color: str, imgs: Dict[str, object], size_px: int = 12) -> str:
        """A circular legend swatch (the shape of a tree node) as an image cell, plus the spacer cell.
        Every Legend colour entry in every colour mode uses this (Qt rich text cannot draw round shapes from CSS, so
        the circle is an image from legend_widgets.circle_swatch_image, with the tree's own outline constants)."""
        from .legend_widgets import circle_swatch_image
        name = f"swatch:circle/{color}"
        imgs[name] = circle_swatch_image(color, size_px, 2.0)
        return (f'<td><img src="{name}" width="{size_px + 2}" height="{size_px + 2}"></td>'
                f'<td width="4"></td>')
    def _count_of(self, family: str, state) -> int:
        """Nodes in the loaded file carrying this entry; with no file loaded (counts None) every entry counts as present."""
        if self._badge_counts is None:
            return 1
        return int(self._badge_counts.get((family, state), 0))

    def _count_td(self, n: int, dim: str) -> str:
        if self._badge_counts is None:
            return '<td></td>'
        return f'<td align="right" style="color:{dim}; font-size:8pt; padding-left:8px;">{n if n else "-"}</td>'

    def _hidden_note(self, n: int, dim: str) -> str:
        return (f'<tr><td colspan="4" style="color:{dim}; font-size:7pt;">{n} not in this file '
                f'(tick "Show all entries")</td></tr>')

    @staticmethod
    def _badge_img_tag(family: str, state, imgs: Dict[str, object], size_px: int = 14) -> str:
        from .. import badges as _bd
        name = f"badge:{family}/{state}"
        imgs[name] = _bd.badge_image(family, state, size_px, 2.0)
        return f'<img src="{name}" width="{size_px + 4}" height="{size_px + 4}">'


# ─── Batch status panel ───────────────────────────────────────────────────────

class SoftwareVersionsPanel(QWidget):
    """Software & Versions panel: lists all dependency versions from the loaded .fillet file."""

    _COLS = ["Component", "Version", "Path / Notes"]

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(6)

        self._banner = QLabel()
        self._banner.setVisible(False)
        self._banner.setWordWrap(True)
        self._banner.setStyleSheet(
            "background:#5c4000; color:#ffd050; padding:4px 8px; border-radius:4px;"
        )
        layout.addWidget(self._banner)

        from qtpy.QtWidgets import QTableWidget, QHeaderView
        self._table = QTableWidget(0, 3)
        self._table.setHorizontalHeaderLabels(self._COLS)
        self._table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self._table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Interactive)
        self._table.horizontalHeader().setStretchLastSection(False)
        self._table.setColumnWidth(2, 320)
        self._table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setStyleSheet(
            "QTableWidget { font-size: 8pt; }"
            "QTableWidget::item { padding: 2px 4px; }"
        )
        layout.addWidget(self._table, 1)

        btns = QHBoxLayout()
        self._btn_export = QPushButton("Export TSV…")
        self._btn_export.setFixedHeight(26)
        self._btn_export.clicked.connect(self._export_tsv)
        self._btn_methods = QPushButton("Copy Methods Text")
        self._btn_methods.setFixedHeight(26)
        self._btn_methods.clicked.connect(self._copy_methods)
        self._btn_refresh = QPushButton("Refresh")
        self._btn_refresh.setFixedHeight(26)
        self._btn_refresh.clicked.connect(self._refresh_live)
        # W39: this row set the whole right dock's minimum width (~400 px); let the buttons shrink instead
        for _b, _tip in ((self._btn_export, "Export the table as TSV"),
                         (self._btn_methods, "Copy a Methods-section paragraph describing the software versions"),
                         (self._btn_refresh, "Re-read the live software versions")):
            _b.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
            _b.setMinimumWidth(50)
            _b.setToolTip(_tip)
        self._btn_methods.setText("Copy Methods")
        btns.setSpacing(4)
        btns.addWidget(self._btn_export, 1)
        btns.addWidget(self._btn_methods, 1)
        btns.addWidget(self._btn_refresh, 1)
        layout.addLayout(btns)

        self._versions: dict = {}
        self._db_manifests: dict = {}
        self._methods_text: str = ""

    def load_from_meta(self, meta: dict) -> None:
        """Populate from .fillet meta table (key 'versions_json', and, when
        present -- Manifest Phase 2 -- 'nt_db_manifest_json'/
        'kraken_db_manifest_json' for reference-DB build provenance)."""
        import json as _json
        from fillet import __version__ as cur_ver
        raw = meta.get("versions_json")
        if raw:
            try:
                self._versions = _json.loads(raw)
            except Exception:
                self._versions = {}

        self._db_manifests = {}
        for key, label in (("nt_db_manifest_json", "nt_db"), ("kraken_db_manifest_json", "kraken_db")):
            raw_manifest = meta.get(key)
            if not raw_manifest:
                continue
            try:
                parsed = _json.loads(raw_manifest)
            except Exception:
                continue
            if isinstance(parsed, dict):
                self._db_manifests[label] = parsed

        if not self._versions:
            self._refresh_live()
            return

        # Version mismatch banner
        file_ver = self._versions.get("fillet", {}).get("version", "")
        if file_ver and file_ver != cur_ver:
            self._banner.setText(
                f"⚠ File was created with Fillet v{file_ver} — "
                f"current version is v{cur_ver}."
            )
            self._banner.setVisible(True)
        else:
            self._banner.setVisible(False)

        self._populate_table(self._versions)

    def _refresh_live(self) -> None:
        from fillet.versions import collect_versions, versions_methods_paragraph
        self._versions = collect_versions()
        self._populate_table(self._versions)
        self._methods_text = versions_methods_paragraph(self._versions)

    def _populate_table(self, versions: dict) -> None:
        from fillet.versions import versions_as_rows, versions_methods_paragraph
        rows = versions_as_rows(versions)
        rows.extend(self._db_manifest_rows())
        self._methods_text = versions_methods_paragraph(versions)
        self._table.setRowCount(len(rows))
        from qtpy.QtWidgets import QTableWidgetItem
        for r, row in enumerate(rows):
            self._table.setItem(r, 0, QTableWidgetItem(row["component"]))
            self._table.setItem(r, 1, QTableWidgetItem(row["version"]))
            notes = row["notes"] or row["path"]
            self._table.setItem(r, 2, QTableWidgetItem(notes))
        self._table.resizeRowsToContents()

    def _db_manifest_rows(self) -> list:
        """Reference-DB build-provenance rows (Manifest Phase 2), appended
        after the regular software/tool version rows -- {} when no manifest
        was found for either DB at classification time (older DB, or one
        built outside Fillet's own tooling), which is a normal, silent case."""
        labels = {"nt_db": "NT BLAST DB", "kraken_db": "KrakenUniq DB"}
        rows = []
        for key, label in labels.items():
            m = self._db_manifests.get(key)
            if not m:
                continue
            snapshot_date = (m.get("source") or {}).get("nt_snapshot_date") or ""
            notes_bits = [b for b in (
                f"snapshot: {snapshot_date}" if snapshot_date else "",
                f"built: {m.get('created_at', '')[:10]}",
            ) if b]
            rows.append({
                "component": label,
                "version": m.get("build_id", "(unknown build)"),
                "notes": ", ".join(notes_bits),
                "path": "",
            })
        return rows

    def _export_tsv(self) -> None:
        from qtpy.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(self, "Export versions TSV", "software_versions.tsv",
                                               "TSV files (*.tsv);;All files (*)")
        if not path:
            return
        from fillet.versions import versions_as_tsv
        Path(path).write_text(versions_as_tsv(self._versions), encoding="utf-8")

    def _copy_methods(self) -> None:
        from qtpy.QtWidgets import QApplication
        QApplication.clipboard().setText(self._methods_text)


class PipelineParamsPanel(QWidget):
    """Pipeline Parameters tab: shows all LCA / filter settings stored in the .fillet file."""

    # (section_title, [(display_name, param_key), ...])
    _SECTIONS = [
        ("Run Info", [
            ("Stage",              "stage"),
            ("Timestamp",          "run_timestamp"),
            ("Sample ID",          "sample_id"),
            ("Fillet version",     "fillet_version"),
        ]),
        ("Paths / Database", [
            ("BLAST DB dir",       "blast_db_dir"),
            ("LAST DB prefix",     "last_db_prefix"),
            ("Taxonomy nodes",     "nodes_path"),
            ("Taxonomy names",     "names_path"),
            ("Kraken DB",          "kraken_db"),
            ("Regional taxa file", "regional_taxa"),
            ("LAST train file",    "last_train_file"),
        ]),
        ("Alignment", [
            ("Mode",               "mode"),
            ("Ref mode",           "ref_mode"),
            ("LAST min score",     "last_min_score"),
            ("LAST max seed hits (−m)", "last_m"),
            ("E-value ceiling",    "evalue"),
            ("EM iterations",      "em_iterations"),
            ("Root taxid",         "root_taxid"),
        ]),
        ("Hit Filters", [
            ("Min bitscore",            "min_bitscore"),
            ("Max e-value",             "max_evalue"),
            ("Min alignment length",    "min_aln_len"),
            ("Min % identity",          "min_pident"),
            ("Min query coverage",      "min_qcov"),
            ("Min read length",         "min_read_len"),
            ("Max read length",         "max_read_len"),
            ("Top bitscore fraction",   "top_bitscore_fraction"),
            ("Max hits / read",         "max_hits_per_read"),
            ("Max hits / taxon",        "max_hits_per_taxon"),
            ("Max hits / genus (hard cap)", "max_hits_per_genus"),
        ]),
        ("LCA / Assignment", [
            ("Min node posterior",          "min_node_posterior"),
            ("Min posterior margin",        "min_posterior_margin"),
            ("Max assignment rank",         "max_assignment_rank_level"),
            ("Min EM coherence fraction",   "min_em_coherence_fraction"),
            ("EM coherence max LCA level",  "em_coherence_max_lca_level"),
        ]),
        ("Soft Caps & Algorithmic Flags", [
            ("Cross-clade graduated penalty", "cross_clade_graduated"),
            ("Genus soft cap (TBF)",          "genus_soft_cap_tbf"),
        ]),
        ("Summary Filters", [
            ("Min cumulative reads",           "min_cumulative_reads"),
            ("Min reference breadth",          "min_best_reference_breadth"),
            ("Max top locus fraction",         "max_top_locus_fraction"),
            ("Max stack concentration",        "max_stack_concentration_filter"),
            ("Max stack concentration (euk)",  "max_stack_concentration_filter_eukaryotes"),
            ("Max euk stacking windows",       "max_eukaryote_stacking_windows"),
            ("Min unique refs (species)",      "min_unique_references_for_species"),
            ("Min mean windows / ref",         "min_mean_windows_per_ref"),
            ("Max per-ref SES filter",         "max_per_ref_ses_filter"),
            ("SES filter",                     "ses_filter"),
            ("SES combined filter",            "ses_combined_filter"),
            ("SES combined max windows",       "ses_combined_max_windows"),
            ("Min reads (fungi)",              "min_reads_fungi"),
            ("Min composite authenticity",     "min_composite_authenticity"),
            ("Composite damage weight (fungi)","composite_damage_weight_fungi"),
            ("Incongruent dominant fraction",  "incongruent_dominant_fraction"),
            ("Min confident read fraction",    "min_confident_read_fraction"),
        ]),
        ("Damage & Weights", [
            ("Damage mode",          "damage_mode"),
            ("Regional prior weight","regional_prior"),
        ]),
    ]

    _SECTION_BG   = QColor("#2a3540")
    _SECTION_FG   = QColor("#90c8f0")
    _EMPTY_COLOR  = QColor("#5a6870")

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(6)

        self._banner = QLabel("No parameters stored — open a .fillet file created with Fillet v0.9+")
        self._banner.setWordWrap(True)
        self._banner.setStyleSheet(
            "color: #7890a0; font-style: italic; padding: 4px;"
        )
        layout.addWidget(self._banner)

        from qtpy.QtWidgets import QTableWidget, QHeaderView
        self._table = QTableWidget(0, 2)
        self._table.setHorizontalHeaderLabels(["Parameter", "Value"])
        # W57: both columns user-resizable (Value used Stretch = not resizable); label column default 150 px
        self._table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Interactive)
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Interactive)
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.horizontalHeader().setMinimumSectionSize(60)
        self._table.setColumnWidth(0, 150)
        self._table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(False)
        self._table.verticalHeader().setVisible(False)
        self._table.setStyleSheet(
            "QTableWidget { font-size: 8pt; }"
            "QTableWidget::item { padding: 2px 6px; }"
        )
        self._table.setVisible(False)
        layout.addWidget(self._table, 1)

        btns = QHBoxLayout()
        self._btn_export = QPushButton("Export TSV…")
        self._btn_export.setFixedHeight(26)
        self._btn_export.clicked.connect(self._export_tsv)
        self._btn_export.setEnabled(False)
        btns.addWidget(self._btn_export)
        btns.addStretch()
        layout.addLayout(btns)

        self._params: Dict[str, str] = {}

    @staticmethod
    def _antiquity_rows(params: Dict[str, str]) -> list:
        """[('_SECTION_', title), (sample, 'ancient (probe mean ... > 0.05)'), ...] from the antiquity.* rows,
        or [] when the file records none."""
        try:
            from ..antiquity_record import describe_all, from_param_rows
            recs = from_param_rows(params)
            if not recs:
                return []
            out: list = [("_SECTION_", "Damage mode decision (per sample, recorded by the classifier)")]
            out.extend((sid, text) for sid, text in describe_all(recs))
            return out
        except Exception:
            return []

    def load_params(self, params: Dict[str, str]) -> None:
        """Populate from pipeline_params dict (param_key → param_value)."""
        self._params = params
        if not params:
            self._banner.setVisible(True)
            self._table.setVisible(False)
            self._btn_export.setEnabled(False)
            return

        self._banner.setVisible(False)
        self._table.setVisible(True)
        self._btn_export.setEnabled(True)

        from qtpy.QtWidgets import QTableWidgetItem
        rows: list = []
        for section_title, entries in self._SECTIONS:
            rows.append(("_SECTION_", section_title))
            for display_name, key in entries:
                val = params.get(key, "")
                rows.append((display_name, val))
        # W77: the per-sample antiquity decision the classifier recorded (additive; absent for files made before it)
        rows.extend(self._antiquity_rows(params))

        # W55: section bands follow the active theme (they were fixed dark-blue chips on every theme)
        _sec_bg = QColor(C_BORDER)
        _sec_fg = QColor(C_TEXT)
        self._table.setRowCount(len(rows))
        for r, (name, val) in enumerate(rows):
            if name == "_SECTION_":
                item = QTableWidgetItem(f"  {val}")
                item.setBackground(_sec_bg)
                item.setForeground(_sec_fg)
                font = item.font()
                font.setBold(True)
                font.setPointSize(font.pointSize() - 1)
                item.setFont(font)
                self._table.setItem(r, 0, item)
                spacer = QTableWidgetItem("")
                spacer.setBackground(_sec_bg)
                self._table.setItem(r, 1, spacer)
                self._table.setRowHeight(r, 20)
            else:
                name_item = QTableWidgetItem(f"  {name}")
                val_item = QTableWidgetItem(val if val else "")
                if not val:
                    val_item.setForeground(self._EMPTY_COLOR)
                    val_item.setText("(default)")
                name_item.setToolTip(name)      # W57: full text when the column is narrow
                val_item.setToolTip(val if val else "(default: not set for this run)")
                self._table.setItem(r, 0, name_item)
                self._table.setItem(r, 1, val_item)
                self._table.setRowHeight(r, 18)

        # W57: sensible default widths that stay user-resizable: the label column fits its text up to 170 px (was a
        # fixed 230 px that squeezed Value in a narrow dock); Value takes the rest and scrolls.
        self._table.resizeColumnToContents(0)
        self._table.setColumnWidth(0, max(90, min(self._table.columnWidth(0), 170)))

    def _export_tsv(self) -> None:
        from qtpy.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(
            self, "Export pipeline parameters", "pipeline_params.tsv",
            "TSV files (*.tsv);;All files (*)"
        )
        if not path:
            return
        lines = ["parameter\tvalue"]
        for section_title, entries in self._SECTIONS:
            lines.append(f"# {section_title}\t")
            for display_name, key in entries:
                val = self._params.get(key, "")
                lines.append(f"{display_name}\t{val}")
        for name, val in self._antiquity_rows(self._params):
            lines.append(f"# {val}\t" if name == "_SECTION_" else f"{name}\t{val}")
        Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


class BatchStatusPanel(QWidget):
    """Live view of batch_progress.json with auto-refresh."""

    _STATUS_COLORS = {
        "complete": QColor("#50b840"),
        "running":  QColor("#3498e0"),
        "failed":   QColor("#e03838"),
        "pending":  QColor("#7890a0"),
    }
    _COLS = [
        ("library_id",       "Library_ID"),
        ("pipeline_status",  "Status"),
        ("current_stage",    "Stage"),
        ("raw_reads",        "Raw_Reads"),
        ("after_dedup",      "Dedup"),
        ("reads_classified", "Classified"),
        ("reads_assigned",   "Assigned"),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)
        self._batch_dir: Optional[str] = None
        self._auto_refresh = True

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(6)

        # Top bar
        top = QHBoxLayout()
        top.setSpacing(6)
        btn_browse = QPushButton("Browse batch dir…")
        btn_browse.setFixedHeight(28)
        btn_browse.clicked.connect(self._browse)
        top.addWidget(btn_browse)

        self._path_label = QLabel("No batch directory selected")
        self._path_label.setStyleSheet("color: #7890a0;")
        self._path_label.setWordWrap(False)
        top.addWidget(self._path_label, 1)

        self._btn_refresh_toggle = QPushButton("Auto-refresh: ON")
        self._btn_refresh_toggle.setFixedHeight(28)
        self._btn_refresh_toggle.setCheckable(True)
        self._btn_refresh_toggle.setChecked(True)
        self._btn_refresh_toggle.clicked.connect(self._toggle_refresh)
        top.addWidget(self._btn_refresh_toggle)

        btn_now = QPushButton("Refresh now")
        btn_now.setFixedHeight(28)
        btn_now.clicked.connect(self._refresh)
        top.addWidget(btn_now)

        layout.addLayout(top)

        self._summary_label = QLabel("")
        self._summary_label.setStyleSheet("color: palette(window-text); font-size: 10pt;")
        layout.addWidget(self._summary_label)

        self._table = QTableWidget()
        self._table.setColumnCount(len(self._COLS))
        self._table.setHorizontalHeaderLabels([d for _, d in self._COLS])
        self._table.setAlternatingRowColors(True)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.verticalHeader().setVisible(False)
        self._table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for col in range(1, len(self._COLS)):
            self._table.horizontalHeader().setSectionResizeMode(col, QHeaderView.ResizeToContents)
        layout.addWidget(self._table)

        self._timer = QTimer(self)
        self._timer.setInterval(5000)
        self._timer.timeout.connect(self._refresh)
        self._timer.start()

        self._show_placeholder("Select a batch output directory to begin.")

    def set_batch_dir(self, path: str) -> None:
        self._batch_dir = path
        self._path_label.setText(path)
        self._refresh()

    def _browse(self) -> None:
        start = self._batch_dir or ""
        chosen = QFileDialog.getExistingDirectory(
            self, "Open batch output directory", start
        )
        if chosen:
            self.set_batch_dir(chosen)

    def _toggle_refresh(self, checked: bool) -> None:
        self._auto_refresh = checked
        self._btn_refresh_toggle.setText(
            "Auto-refresh: ON" if checked else "Auto-refresh: OFF"
        )
        if checked:
            self._timer.start()
        else:
            self._timer.stop()

    def _refresh(self) -> None:
        if not self._batch_dir:
            return
        json_path = Path(self._batch_dir) / "batch_progress.json"
        if not json_path.exists():
            self._show_placeholder(f"batch_progress.json not found in:\n{self._batch_dir}")
            return
        try:
            data = json.loads(json_path.read_text(encoding="utf-8"))
        except Exception as exc:
            self._show_placeholder(f"Error reading batch_progress.json:\n{exc}")
            return
        if not isinstance(data, dict):
            self._show_placeholder("batch_progress.json has unexpected format.")
            return
        self._populate(data)

    def _show_placeholder(self, msg: str) -> None:
        self._table.setRowCount(0)
        self._summary_label.setText(msg)

    def _populate(self, data: dict) -> None:
        rows = list(data.items())
        n_complete = sum(1 for _, v in rows if (v or {}).get("pipeline_status") == "complete")
        n_failed   = sum(1 for _, v in rows if (v or {}).get("pipeline_status") == "failed")
        n_running  = sum(1 for _, v in rows if (v or {}).get("pipeline_status") == "running")
        total = len(rows)
        self._summary_label.setText(
            f"{n_complete}/{total} complete  ·  {n_failed} failed  ·  {n_running} running"
        )

        self._table.setRowCount(total)
        for row_i, (lib_id, info) in enumerate(rows):
            info = info or {}
            status = str(info.get("pipeline_status") or info.get("status") or "pending")
            color = self._STATUS_COLORS.get(status, self._STATUS_COLORS["pending"])

            stage_val = info.get("current_stage")
            stage_str = str(stage_val) if stage_val is not None else "—"

            def _fmt_int(v) -> str:
                if v is None:
                    return "—"
                try:
                    return f"{int(float(v)):,}"
                except (ValueError, TypeError):
                    return str(v)

            values = [
                lib_id,
                status,
                stage_str,
                _fmt_int(info.get("raw_reads")),
                _fmt_int(info.get("after_dedup")),
                _fmt_int(info.get("reads_classified")),
                _fmt_int(info.get("reads_assigned")),
            ]
            for col_i, val in enumerate(values):
                item = QTableWidgetItem(val)
                item.setForeground(QBrush(color))
                item.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled)
                self._table.setItem(row_i, col_i, item)


# ─── Full metrics data table ──────────────────────────────────────────────────

class _NumericItem(QTableWidgetItem):
    """QTableWidgetItem that sorts numerically using UserRole value."""

    def __lt__(self, other: QTableWidgetItem) -> bool:
        try:
            return float(self.data(Qt.UserRole) or 0) < float(other.data(Qt.UserRole) or 0)
        except (ValueError, TypeError):
            return super().__lt__(other)


class TaxaDataTable(QWidget):
    """Full-metrics data table — all taxa, all columns, fully sortable.

    Equivalent to the spreadsheet/RStudio data view: every metric as a column,
    sortable by clicking header, with copy-to-clipboard and CSV export.
    """

    node_selected = Signal(dict)

    _COLS = [
        ("Taxon",        "name",                      "str"),
        ("Rank",         "rank",                      "str"),
        ("Taxid",        "taxid",                     "str"),
        ("Hard Reads",   "hard_reads",                "int"),
        ("Weighted",     "weighted_reads",            "float2"),
        ("Mean Post.",   "mean_posterior",            "float3"),
        ("Blank Frac.",  "blank_fraction",            "float4"),
        ("Best Breadth", "best_reference_breadth",    "float4"),
        ("Mean Breadth", "mean_reference_breadth",    "float4"),
        ("Max Stack",    "max_stack_depth",           "int"),
        ("Stack Conc.",  "stack_concentration",       "float3"),
        ("Unique Refs",  "unique_references",         "int"),
        # W23: units/meaning in the headers (fractions 0-1 here, kept numeric for sorting/CSV)
        ("Mean Dmg (score 0-1)",    "mean_damage_score",  "float3"),
        ("Max Dmg (1 read, noisy)", "max_damage_score",   "float3"),
        ("Peak C>T 5' (0-1)",       "max_terminus_ct_5p", "float3"),
        ("Peak G>A 3' (0-1)",       "max_terminus_ga_3p", "float3"),
        ("Evidence tier (effective)", "authenticity_tier",          "tier"),
        ("Computed tier",            "authenticity_tier_computed",  "tier"),
        ("RPM",         "reads_per_million",         "float2"),
        ("Rel. Abund.",  "relative_abundance",        "float6"),
        ("Eco",          "eco_support",               "bool"),
        ("Pal",          "pal_support",               "bool"),
        ("Fos",          "fos_support",               "bool"),
        ("Flags",        "flags",                     "str"),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)
        self._nodes: List[dict] = []
        self._min_reads: int = 0
        self._name_filter: str = ""
        self._colored_cols: set = set()

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Toolbar row
        hdr = QHBoxLayout()
        hdr.setSpacing(6)
        self._count_label = QLabel("No data loaded")
        self._count_label.setStyleSheet("color: #7890a0; font-size: 9pt;")
        hdr.addWidget(self._count_label)
        hdr.addStretch()
        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText("Filter by name…")
        self._search_edit.setFixedWidth(180)
        self._search_edit.setFixedHeight(24)
        self._search_edit.textChanged.connect(self._on_filter)
        hdr.addWidget(self._search_edit)
        btn_copy = QPushButton("Copy selected")
        btn_copy.setFixedHeight(24)
        btn_copy.setToolTip("Copy selected rows to clipboard as TSV")
        btn_copy.clicked.connect(self._copy_selected)
        hdr.addWidget(btn_copy)
        btn_export = QPushButton("Export CSV…")
        btn_export.setFixedHeight(24)
        btn_export.clicked.connect(self._export_csv)
        hdr.addWidget(btn_export)
        layout.addLayout(hdr)

        # Table
        self._table = QTableWidget()
        self._table.setColumnCount(len(self._COLS))
        self._table.setHorizontalHeaderLabels([c[0] for c in self._COLS])
        self._table.setAlternatingRowColors(True)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setSortingEnabled(True)
        self._table.verticalHeader().setVisible(False)
        self._table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        for col in range(1, len(self._COLS)):
            self._table.horizontalHeader().setSectionResizeMode(
                col, QHeaderView.ResizeToContents
            )
        self._table.itemSelectionChanged.connect(self._on_sel)
        self._table.setContextMenuPolicy(Qt.CustomContextMenu)
        self._table.customContextMenuRequested.connect(self._show_context_menu)
        self._table.horizontalHeader().setContextMenuPolicy(Qt.CustomContextMenu)
        self._table.horizontalHeader().customContextMenuRequested.connect(self._header_context_menu)
        layout.addWidget(self._table)

    def load(self, tree: dict, samples: List[str]) -> None:
        self._nodes = []
        _collect_nodes(tree, self._nodes)
        # Virtual/pseudo-taxon nodes (__unclassified__ etc.) have no real
        # taxid, no NCBI entry, and their cumulative/column-total semantics
        # don't apply the same way as a real taxon -- without this filter
        # they appeared as real taxa rows (counted toward totals, exported
        # to CSV, offered a dead NCBI link, dominating the colour gradient
        # since they're typically the largest single bucket).
        self._nodes = [n for n in self._nodes if not n.get("is_virtual_node")]
        self._render()

    def set_min_reads(self, min_reads: int) -> None:
        self._min_reads = min_reads
        self._render()

    def set_name_filter(self, text: str) -> None:
        self._name_filter = text.lower()
        self._render()

    def _on_filter(self, text: str) -> None:
        self._name_filter = text.lower()
        self._render()

    def _render(self) -> None:
        filtered = [
            n for n in self._nodes
            if int((n.get("metrics") or {}).get("hard_reads") or 0) > 0
            and (self._min_reads <= 0
                 or int((n.get("metrics") or {}).get("hard_reads") or 0) >= self._min_reads)
            and (not self._name_filter
                 or self._name_filter in (n.get("name") or "").lower())
        ]
        self._table.setSortingEnabled(False)
        self._table.setRowCount(len(filtered))
        for row, n in enumerate(filtered):
            m = n.get("metrics") or {}
            flags = n.get("flags") or []
            color = _support_color(flags, int(m.get("hard_reads") or 0))
            vals = self._extract_row(n, m, flags)
            # Every reader of this row's stashed node (_on_sel,
            # _show_context_menu, _sync/_highlight_taxids_in_data) only ever
            # reads taxid/name/rank/metrics/flags -- never `children`. But
            # `n` still carries its own `children` key pointing at the ENTIRE
            # nested subtree beneath it (payload() never strips this), so for
            # a higher-rank node that pooled many descendants, storing `n`
            # as-is via Qt's setData() means marshalling that whole subtree
            # through a QVariant -- measured at ~1s combined for a real
            # production file's 223 visible rows, on top of the ~15s the
            # once-per-column redundancy (fixed above) already cost. Strip
            # `children` before stashing so this is a cheap shallow dict.
            n_stashed = {k: v for k, v in n.items() if k != "children"}
            for col, (val_str, num_val) in enumerate(vals):
                if self._COLS[col][2] in ("int", "float2", "float3", "float4", "float6"):
                    item = _NumericItem(val_str)
                    item.setData(Qt.UserRole, num_val)
                else:
                    item = QTableWidgetItem(val_str)
                item.setForeground(QBrush(color))
                item.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled)
                if col == 0:
                    # Storing the full node dict via Qt's setData() is >100x
                    # slower than a native str/int (each call marshals the
                    # arbitrary Python object through a QVariant) -- doing it
                    # on all 21 columns of every row measured at 15+ seconds
                    # for a real production file with only 223 visible rows
                    # (2026-07-24 finding: this, not I/O, was the entire
                    # "View: Data lags" freeze). Store it once per row, on
                    # column 0 only; every reader below already fetches (or
                    # now fetches) column 0's item specifically rather than
                    # trusting an arbitrary selected/clicked column.
                    item.setData(Qt.UserRole + 1, n_stashed)
                self._table.setItem(row, col, item)
        self._table.setSortingEnabled(True)
        self._apply_column_colors()
        self._count_label.setText(
            f"{len(filtered):,} taxa"
            + (f" (filtered from {len(self._nodes):,})" if len(filtered) < len(self._nodes) else "")
        )

    def _extract_row(self, n: dict, m: dict, flags: list) -> List[tuple]:
        """Return list of (display_str, numeric_val) for each column."""
        stk = float(m.get("stack_concentration") or m.get("top_locus_fraction") or 0)
        rows = []
        for _, key, fmt in self._COLS:
            if key == "name":
                rows.append((str(n.get("name") or "?"), 0))
            elif key == "rank":
                rows.append((str(n.get("rank") or ""), 0))
            elif key == "taxid":
                rows.append((str(n.get("taxid") or ""), 0))
            elif key == "flags":
                rows.append(("; ".join(flags), 0))
            elif key == "stack_concentration":
                rows.append((f"{stk:.3f}", stk))
            elif fmt == "bool":
                v = bool(m.get(key))
                rows.append(("yes" if v else "", 1.0 if v else 0.0))
            elif fmt == "int":
                v = int(m.get(key) or 0)
                rows.append((f"{v:,}" if v != 0 else "", float(v)))
            elif fmt == "tier":
                # Unlike a plain count, tier 0 ("Rejected") is a real,
                # meaningful classification (relic_lca.py) -- only genuinely
                # absent tier data (None) should render blank, not tier 0.
                from .. import user_tier as _ut
                _eff, _comp, _usr = _ut.tier_info(m)
                raw = _comp if key == "authenticity_tier_computed" else _eff
                v = int(raw) if raw is not None else None
                _txt = str(v) if v is not None else ""
                if _usr and key == "authenticity_tier":
                    _txt += " (user-set)"       # the effective tier is the user's T6; the next column keeps the computed one
                rows.append((_txt, float(v) if v is not None else 0.0))
            elif fmt == "float2":
                v = float(m.get(key) or 0)
                rows.append((f"{v:.2f}" if v != 0 else "", v))
            elif fmt == "float3":
                v = float(m.get(key) or 0)
                rows.append((f"{v:.3f}" if v != 0 else "", v))
            elif fmt == "float4":
                v = float(m.get(key) or 0)
                rows.append((f"{v:.4f}" if v != 0 else "", v))
            elif fmt == "float6":
                v = float(m.get(key) or 0)
                rows.append((f"{v:.6f}" if v != 0 else "", v))
            else:
                rows.append((str(m.get(key) or ""), 0))
        return rows

    def _on_sel(self) -> None:
        rows = self._table.selectedItems()
        if rows:
            # Node data lives only on column 0 now (see _render()) -- fetch
            # it explicitly rather than trusting selectedItems()[0]'s column.
            item0 = self._table.item(rows[0].row(), 0)
            n = item0.data(Qt.UserRole + 1) if item0 else None
            if n:
                self.node_selected.emit(n)

    def _copy_selected(self) -> None:
        rows = sorted(set(item.row() for item in self._table.selectedItems()))
        if not rows:
            QMessageBox.information(self, "Nothing selected", "Select rows first.")
            return
        header = "\t".join(c[0] for c in self._COLS)
        lines = [header]
        for row in rows:
            cells = []
            for col in range(len(self._COLS)):
                item = self._table.item(row, col)
                cells.append(item.text() if item else "")
            lines.append("\t".join(cells))
        QApplication.clipboard().setText("\n".join(lines))

    def _export_csv(self) -> None:
        if not self._nodes:
            QMessageBox.information(self, "No data", "Load a database first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export full metrics table", "fillet_metrics.csv",
            "CSV (*.csv);;All files (*)",
        )
        if not path:
            return
        import csv
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([c[0] for c in self._COLS])
            for row in range(self._table.rowCount()):
                cells = []
                for col in range(len(self._COLS)):
                    item = self._table.item(row, col)
                    cells.append(item.text() if item else "")
                w.writerow(cells)
        QMessageBox.information(self, "Exported", f"Metrics table saved to:\n{path}")

    # ── Column-header conditional formatting ───────────────────────────────

    # Map metric key → highlight colour hex
    _COL_COLOR_MAP: Dict[str, str] = {
        "blank_fraction":          "#e03838",
        "stack_concentration":     "#e03838",
        "max_stack_depth":         "#e03838",
        "mean_damage_score":       "#e08028",
        "max_damage_score":        "#e08028",
        "mean_posterior":          "#50b840",
        "best_reference_breadth":  "#50b840",
        "mean_reference_breadth":  "#50b840",
    }
    _COL_DEFAULT_COLOR: str = "#3498e0"

    def _header_context_menu(self, pos) -> None:
        """Right-click on a column header: toggle conditional colour scaling."""
        col = self._table.horizontalHeader().logicalIndexAt(pos)
        if col < 0 or col >= len(self._COLS):
            return
        _, metric_key, fmt = self._COLS[col]
        # Only numeric columns are colourable
        if fmt == "str":
            return
        menu = QMenu(self)
        act_color = QAction("Color by value", self)
        act_color.setCheckable(True)
        act_color.setChecked(col in self._colored_cols)
        def _toggle_color():
            if col in self._colored_cols:
                self._colored_cols.discard(col)
            else:
                self._colored_cols.add(col)
            self._apply_column_colors()
        act_color.triggered.connect(_toggle_color)
        menu.addAction(act_color)
        act_clear = QAction("Clear all colors", self)
        def _clear_all():
            self._colored_cols.clear()
            self._apply_column_colors()
        act_clear.triggered.connect(_clear_all)
        menu.addAction(act_clear)
        menu.exec(self._table.horizontalHeader().mapToGlobal(pos))

    def _apply_column_colors(self) -> None:
        """Apply Excel-style background gradient to every column in _colored_cols."""
        n_rows = self._table.rowCount()
        n_cols = len(self._COLS)
        bg_base = QColor(C_BG)   # W33: the numeric-cell gradient starts from the ACTIVE page colour (was navy)

        # First, reset background on ALL numeric cells so removing a col works
        for col in range(n_cols):
            _, _, fmt = self._COLS[col]
            if fmt == "str":
                continue
            if col not in self._colored_cols:
                for row in range(n_rows):
                    item = self._table.item(row, col)
                    if item is not None:
                        item.setBackground(QBrush(bg_base))

        for col in self._colored_cols:
            if col >= n_cols:
                continue
            _, metric_key, fmt = self._COLS[col]
            if fmt == "str":
                continue

            # Gather numeric values from UserRole
            values = []
            for row in range(n_rows):
                item = self._table.item(row, col)
                if item is not None:
                    v = item.data(Qt.UserRole)
                    if v is not None:
                        values.append(float(v))
                    else:
                        values.append(0.0)
                else:
                    values.append(0.0)

            min_val = min(values) if values else 0.0
            max_val = max(values) if values else 0.0
            val_range = max_val - min_val

            # Skip column if all zeros or no meaningful range
            if val_range < 1e-12 or max_val == 0.0:
                continue

            hi_hex = self._COL_COLOR_MAP.get(metric_key, self._COL_DEFAULT_COLOR)
            hi_color = QColor(hi_hex)

            for row, raw_val in enumerate(values):
                item = self._table.item(row, col)
                if item is None:
                    continue
                t = max(0.0, min(1.0, (raw_val - min_val) / val_range))
                # Interpolate bg_base → hi_color
                r = int(bg_base.red()   + t * (hi_color.red()   - bg_base.red()))
                g = int(bg_base.green() + t * (hi_color.green() - bg_base.green()))
                b = int(bg_base.blue()  + t * (hi_color.blue()  - bg_base.blue()))
                item.setBackground(QBrush(QColor(r, g, b)))

    def _show_context_menu(self, pos) -> None:
        rows = self._table.selectedItems()
        if not rows:
            return
        item0 = self._table.item(rows[0].row(), 0)
        n = item0.data(Qt.UserRole + 1) if item0 else None
        if not n:
            return
        taxid = str(n.get("taxid") or "")
        name = n.get("name") or taxid
        menu = QMenu(self)
        act_copy = QAction(f"Copy name '{name}'", self)
        act_copy.triggered.connect(lambda: QApplication.clipboard().setText(name))
        menu.addAction(act_copy)
        act_id = QAction("Copy taxid", self)
        act_id.triggered.connect(lambda: QApplication.clipboard().setText(taxid))
        menu.addAction(act_id)
        act_ncbi = QAction("View on NCBI Taxonomy…", self)
        act_ncbi.triggered.connect(
            lambda: QDesktopServices.openUrl(
                QUrl(f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={taxid}")
            )
        )
        menu.addAction(act_ncbi)
        menu.exec(self._table.viewport().mapToGlobal(pos))


# ─── Settings dialog ───────────────────────────────────────────────────────────

class DeconvolveDialog(QDialog):
    """After-action deconvolution dialog.

    Lets the user pick specific LCA-collapsed clades to re-analyse with a
    targeted mini reference database.  Runs 'fillet deconvolve' as a
    subprocess and streams progress into a scrolling log widget.
    """

    #: emitted when deconvolution finishes and the SQLite DB was updated
    finished_ok = Signal(str)  # path to updated SQLite

    def __init__(self, parent=None, sample_dir: str = "", sqlite_path: str = "",
                 clades: list = None):
        """
        Parameters
        ----------
        sample_dir : Fillet output directory containing taxon_summary.tsv etc.
        sqlite_path : path to the .viewer.sqlite for this sample (may be "").
        clades : list of (taxid, name, fraction) tuples for pre-population.
        """
        super().__init__(parent)
        self.setWindowTitle("After-action Deconvolution")
        self.setMinimumWidth(640)
        self.setMinimumHeight(500)
        self._sample_dir = sample_dir
        self._sqlite_path = sqlite_path
        self._clades = clades or []
        self._process = None
        self._build_ui()

    def _build_ui(self) -> None:
        from qtpy.QtWidgets import (
            QListWidget, QListWidgetItem,
            QProgressBar,
        )

        outer = QVBoxLayout(self)
        outer.setSpacing(8)

        # ── Sample directory ──────────────────────────────────────────────
        dir_row = QHBoxLayout()
        dir_row.addWidget(QLabel("Sample dir:"))
        self._dir_edit = QLineEdit(self._sample_dir)
        self._dir_edit.setPlaceholderText("Path to Fillet output directory…")
        dir_row.addWidget(self._dir_edit, 1)
        browse_btn = QPushButton("Browse…")
        browse_btn.clicked.connect(self._browse_dir)
        dir_row.addWidget(browse_btn)
        outer.addLayout(dir_row)

        # ── Reference DB path (optional, enables mini-DB enrichment) ──────
        db_row = QHBoxLayout()
        db_row.addWidget(QLabel("LAST DB (optional):"))
        self._db_edit = QLineEdit()
        self._db_edit.setPlaceholderText("Path to LAST database (enables per-clade mini-DB enrichment)…")
        db_row.addWidget(self._db_edit, 1)
        db_browse = QPushButton("Browse…")
        db_browse.clicked.connect(self._browse_db)
        db_row.addWidget(db_browse)
        outer.addLayout(db_row)

        # ── Query reads path (optional) ───────────────────────────────────
        q_row = QHBoxLayout()
        q_row.addWidget(QLabel("Query reads (optional):"))
        self._q_edit = QLineEdit()
        self._q_edit.setPlaceholderText("Original query FASTQ/FASTA for mini-DB re-alignment…")
        q_row.addWidget(self._q_edit, 1)
        q_browse = QPushButton("Browse…")
        q_browse.clicked.connect(self._browse_query)
        q_row.addWidget(q_browse)
        outer.addLayout(q_row)

        # ── Clade checklist ───────────────────────────────────────────────
        grp = QGroupBox("Clades to deconvolve (leave all unchecked to auto-detect)")
        grp_lay = QVBoxLayout(grp)
        self._clade_list = QListWidget()
        self._clade_list.setMaximumHeight(130)
        for taxid, name, frac in self._clades:
            item = QListWidgetItem(f"{name}  ({frac * 100:.0f}% top child)  taxid={taxid}")
            item.setData(Qt.UserRole, taxid)
            item.setCheckState(Qt.Unchecked)
            self._clade_list.addItem(item)
        grp_lay.addWidget(self._clade_list)
        chk_row = QHBoxLayout()
        sel_all_btn = QPushButton("Select all")
        sel_all_btn.clicked.connect(lambda: self._set_all_checks(Qt.Checked))
        clr_all_btn = QPushButton("Clear all")
        clr_all_btn.clicked.connect(lambda: self._set_all_checks(Qt.Unchecked))
        chk_row.addWidget(sel_all_btn)
        chk_row.addWidget(clr_all_btn)
        chk_row.addStretch()
        grp_lay.addLayout(chk_row)
        outer.addWidget(grp)

        # ── Sensitivity ───────────────────────────────────────────────────
        sens_row = QHBoxLayout()
        sens_row.addWidget(QLabel("Sensitivity:"))
        self._sensitivity_combo = QComboBox()
        _SENS_OPTIONS = [
            ("fast",       "Fast  —  observed genera, 5 mt/taxon  (~1–3 min/clade)"),
            ("balanced",   "Balanced  —  observed families, 15 mt/taxon  (~5–15 min/clade)  ★ recommended"),
            ("thorough",   "Thorough  —  observed families, 30 mt/taxon  (~15–45 min/clade)"),
            ("exhaustive", "Exhaustive  —  full clade, 50 mt/taxon  (~30–120 min/clade)"),
        ]
        for key, label in _SENS_OPTIONS:
            self._sensitivity_combo.addItem(label, key)
        self._sensitivity_combo.setCurrentIndex(1)  # "balanced" default
        self._sensitivity_combo.setToolTip(
            "Controls how deeply the per-clade mini-DB samples haplotype diversity.\n"
            "Higher sensitivity = more diverse mt genomes per species + broader taxon scope.\n"
            "Mini-DB is only built when a BLAST DB path is provided above."
        )
        sens_row.addWidget(self._sensitivity_combo, 1)
        outer.addLayout(sens_row)

        # ── Threads ───────────────────────────────────────────────────────
        th_row = QHBoxLayout()
        th_row.addWidget(QLabel("Threads:"))
        self._threads_spin = QSpinBox()
        self._threads_spin.setRange(1, 64)
        # Mirror the "fillet deconvolve" CLI subcommand's own default (80% of
        # available CPUs, floor 4) rather than a flat guess, so the GUI and
        # CLI paths agree; falls back to 8 only if the CLI module is
        # unavailable for some reason.
        try:
            from ..cli import _DEFAULT_THREADS
            self._threads_spin.setValue(min(64, _DEFAULT_THREADS))
        except ImportError:
            self._threads_spin.setValue(8)
        th_row.addWidget(self._threads_spin)
        th_row.addStretch()
        outer.addLayout(th_row)

        # ── Progress bar + log ────────────────────────────────────────────
        self._progress = QProgressBar()
        self._progress.setRange(0, 0)  # indeterminate until running
        self._progress.setVisible(False)
        outer.addWidget(self._progress)

        from qtpy.QtWidgets import QPlainTextEdit
        self._log = QPlainTextEdit()
        self._log.setReadOnly(True)
        self._log.setMaximumBlockCount(2000)
        self._log.setStyleSheet(
            "background: #0d1117; color: #b0c4d0; "
            "font-family: Consolas, monospace; font-size: 8pt;"
        )
        self._log.setMinimumHeight(120)
        outer.addWidget(self._log, 1)

        # ── Buttons ───────────────────────────────────────────────────────
        btn_row = QHBoxLayout()
        self._run_btn = QPushButton("Run deconvolution")
        self._run_btn.setDefault(True)
        self._run_btn.clicked.connect(self._run)
        self._cancel_btn = QPushButton("Close")
        self._cancel_btn.clicked.connect(self._on_close)
        btn_row.addWidget(self._run_btn)
        btn_row.addStretch()
        btn_row.addWidget(self._cancel_btn)
        outer.addLayout(btn_row)

    def _set_all_checks(self, state) -> None:
        for i in range(self._clade_list.count()):
            self._clade_list.item(i).setCheckState(state)

    def _browse_dir(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "Select Fillet output directory",
                                             self._dir_edit.text())
        if d:
            self._dir_edit.setText(d)

    def _browse_db(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "Select LAST database directory",
                                             self._db_edit.text())
        if d:
            self._db_edit.setText(d)

    def _browse_query(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Select query reads", "",
            "Reads (*.fastq *.fastq.gz *.fq *.fq.gz *.fasta *.fa *.fasta.gz);;All files (*)"
        )
        if path:
            self._q_edit.setText(path)

    def _run(self) -> None:
        import sys
        from qtpy.QtCore import QProcess

        sample_dir = self._dir_edit.text().strip()
        if not sample_dir:
            self._log.appendPlainText("Error: no sample directory selected.")
            return

        # Build fillet deconvolve command
        cmd = [sys.executable, "-m", "fillet", "deconvolve",
               "--sample-dir", sample_dir]

        # Collect checked clades
        checked_taxids = []
        for i in range(self._clade_list.count()):
            item = self._clade_list.item(i)
            if item.checkState() == Qt.Checked:
                checked_taxids.append(item.data(Qt.UserRole))
        if checked_taxids:
            cmd += ["--clades"] + checked_taxids

        # Taxonomy: try to find nodes.dmp near the sample dir
        import os
        taxdir = os.environ.get("TAXDIR", "")
        nodes = os.path.join(taxdir, "nodes.dmp") if taxdir else ""
        names = os.path.join(taxdir, "names.dmp") if taxdir else ""
        if nodes and os.path.exists(nodes):
            cmd += ["--nodes", nodes, "--names", names]
        else:
            self._log.appendPlainText(
                "Warning: $TAXDIR not set or nodes.dmp not found. "
                "Deconvolution will use in-memory taxonomy from the viewer."
            )
            # Try to use taxonomy TSV if available
            import glob
            tax_tsvs = glob.glob(os.path.join(sample_dir, "*.taxonomy.tsv"))
            if tax_tsvs:
                cmd += ["--taxonomy-tsv", tax_tsvs[0]]
            else:
                self._log.appendPlainText(
                    "Error: no taxonomy found. Set $TAXDIR or ensure a *.taxonomy.tsv exists."
                )
                return

        db = self._db_edit.text().strip()
        query = self._q_edit.text().strip()
        if db:
            cmd += ["--db", db]
            cmd += ["--sensitivity", self._sensitivity_combo.currentData()]
        if query:
            cmd += ["--query", query]
        cmd += ["--threads", str(self._threads_spin.value())]

        self._log.clear()
        self._log.appendPlainText("Running: " + " ".join(cmd))
        self._log.appendPlainText("")

        self._run_btn.setEnabled(False)
        self._progress.setVisible(True)
        self._start_time = __import__("time").time()

        self._process = QProcess(self)
        self._process.setProcessChannelMode(QProcess.MergedChannels)
        self._process.readyRead.connect(self._on_output)
        self._process.finished.connect(self._on_finished)
        self._process.start(cmd[0], cmd[1:])

    def _on_output(self) -> None:
        data = self._process.readAll()
        text = bytes(data).decode("utf-8", errors="replace")
        for line in text.splitlines():
            self._log.appendPlainText(line)
        # Scroll to bottom
        sb = self._log.verticalScrollBar()
        sb.setValue(sb.maximum())

    def _on_finished(self, exit_code: int, exit_status) -> None:
        elapsed = __import__("time").time() - self._start_time
        self._progress.setVisible(False)
        self._run_btn.setEnabled(True)
        if exit_code == 0:
            self._log.appendPlainText(f"\nDone in {elapsed:.1f}s.")
            self.finished_ok.emit(self._sqlite_path)
        else:
            self._log.appendPlainText(f"\nFailed (exit code {exit_code}).")

    def _on_close(self) -> None:
        if self._process and self._process.state() != 0:
            self._process.kill()
        self.accept()

    def closeEvent(self, event) -> None:
        if self._process and self._process.state() != 0:
            self._process.kill()
        super().closeEvent(event)


class SettingsDialog(QDialog):
    """Persistent preferences dialog covering display, filter defaults, and paths."""

    def __init__(self, parent=None, settings: QSettings = None):
        super().__init__(parent)
        self.setWindowTitle("Fillet Settings")
        self.setMinimumWidth(520)
        self.setMinimumHeight(400)
        self._settings = settings or QSettings("TackleBox", "Fillet")
        self._build_ui()
        self._load_values()
        from .path_edit_guard import guard_path_edit      # path lines: no select-all / copy on focus, click, right-click
        for _le in self.findChildren(QLineEdit):
            guard_path_edit(_le)

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        layout.addWidget(tabs)

        # ── Tab: Defaults ──────────────────────────────────────────────────
        defaults_tab = QWidget()
        form = QFormLayout(defaults_tab)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)

        self._def_rank = QComboBox()
        self._def_rank.addItems(["all", "order", "family", "genus", "species"])
        form.addRow("Default rank filter:", self._def_rank)

        self._def_scale = QComboBox()
        self._def_scale.addItem("√ Sqrt (recommended)", "sqrt")
        self._def_scale.addItem("Linear", "linear")
        self._def_scale.addItem("Log", "log")
        form.addRow("Default node scale:", self._def_scale)

        self._def_layout = QComboBox()
        self._def_layout.addItem("Cladogram", "cladogram")
        self._def_layout.addItem("Dendrogram", "dendrogram")
        form.addRow("Default tree layout:", self._def_layout)

        self._def_node = QComboBox()
        self._def_node.addItem("Pie chart", "pie")
        self._def_node.addItem("Coxcomb", "coxcomb")
        self._def_node.addItem("Spider web", "spider")
        form.addRow("Default node display:", self._def_node)

        self._def_norm = QComboBox()
        self._def_norm.addItem("Hard reads", "reads")
        self._def_norm.addItem("RPM", "rpm")
        self._def_norm.addItem("Rel. abundance", "rel_abund")
        form.addRow("Default normalisation:", self._def_norm)

        self._def_color_by = QComboBox()
        self._def_color_by.addItem("Evidence tier (default)", "tier")
        self._def_color_by.addItem("Support", "support")
        self._def_color_by.addItem("Damage", "damage")
        self._def_color_by.addItem("Blank fraction", "blank")
        self._def_color_by.addItem("Posterior", "posterior")
        self._def_color_by.addItem("Sample (dominant)", "sample")
        form.addRow("Default node color:", self._def_color_by)

        self._def_label_mode = QComboBox()
        self._def_label_mode.addItem("Name + reads (default)", "name_reads")
        self._def_label_mode.addItem("Name only", "name")
        self._def_label_mode.addItem("Name + damage", "name_damage")
        self._def_label_mode.addItem("Name + tier", "name_tier")
        form.addRow("Default node labels:", self._def_label_mode)

        self._def_min_reads = QSpinBox()
        self._def_min_reads.setRange(0, 100000)
        self._def_min_reads.setSuffix(" reads")
        form.addRow("Default min reads:", self._def_min_reads)

        self._def_min_dmg = QDoubleSpinBox()
        self._def_min_dmg.setRange(0.0, 1.0)
        self._def_min_dmg.setSingleStep(0.05)
        self._def_min_dmg.setDecimals(2)
        form.addRow("Default min damage:", self._def_min_dmg)

        tabs.addTab(defaults_tab, "Defaults")

        # ── Tab: Display ───────────────────────────────────────────────────
        display_tab = QWidget()
        dform = QFormLayout(display_tab)
        dform.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)

        self._theme_combo = QComboBox()
        for theme_name in THEMES:
            self._theme_combo.addItem(theme_name, theme_name)
        dform.addRow("Colour theme:", self._theme_combo)

        self._tree_style_combo = QComboBox()
        for ts_name in _TREE_STYLES:
            self._tree_style_combo.addItem(ts_name, ts_name)
        self._tree_style_combo.setToolTip(
            "Background and text colour for the central tree panel only.\n"
            "'Auto' matches the main theme; the others let you mix — e.g. dark\n"
            "panels with a white tree, or light panels with a dark tree."
        )
        dform.addRow("Tree panel style:", self._tree_style_combo)

        self._ltr_check = QCheckBox("Tree grows left-to-right (root at left)")
        dform.addRow("", self._ltr_check)

        self._tips_default = QCheckBox("Enable hover tips by default")
        dform.addRow("", self._tips_default)


        tabs.addTab(display_tab, "Display")

        # ── Tab: Paths ─────────────────────────────────────────────────────
        paths_tab = QWidget()
        pform = QFormLayout(paths_tab)
        pform.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)

        self._ncbi_tax_path = QLineEdit()
        self._ncbi_tax_path.setPlaceholderText("e.g. /mnt/databases/NCBI_taxonomy/2025-01-01/")
        self._ncbi_tax_path.setToolTip(
            "Default path to NCBI taxonomy directory (used by --taxonomy-dir in run dialog)"
        )
        btn_tax = QPushButton("Browse…")
        btn_tax.setFixedWidth(80)
        btn_tax.clicked.connect(lambda: self._browse_dir(self._ncbi_tax_path))
        row_tax = QHBoxLayout()
        row_tax.addWidget(self._ncbi_tax_path)
        row_tax.addWidget(btn_tax)
        pform.addRow("Taxonomy dir:", row_tax)

        self._blast_db_path = QLineEdit()
        self._blast_db_path.setPlaceholderText("e.g. /mnt/databases/NCBI_NT/2025-01-01/nt")
        self._blast_db_path.setToolTip("Default BLAST database path (pre-filled in Run dialog)")
        btn_blast = QPushButton("Browse…")
        btn_blast.setFixedWidth(80)
        btn_blast.clicked.connect(lambda: self._browse_file(
            self._blast_db_path, "BLAST DB (*.nal *.nin);;All files (*)"
        ))
        row_blast = QHBoxLayout()
        row_blast.addWidget(self._blast_db_path)
        row_blast.addWidget(btn_blast)
        pform.addRow("BLAST database:", row_blast)

        self._default_outdir = QLineEdit()
        self._default_outdir.setPlaceholderText("Default output directory for new analyses")
        btn_out = QPushButton("Browse…")
        btn_out.setFixedWidth(80)
        btn_out.clicked.connect(lambda: self._browse_dir(self._default_outdir))
        row_out = QHBoxLayout()
        row_out.addWidget(self._default_outdir)
        row_out.addWidget(btn_out)
        pform.addRow("Default output dir:", row_out)

        tabs.addTab(paths_tab, "Paths")

        # ── Buttons ────────────────────────────────────────────────────────
        btns = QDialogButtonBox(
            QDialogButtonBox.Ok | QDialogButtonBox.Cancel | QDialogButtonBox.Apply
        )
        btns.accepted.connect(self._accept)
        btns.rejected.connect(self.reject)
        btns.button(QDialogButtonBox.Apply).clicked.connect(self._apply)
        layout.addWidget(btns)

    def _browse_dir(self, edit: QLineEdit) -> None:
        d = QFileDialog.getExistingDirectory(self, "Select directory", edit.text())
        if d:
            edit.setText(d)

    def _browse_file(self, edit: QLineEdit, filt: str) -> None:
        f, _ = QFileDialog.getOpenFileName(self, "Select file", edit.text(), filt)
        if f:
            edit.setText(f)

    def _load_values(self) -> None:
        s = self._settings
        self._def_rank.setCurrentText(s.value("defaults/rankFilter", "family"))
        idx = self._def_scale.findData(s.value("defaults/scaleMode", "sqrt"))
        if idx >= 0:
            self._def_scale.setCurrentIndex(idx)
        idx = self._def_layout.findData(s.value("defaults/layoutMode", "cladogram"))
        if idx >= 0:
            self._def_layout.setCurrentIndex(idx)
        idx = self._def_node.findData(s.value("defaults/nodeDisplay", "pie"))
        if idx >= 0:
            self._def_node.setCurrentIndex(idx)
        idx = self._def_norm.findData(s.value("defaults/normMode", "reads"))
        if idx >= 0:
            self._def_norm.setCurrentIndex(idx)
        idx = self._def_color_by.findData(s.value("defaults/colorBy", "tier"))
        if idx >= 0:
            self._def_color_by.setCurrentIndex(idx)
        idx = self._def_label_mode.findData(s.value("defaults/labelMode", "name_reads"))
        if idx >= 0:
            self._def_label_mode.setCurrentIndex(idx)
        self._def_min_reads.setValue(s.value("defaults/minReads", 0, type=int))
        self._def_min_dmg.setValue(s.value("defaults/minDamage", 0.0, type=float))
        theme_name = s.value("display/theme", DEFAULT_THEME)
        idx = self._theme_combo.findData(theme_name)
        if idx >= 0:
            self._theme_combo.setCurrentIndex(idx)
        ts = s.value("display/treeStyle", "Auto (match theme)")
        idx = self._tree_style_combo.findData(ts)
        if idx >= 0:
            self._tree_style_combo.setCurrentIndex(idx)
        self._ltr_check.setChecked(s.value("display/ltrLayout", True, type=bool))
        self._tips_default.setChecked(s.value("defaults/tipsEnabled", True, type=bool))
        self._ncbi_tax_path.setText(s.value("paths/ncbiTaxonomy", ""))
        self._blast_db_path.setText(s.value("paths/blastDb", ""))
        self._default_outdir.setText(s.value("paths/defaultOutdir", ""))

    def _apply(self) -> None:
        s = self._settings
        s.setValue("defaults/rankFilter", self._def_rank.currentText())
        s.setValue("defaults/scaleMode", self._def_scale.currentData())
        s.setValue("defaults/layoutMode", self._def_layout.currentData())
        s.setValue("defaults/nodeDisplay", self._def_node.currentData())
        s.setValue("defaults/normMode", self._def_norm.currentData())
        s.setValue("defaults/colorBy", self._def_color_by.currentData())
        s.setValue("defaults/labelMode", self._def_label_mode.currentData())
        s.setValue("defaults/minReads", self._def_min_reads.value())
        s.setValue("defaults/minDamage", self._def_min_dmg.value())
        s.setValue("defaults/tipsEnabled", self._tips_default.isChecked())
        s.setValue("display/theme", self._theme_combo.currentData())
        s.setValue("display/treeStyle", self._tree_style_combo.currentData())
        s.setValue("display/ltrLayout", self._ltr_check.isChecked())
        s.setValue("paths/ncbiTaxonomy", self._ncbi_tax_path.text())
        s.setValue("paths/blastDb", self._blast_db_path.text())
        s.setValue("paths/defaultOutdir", self._default_outdir.text())

    def _accept(self) -> None:
        self._apply()
        self.accept()


# ─── GUI log infrastructure ───────────────────────────────────────────────────

import logging as _logging
import html as _html
_gui_log = _logging.getLogger("fillet.gui.actions")

# Level → (label text, hex colour)
_LOG_COLOURS = {
    _logging.DEBUG:    ("DBG ",  "#5a7a9a"),
    _logging.INFO:     ("INFO",  "#d0dde8"),
    _logging.WARNING:  ("WARN",  "#c8a010"),
    _logging.ERROR:    ("ERR ",  "#e03838"),
    _logging.CRITICAL: ("CRIT",  "#ff4040"),
}


class _LogSignalEmitter(QObject):
    """Thread-safe bridge: logging handler emits a Qt signal to update GUI safely."""
    new_html        = Signal(str)   # carries a pre-formatted HTML fragment
    level_changed   = Signal(int)   # emitted when user changes the display level


class _GuiLogHandler(_logging.Handler):
    """Routes fillet.* log records to the terminal log window as coloured HTML."""

    def __init__(self, emitter: "_LogSignalEmitter"):
        super().__init__()
        self._emitter = emitter

    def emit(self, record: _logging.LogRecord) -> None:
        try:
            import datetime as _dt
            ts = _dt.datetime.fromtimestamp(record.created).strftime("%H:%M:%S")
            label, colour = _LOG_COLOURS.get(record.levelno, ("INFO", "#d0dde8"))
            msg_safe = _html.escape(record.getMessage())
            bold_open  = "<b>" if record.levelno >= _logging.WARNING else ""
            bold_close = "</b>" if record.levelno >= _logging.WARNING else ""
            html = (
                f'<span style="color:#3d5a6a;">{ts}</span> '
                f'<span style="color:{colour};">{bold_open}[{label}]{bold_close}</span> '
                f'<span style="color:{colour};">{bold_open}{msg_safe}{bold_close}</span>'
            )
            self._emitter.new_html.emit(html)
        except Exception:
            self.handleError(record)


class _TerminalLogWindow(QWidget):
    """Standalone terminal-log window — opens alongside main GUI at startup.

    Normal users see INFO+ (user-facing actions, DB events, warnings/errors).
    Beta testers can switch to DEBUG mode to see internal worker messages.
    """

    # palette
    _C_BG      = "#0d1117"
    _C_BANNER  = "#4fc3f7"
    _C_DIVIDER = "#1e3048"
    _C_SUBTEXT = "#3d5a6a"

    # Emitted when the user changes the display log level so the handler updates
    level_changed = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent, Qt.Window)
        self.setWindowTitle("Fillet – Activity Log")
        self.setMinimumSize(500, 300)
        self.resize(900, 440)
        self._placed_once = False

        from qtpy.QtWidgets import QTextEdit, QComboBox as _QCB
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Header bar
        hdr = QHBoxLayout()
        self._path_label = QLabel("Session log → ~/.fillet/logs/")
        self._path_label.setStyleSheet(f"color:{self._C_SUBTEXT}; font-size:8pt;")
        hdr.addWidget(self._path_label)
        hdr.addStretch()

        # Log-level selector — INFO for normal users, DEBUG for beta testing
        self._level_lbl = QLabel("Level:")
        self._level_lbl.setStyleSheet(f"color:{self._C_SUBTEXT}; font-size:8pt;")
        hdr.addWidget(self._level_lbl)
        self._level_combo = _QCB()
        self._level_combo.addItem("INFO  (normal)", _logging.INFO)
        self._level_combo.addItem("DEBUG (beta testing)", _logging.DEBUG)
        self._level_combo.setFixedHeight(22)
        self._level_combo.setToolTip(
            "INFO: shows user-facing events — database loads, filter changes, warnings, errors.\n"
            "DEBUG: shows all internal messages including worker details (for beta testing / bug hunting)."
        )
        self._level_combo.currentIndexChanged.connect(self._on_level_changed)
        hdr.addWidget(self._level_combo)

        self._debug_badge = QLabel("  DEBUG MODE  ")
        self._debug_badge.setStyleSheet(
            "background:#1a3020; color:#40c860; font-size:8pt; font-weight:bold;"
            "border:1px solid #40c860; border-radius:3px; padding:1px 4px;"
        )
        self._debug_badge.setVisible(False)
        hdr.addWidget(self._debug_badge)

        btn_open = QPushButton("Open Log Folder")
        btn_open.setFixedHeight(22)
        btn_open.setToolTip("Open ~/.fillet/logs/ in the file manager")
        btn_open.clicked.connect(self._open_log_folder)
        hdr.addWidget(btn_open)
        btn_copy = QPushButton("Copy All")
        btn_copy.setFixedHeight(22)
        btn_copy.clicked.connect(self._copy_all)
        hdr.addWidget(btn_copy)
        btn_clear = QPushButton("Clear")
        btn_clear.setFixedHeight(22)
        btn_clear.clicked.connect(self._clear)
        hdr.addWidget(btn_clear)
        layout.addLayout(hdr)

        self._text = QTextEdit()
        self._text.setReadOnly(True)
        self._text.setTextInteractionFlags(
            Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard
        )
        self._text.setFont(QFont("Consolas", 8))
        self._text.setStyleSheet(
            f"background:{self._C_BG}; color:#d0dde8; border:none;"
        )
        self._text.document().setMaximumBlockCount(8000)
        layout.addWidget(self._text)

    # ── public API ─────────────────────────────────────────────────────────────

    def show_startup_banner(self, version: str, log_path: str) -> None:
        """Emit the startup banner. Called once from app.py after window creation."""
        import datetime as _dt
        import os as _os
        import sys
        import platform
        try:
            from qtpy import QT_VERSION
            qt_ver = QT_VERSION
        except Exception:
            qt_ver = "?"
        ts = _dt.datetime.now().strftime("%Y-%m-%d  %H:%M:%S")
        short_log = log_path.replace(str(Path.home()), "~")
        self._path_label.setText(f"Session log → {short_log}")
        crash_dir = Path.home() / ".fillet" / "crashes"
        try:
            _crashes = sorted(crash_dir.glob("crash_*.txt"), key=lambda p: p.stat().st_mtime)
            crash_note = f"  ({len(_crashes)} crash report(s) in ~/.fillet/crashes/)" if _crashes else ""
        except Exception:
            crash_note = ""
        pid = _os.getpid()

        lines = [
            self._divider(),
            f'<span style="color:{self._C_BANNER};font-size:10pt;"><b>  Fillet  v{_html.escape(version)}</b></span>'
            f'<span style="color:#7890a0;"> — aDNA Metagenomics Classifier &amp; Browser</span>',
            self._kv("  Session ", ts),
            self._kv("  Log     ", short_log),
            self._kv("  PID     ", str(pid)),
            self._kv("  Python  ", sys.version.split()[0]),
            self._kv("  Qt      ", qt_ver),
            self._kv("  Platform", platform.platform()),
            self._divider(),
            self._info_html(
                "GUI ready — File → Open to load a database",
                extra_html=(
                    f'  <span style="color:#c8a010;">{_html.escape(crash_note)}</span>'
                    if crash_note else ""
                ),
            ),
            self._info_html(
                f"If this window ever freezes and won't close (Ctrl+C / close button "
                f"unresponsive), from another terminal run:  kill {pid}"
                f"   (or: pkill -f 'fillet gui')"
            ),
        ]
        for h in lines:
            self._text.append(h)

    def append_html(self, html: str) -> None:
        """Append a pre-formatted HTML fragment and auto-scroll."""
        self._text.append(html)
        sb = self._text.verticalScrollBar()
        sb.setValue(sb.maximum())

    def append(self, msg: str) -> None:
        """Plain-text fallback (used by legacy callers)."""
        safe = _html.escape(str(msg))
        colour = "#e03838" if ("ERROR" in msg or "CRITICAL" in msg) else "#d0dde8"
        self.append_html(f'<span style="color:{colour};">{safe}</span>')
        if "ERROR" in msg or "CRITICAL" in msg:
            self.show()
            self.raise_()

    def log_db_opened(self, path: str, meta: dict, samples: list,
                      n_reads: int, n_taxa: int, n_dark: int) -> None:
        """Emit a formatted database-loaded summary block."""
        import os
        size_mb = os.path.getsize(path) / 1_048_576
        size_str = f"{size_mb:.1f} MB" if size_mb < 1024 else f"{size_mb/1024:.2f} GB"
        short_path = str(path).replace(str(Path.home()), "~")
        tax_date = meta.get("nodes_dmp_date") or meta.get("taxonomy_date") or "unknown"
        # The writer never stored flat "fillet_version"/"created" keys -- the
        # real values live under "versions_json" (a JSON blob keyed by tool
        # name) and "created_at" respectively, so reading the wrong key names
        # here always fell back to "?" regardless of the file's real metadata.
        fillet_ver = "?"
        try:
            fillet_ver = json.loads(meta.get("versions_json") or "{}").get("fillet", {}).get("version") or "?"
        except (TypeError, ValueError, AttributeError):
            pass
        created = meta.get("created_at") or meta.get("created") or "?"

        sample_preview = ", ".join(samples[:5])
        if len(samples) > 5:
            sample_preview += f" … +{len(samples)-5} more"

        lines = [
            self._divider(),
            self._banner_html(f"  Database loaded: {Path(path).name}"),
            self._kv("  File    ", f"{Path(path).name}  ({size_str})"),
            self._kv("  Path    ", short_path),
            self._kv("  Samples ", f"{len(samples)}  — {sample_preview}"),
            self._kv("  Reads   ", f"{n_reads:,}"),
            self._kv("  Taxa    ", f"{n_taxa:,} classified"),
            self._kv("  Dark    ", f"{n_dark} dark taxa" if n_dark else "none"),
            self._kv("  Taxonomy", tax_date),
            self._kv("  Built by", f"Fillet {fillet_ver}"),
            self._kv("  Created ", created),
            self._divider(),
        ]
        for h in lines:
            self._text.append(h)
        sb = self._text.verticalScrollBar()
        sb.setValue(sb.maximum())

    def showEvent(self, e) -> None:       # noqa: N802
        """First show: put the log window deliberately in the lower-left corner of the primary monitor (not over the
        splash / main-window centre).  Later shows keep wherever the user moved it."""
        if not self._placed_once:
            self._placed_once = True
            try:
                from . import placement as _placement
                _placement.place_log_window(self)
            except Exception:       # noqa: BLE001 - placement must never break the window
                pass
        super().showEvent(e)

    def force_close(self) -> None:
        """Actually destroy the window (called when main window closes)."""
        self._force_closing = True
        self.close()

    def closeEvent(self, event) -> None:
        if getattr(self, "_force_closing", False):
            event.accept()
        else:
            event.ignore()
            self.hide()

    # ── helpers ────────────────────────────────────────────────────────────────

    def _copy_all(self) -> None:
        from qtpy.QtWidgets import QApplication as _QApp
        _QApp.clipboard().setText(self._text.toPlainText())

    def _clear(self) -> None:
        self._text.clear()

    def _on_level_changed(self, _idx: int) -> None:
        level = self._level_combo.currentData()
        is_debug = (level == _logging.DEBUG)
        self._debug_badge.setVisible(is_debug)
        self.level_changed.emit(level)

    def _open_log_folder(self) -> None:
        import subprocess as _sp
        log_dir = str(Path.home() / ".fillet" / "logs")
        try:
            _sp.Popen(["xdg-open", log_dir])
        except Exception:
            pass

    def _divider(self) -> str:
        return f'<span style="color:{self._C_DIVIDER};">{"─" * 72}</span>'

    def _banner_html(self, text: str) -> str:
        return f'<span style="color:{self._C_BANNER};"><b>{_html.escape(text)}</b></span>'

    def _info_html(self, text: str, extra_html: str = "") -> str:
        """extra_html is appended AFTER escaping `text` -- pass pre-built HTML
        fragments (e.g. a colored span) here rather than concatenating raw
        HTML into `text` itself, which would get escaped into literal tags."""
        return (
            f'<span style="color:#3d5a6a;">[INFO]</span> '
            f'<span style="color:#d0dde8;">{_html.escape(text)}</span>{extra_html}'
        )

    @staticmethod
    def _kv(key: str, value: str) -> str:
        return (
            f'<span style="color:#3d7090;">{_html.escape(key)}:</span>'
            f'<span style="color:#d0dde8;">  {_html.escape(str(value))}</span>'
        )


# ─── Tree display options floating panel ──────────────────────────────────────

class _TreeOptionsPanel(QFrame):
    """Floating options panel for tree display settings — opens from the Display button."""

    def __init__(self, main_window, parent=None):
        super().__init__(parent, Qt.Popup | Qt.FramelessWindowHint)
        self._mw = main_window
        self.setFrameStyle(QFrame.Box | QFrame.Raised)
        self.setLineWidth(1)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(8, 8, 8, 8)
        outer.setSpacing(6)

        title = QLabel("Tree Display Options")
        title.setStyleSheet("font-weight: bold; font-size: 9pt;")
        outer.addWidget(title)

        form = QFormLayout()
        form.setLabelAlignment(Qt.AlignRight)
        form.setSpacing(4)

        self._layout_combo = QComboBox()
        self._layout_combo.addItem("Cladogram", "cladogram")
        self._layout_combo.addItem("Dendrogram", "dendrogram")
        self._layout_combo.setFixedHeight(26)
        self._layout_combo.setToolTip(
            "Cladogram: equal branch lengths (topology only).\n"
            "Dendrogram: branch lengths proportional to depth."
        )
        form.addRow(explainer_label("Layout:", "display.layout_shape"), self._layout_combo)   # W41a

        self._shape_combo = QComboBox()
        self._shape_combo.addItem("Pie", "pie")
        self._shape_combo.addItem("Coxcomb", "coxcomb")
        self._shape_combo.addItem("Spider web", "spider")
        self._shape_combo.setFixedHeight(26)
        self._shape_combo.setToolTip(
            "Pie: node area scales with reads; each sample is a pie sector.\n"
            "Coxcomb: polar bar chart; each sample bar's length scales with reads.\n"
            "Spider web: a small radar of the seven RELIC spokes (Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity), ringed by C and A and coloured by evidence tier."
        )
        form.addRow(explainer_label("Node shape:", "display.layout_shape"), self._shape_combo)

        self._color_combo = QComboBox()
        self._color_combo.addItem("Evidence tier", "tier")
        self._color_combo.addItem("Support", "support")
        self._color_combo.addItem("Damage", "damage")
        self._color_combo.addItem("Blank frac", "blank")
        self._color_combo.addItem("Posterior", "posterior")
        self._color_combo.addItem("Sample (dominant)", "sample")
        self._color_combo.addItem(SIM_LABEL_PIE, "simulation")
        self._color_combo.addItem(SIM_LABEL_FLAT, "simulation_flat")
        for _k, _tip in (("simulation", SIM_TIP_PIE), ("simulation_flat", SIM_TIP_FLAT)):
            self._color_combo.setItemData(self._color_combo.findData(_k), _tip, Qt.ToolTipRole)
        self._color_combo.setFixedHeight(26)
        self._color_combo.setToolTip(
            "What metric drives node colour:\n"
            "Support: green=high reads, red=few.\n"
            "Damage: the Damage spoke itself (95% lower-bound terminal C->T / G->A excess over background), same\n  five zone colours as the spider chart; grey = damage not assessable.\n"
            "Evidence tier: colour by evidence tier 1–6 (1 strongest, 6 flagged; a yes/no tally of evidence lines; not the A score).\n"
            "Blank frac: red when contamination fraction is high.\n"
            "Posterior: confidence of assignment (green=high).\n"
            "Sample (dominant): colour each node by the sample that\n"
            "  contributes the most reads to it.\n"
            "Simulation truth (pie per node): --simulation ground-truth grading of the simulated\n"
            "  reads CALLED AT each node (green=correct, lime=near-correct,\n"
            "  orange/red=false positive). A node whose called reads have mixed\n"
            "  outcomes is drawn as a pie of the proportions.\n"
            "Simulation truth (dominant outcome): same grading, but always one flat colour\n"
            "  (the dominant outcome) -- no pies. Only meaningful for a run scored\n"
            "  with --simulation or 'fillet score-simulation' -- otherwise every\n"
            "  node shows the neutral border colour (no simulation data)."
        )
        form.addRow(explainer_label("Color by:", "tree.color_by"), self._color_combo)

        self._labels_combo = QComboBox()
        self._labels_combo.addItem("Name + reads", "name_reads")
        self._labels_combo.addItem("Name only", "name")
        self._labels_combo.addItem("Name + damage", "name_damage")
        self._labels_combo.addItem("Name + tier", "name_tier")
        self._labels_combo.setFixedHeight(26)
        self._labels_combo.setToolTip(
            "Text shown next to each tree node label."
        )
        form.addRow(explainer_label("Labels:", "display.labels"), self._labels_combo)

        self._norm_combo = QComboBox()
        self._norm_combo.addItem("Reads", "reads")
        self._norm_combo.addItem("RPM", "rpm")
        self._norm_combo.addItem("Rel. abund.", "rel_abund")
        self._norm_combo.setFixedHeight(26)
        self._norm_combo.setToolTip(
            "What read-count metric controls node size:\n"
            "Reads: raw hard-read counts.\n"
            "RPM: reads-per-million (depth-normalised).\n"
            "Rel. abund.: fraction of total assigned reads."
        )
        form.addRow(explainer_label("Norm:", "display.count_norm"), self._norm_combo)

        self._scale_combo = QComboBox()
        self._scale_combo.addItem("√ Sqrt", "sqrt")
        self._scale_combo.addItem("Linear", "linear")
        self._scale_combo.addItem("Log", "log")
        self._scale_combo.setFixedHeight(26)
        self._scale_combo.setToolTip(
            "How read counts map to node radius:\n"
            "Sqrt: √(reads) — balanced for typical aDNA data.\n"
            "Linear: direct proportional — emphasises dominant taxa.\n"
            "Log: log(reads) — equalises very large differences."
        )
        form.addRow(explainer_label("Node scale:", "display.count_norm"), self._scale_combo)

        self._branches_check = QCheckBox("Rounded branches")
        self._branches_check.setToolTip(
            "Draw branch corners as gentle curves rather than right angles."
        )
        form.addRow("", self._branches_check)

        self._count_combo = QComboBox()
        self._count_combo.addItem("Cumulative (summed)", "cumulative")
        self._count_combo.addItem("Direct (classified)", "direct")
        self._count_combo.addItem("Both", "both")
        self._count_combo.setFixedHeight(26)
        self._count_combo.setToolTip(
            "Which read count appears on each node label and controls node size:\n"
            "Cumulative (summed): reads at this node + all descendants.\n"
            "Direct (classified): only reads assigned directly to this taxon;\n"
            "  node size scales with direct reads (ancestor nodes become smallest).\n"
            "Both: label shows '<direct> / <cumulative>'; size uses cumulative."
        )
        form.addRow(explainer_label("Count:", "display.count_norm"), self._count_combo)

        self._label_filter_combo = QComboBox()
        self._label_filter_combo.addItem("Direct reads + standard ranks", "direct_major")
        self._label_filter_combo.addItem("Only nodes with direct reads", "direct")
        self._label_filter_combo.addItem("All nodes", "all")
        self._label_filter_combo.setFixedHeight(26)
        self._label_filter_combo.setToolTip(
            "Which nodes display a visible name label:\n"
            "Direct reads + standard ranks: label taxa with reads assigned directly,\n"
            "  plus genus/family/order/class/phylum/domain nodes as orientation anchors.\n"
            "Only nodes with direct reads: label only taxa with reads classified to them.\n"
            "All nodes: label every visible node (can be dense on large trees)."
        )
        form.addRow("Label filter:", self._label_filter_combo)

        outer.addLayout(form)

        # ── Badges (the badges around each node: tier symbol, your review, ecological context, read caveats) ──────
        from .. import badges as _bd
        bsep = QFrame()
        bsep.setFrameShape(QFrame.HLine)
        bsep.setStyleSheet("color: #3a4a5a;")
        outer.addWidget(bsep)
        badge_lbl = QLabel("Node badges")
        badge_lbl.setStyleSheet("font-weight: bold; font-size: 9pt;")
        outer.addWidget(badge_lbl)
        bform = QFormLayout()
        bform.setLabelAlignment(Qt.AlignRight)
        bform.setSpacing(4)

        fam_row = QHBoxLayout()
        fam_row.setSpacing(6)
        self._badge_checks: Dict[str, QCheckBox] = {}
        for fam, text in (("tier", "Tier"), ("review", "Review"), ("context", "Context"), ("caveat", "Caveats")):
            cb = QCheckBox(text)
            cb.setChecked(True)
            cb.setToolTip({
                "tier": "Evidence-tier symbol (hexagon ... X). The primary badge: on every node with reads.",
                "review": "Your own right-click review marks (reviewed, uncertain, rejected, contaminant).",
                "context": "Ecological context: on the regional species list, fossil record, or flagged as implausible here.",
                "caveat": "Read caveats: conflicted cross-clade reads and deconvolved nodes.",
            }[fam])
            self._badge_checks[fam] = cb
            fam_row.addWidget(cb)
        fam_row.addStretch()
        bform.addRow(explainer_label("Show:", "tree.badges"), fam_row)

        size_row = QHBoxLayout()
        self._badge_size_slider = QSlider(Qt.Horizontal)
        self._badge_size_slider.setRange(_bd.SIZE_MIN, _bd.SIZE_MAX)
        self._badge_size_slider.setValue(_bd.DEFAULT_SIZE)
        self._badge_size_slider.setToolTip(
            "Badge size in screen pixels. Badges keep this size at every zoom level and for every node size."
        )
        self._badge_size_lbl = QLabel(f"{_bd.DEFAULT_SIZE} px")
        self._badge_size_lbl.setMinimumWidth(34)
        size_row.addWidget(self._badge_size_slider)
        size_row.addWidget(self._badge_size_lbl)
        bform.addRow("Badge size:", size_row)

        self._badge_detail_combo = QComboBox()
        for key, label in _bd.DETAIL_MODES:
            self._badge_detail_combo.addItem(label, key)
        self._badge_detail_combo.setFixedHeight(26)
        self._badge_detail_combo.setToolTip(
            "Auto: zoomed out you see the tier symbol and warnings only; zoom in, hover or select a node for the full strip.\n"
            "Always all: every badge of the chosen families at every zoom.\n"
            "Warnings only: tier symbol plus rejected/contaminant marks, flagged context and read caveats.\n"
            "Hidden: no badges at all (clean figure export)."
        )
        bform.addRow("Detail:", self._badge_detail_combo)

        int_row = QHBoxLayout()
        self._badge_intensity_slider = QSlider(Qt.Horizontal)
        self._badge_intensity_slider.setRange(_bd.INTENSITY_MIN, _bd.INTENSITY_MAX)
        self._badge_intensity_slider.setValue(_bd.DEFAULT_INTENSITY)
        self._badge_intensity_slider.setToolTip("Badge colour intensity (opacity). Lower it to let the tree show through.")
        self._badge_intensity_lbl = QLabel(f"{_bd.DEFAULT_INTENSITY}%")
        self._badge_intensity_lbl.setMinimumWidth(34)
        int_row.addWidget(self._badge_intensity_slider)
        int_row.addWidget(self._badge_intensity_lbl)
        bform.addRow("Colour intensity:", int_row)
        outer.addLayout(bform)

        sep = QFrame()
        sep.setFrameShape(QFrame.HLine)
        sep.setStyleSheet("color: #3a4a5a;")
        outer.addWidget(sep)

        filter_lbl = QLabel("Filters")
        filter_lbl.setStyleSheet("font-weight: bold; font-size: 9pt;")
        outer.addWidget(filter_lbl)

        flt = QFormLayout()
        flt.setLabelAlignment(Qt.AlignRight)
        flt.setSpacing(4)

        self._min_reads_spin = QSpinBox()
        self._min_reads_spin.setRange(0, 100000)
        self._min_reads_spin.setValue(0)
        self._min_reads_spin.setFixedHeight(26)
        self._min_reads_spin.setToolTip(
            "Hide tree nodes with fewer hard reads than this threshold."
        )
        flt.addRow("Min reads:", self._min_reads_spin)

        self._min_damage_spin = QDoubleSpinBox()
        self._min_damage_spin.setRange(0.0, 1.0)
        self._min_damage_spin.setSingleStep(0.05)
        self._min_damage_spin.setDecimals(2)
        self._min_damage_spin.setValue(0.0)
        self._min_damage_spin.setFixedHeight(26)
        self._min_damage_spin.setToolTip(
            "Hide nodes whose mean per-read damage score (a fraction: 0.05 = 5%) is below this.\n"
            "There is no universal cut-off for ancient DNA: under whole-read alignment most taxa of a damaged "
            "library sit at 0.05-0.13 and a divergent modern taxon can reach 0.03, so judge damage against "
            "the library (Damage spoke), not against this number."
        )
        flt.addRow("Min damage:", self._min_damage_spin)

        outer.addLayout(flt)

        # Wire signals
        self._layout_combo.currentIndexChanged.connect(self._on_layout)
        self._shape_combo.currentIndexChanged.connect(self._on_shape)
        self._color_combo.currentIndexChanged.connect(self._on_color)
        self._labels_combo.currentIndexChanged.connect(self._on_labels)
        self._norm_combo.currentIndexChanged.connect(self._on_norm)
        self._scale_combo.currentIndexChanged.connect(self._on_scale)
        self._branches_check.toggled.connect(self._on_branches)
        self._count_combo.currentIndexChanged.connect(self._on_count_display)
        self._label_filter_combo.currentIndexChanged.connect(self._on_label_filter)
        self._min_reads_spin.valueChanged.connect(self._on_min_reads)
        self._min_damage_spin.valueChanged.connect(self._on_min_damage)
        for cb in self._badge_checks.values():
            cb.toggled.connect(self._on_badges)
        self._badge_size_slider.valueChanged.connect(self._on_badges)
        self._badge_detail_combo.currentIndexChanged.connect(self._on_badges)
        self._badge_intensity_slider.valueChanged.connect(self._on_badges)

    # --- badge settings (Display > Node badges) ---
    def badge_state(self):
        """(families on, size px, detail key, intensity %) as currently shown in the controls."""
        fams = frozenset(f for f, cb in self._badge_checks.items() if cb.isChecked())
        return (fams, int(self._badge_size_slider.value()), self._badge_detail_combo.currentData(),
                int(self._badge_intensity_slider.value()))

    def set_badge_state(self, families, size, detail, intensity) -> None:
        """Set the controls WITHOUT emitting change signals (used when loading saved settings)."""
        widgets = list(self._badge_checks.values()) + [self._badge_size_slider, self._badge_detail_combo,
                                                        self._badge_intensity_slider]
        for w in widgets:
            w.blockSignals(True)
        for f, cb in self._badge_checks.items():
            cb.setChecked(f in families)
        self._badge_size_slider.setValue(int(size))
        idx = self._badge_detail_combo.findData(detail)
        self._badge_detail_combo.setCurrentIndex(idx if idx >= 0 else 0)
        self._badge_intensity_slider.setValue(int(intensity))
        for w in widgets:
            w.blockSignals(False)
        self._badge_size_lbl.setText(f"{int(size)} px")
        self._badge_intensity_lbl.setText(f"{int(intensity)}%")

    def _on_badges(self, *_args):
        self._badge_size_lbl.setText(f"{self._badge_size_slider.value()} px")
        self._badge_intensity_lbl.setText(f"{self._badge_intensity_slider.value()}%")
        self._mw._on_badge_settings_changed()

    # --- signal handlers call into main window ---
    def _on_layout(self):
        self._mw._on_layout_mode_changed()

    def _on_shape(self):
        self._mw._on_node_display_changed()

    def _on_color(self):
        self._mw._on_color_by_changed()

    def _on_labels(self):
        self._mw._on_label_mode_changed()

    def _on_norm(self):
        self._mw._on_norm_changed()

    def _on_scale(self):
        self._mw._on_scale_mode_changed()

    def _on_branches(self, checked: bool):
        self._mw._on_branch_style_changed(checked)

    def _on_count_display(self):
        self._mw._on_count_display_changed(self._count_combo.currentData())

    def _on_label_filter(self):
        self._mw._on_label_visibility_changed(self._label_filter_combo.currentData())

    def _on_min_reads(self, v: int):
        self._mw._on_min_reads_changed(v)

    def _on_min_damage(self, v: float):
        self._mw._on_min_damage_changed(v)

    def show_near(self, btn) -> None:
        """Position and show the panel below the given button."""
        gp = btn.mapToGlobal(QPoint(0, btn.height()))
        self.move(gp)
        self.show()
        self.raise_()

    def mouseReleaseEvent(self, event) -> None:
        # Close when clicking outside (Popup flag handles this but just in case)
        super().mouseReleaseEvent(event)


class _ComparePanel(QFrame):
    """Floating comparison panel."""

    def __init__(self, main_window, parent=None):
        super().__init__(parent, Qt.Popup | Qt.FramelessWindowHint)
        self._mw = main_window
        self.setFrameStyle(QFrame.Box | QFrame.Raised)
        self.setLineWidth(1)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(8, 8, 8, 8)
        outer.setSpacing(6)

        title = QLabel("Sample Comparison")
        title.setStyleSheet("font-weight: bold; font-size: 9pt;")
        outer.addWidget(title)

        row = QHBoxLayout()
        self._cmp_a_combo = QComboBox()
        self._cmp_a_combo.setFixedHeight(26)
        self._cmp_a_combo.setMinimumWidth(130)
        self._cmp_a_combo.setToolTip("Sample A (blue nodes)")
        row.addWidget(self._cmp_a_combo)
        row.addWidget(QLabel(" vs "))
        self._cmp_b_combo = QComboBox()
        self._cmp_b_combo.setFixedHeight(26)
        self._cmp_b_combo.setMinimumWidth(130)
        self._cmp_b_combo.setToolTip("Sample B (orange nodes)")
        row.addWidget(self._cmp_b_combo)
        outer.addLayout(row)

        self._cmp_btn = QPushButton("Enable comparison overlay")
        self._cmp_btn.setCheckable(True)
        self._cmp_btn.setFixedHeight(28)
        self._cmp_btn.setToolTip(
            "Blue = more reads in A, Orange = more reads in B, Grey = roughly equal"
        )
        self._cmp_btn.clicked.connect(self._mw._on_comparison_toggled)
        outer.addWidget(self._cmp_btn)

        self._cmp_a_combo.currentIndexChanged.connect(self._mw._on_comparison_changed)
        self._cmp_b_combo.currentIndexChanged.connect(self._mw._on_comparison_changed)

    def show_near(self, btn) -> None:
        gp = btn.mapToGlobal(QPoint(0, btn.height()))
        self.move(gp)
        self.show()
        self.raise_()


# ─── Background DB loader ─────────────────────────────────────────────────────

class _DbLoadWorker(QThread):
    """Loads ViewerDB data off the UI thread to prevent UI freeze during open."""
    done     = Signal(object, object, object)   # (db, meta_dict, payload_dict)
    error    = Signal(str)
    progress = Signal(int, int)                 # (current, total) for status bar

    def __init__(self, path: str) -> None:
        super().__init__()
        self._path = path

    def run(self) -> None:
        try:
            from ..viewer_sqlite import ViewerDB
            self.progress.emit(5, 100)
            db = ViewerDB(self._path)
            self.progress.emit(15, 100)
            meta = db.meta()
            self.progress.emit(25, 100)
            # payload() is the heaviest call — does all taxa + summary queries + tree build.
            # Passes a callback so the progress bar advances during slow NFS reads.
            payload = db.payload(progress_fn=lambda v, t: self.progress.emit(v, t))
            self.progress.emit(95, 100)
            self.done.emit(db, meta, payload)
        except Exception as exc:
            self.error.emit(str(exc))


class _MergeWorker(QThread):
    """Merges SQLite databases off the UI thread and returns the loaded payload."""
    done  = Signal(object, object, object, str)  # (db, meta, payload, tmp_path)
    error = Signal(str)

    def __init__(self, sources: list, new_path: str, tmp_path: str) -> None:
        super().__init__()
        self._sources = sources
        self._new_path = new_path
        self._tmp_path = tmp_path

    def run(self) -> None:
        try:
            from ..viewer_sqlite import merge_viewer_dbs, ViewerDB
            merge_viewer_dbs(self._sources + [self._new_path], self._tmp_path)
            merged_db = ViewerDB(self._tmp_path)
            merged_meta = merged_db.meta()
            payload = merged_db.payload()
            self.done.emit(merged_db, merged_meta, payload, self._tmp_path)
        except Exception as exc:
            import traceback as _tb
            self.error.emit(f"{exc}\n{_tb.format_exc()}")


# ─── Multi-node overlay strip ─────────────────────────────────────────────────

class _NodeChip(QWidget):
    """A single chip in the overlay strip: color swatch + name checkbox + remove button."""
    toggled           = Signal()
    color_requested   = Signal(str, str)   # taxid, current_hex
    remove_requested  = Signal(str)        # taxid

    def __init__(self, taxid: str, name: str, hex_color: str, parent=None):
        super().__init__(parent)
        self._taxid = taxid
        self._hex_color = hex_color

        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(3)
        self.setFixedHeight(24)

        self._swatch = QPushButton()
        self._swatch.setFixedSize(14, 14)
        self._update_swatch()
        self._swatch.setToolTip("Click to change node color")
        self._swatch.clicked.connect(lambda: self.color_requested.emit(self._taxid, self._hex_color))
        lay.addWidget(self._swatch)

        from qtpy.QtWidgets import QCheckBox
        self._cb = QCheckBox(name[:20] + ("…" if len(name) > 20 else ""))
        self._cb.setChecked(True)
        self._cb.setToolTip(f"Toggle {name} in overlay plots")
        self._cb.setStyleSheet(
            "QCheckBox { color: #c8d8e8; font-size: 8pt; background: transparent; }"
            "QCheckBox::indicator { width: 12px; height: 12px; }"
        )
        self._cb.toggled.connect(lambda _: self.toggled.emit())
        lay.addWidget(self._cb)

        rm = QPushButton("×")
        rm.setFixedSize(14, 14)
        rm.setToolTip(f"Remove {name} from overlay")
        rm.setStyleSheet(
            "QPushButton { color: #6a8a9a; background: transparent; border: none; font-size: 9pt; }"
            "QPushButton:hover { color: #e05050; }"
        )
        rm.clicked.connect(lambda: self.remove_requested.emit(self._taxid))
        lay.addWidget(rm)

        self.setStyleSheet(
            "background: #202e40; border: 1px solid #2c3a4a; border-radius: 4px;"
        )

    def _update_swatch(self) -> None:
        self._swatch.setStyleSheet(
            f"QPushButton {{ background: {self._hex_color}; border: 1px solid rgba(255,255,255,0.15); border-radius: 2px; }}"
            "QPushButton:hover { border: 1px solid rgba(255,255,255,0.4); }"
        )

    def is_active(self) -> bool:
        return self._cb.isChecked()

    def set_color(self, hex_color: str) -> None:
        self._hex_color = hex_color
        self._update_swatch()


class _OverlayStrip(QWidget):
    """Scrollable strip of node chips shown below the inspector bar in multi-node mode."""
    visibility_changed = Signal(list)   # list of currently active taxids
    color_changed      = Signal(str, str)   # taxid, new_hex_color

    def __init__(self, parent=None):
        super().__init__(parent)
        self._chips: dict = {}
        vlay = QVBoxLayout(self)
        vlay.setContentsMargins(0, 0, 0, 0)
        vlay.setSpacing(0)

        bar = QFrame()
        bar.setFixedHeight(32)
        bar.setStyleSheet(
            "QFrame { background: #1a2535; border-top: 1px solid #2c3a4a; }"
        )
        hlay = QHBoxLayout(bar)
        hlay.setContentsMargins(8, 0, 8, 0)
        hlay.setSpacing(4)

        lbl = QLabel("Overlay:")
        lbl.setStyleSheet("color: #4a6a8a; font-size: 7pt; font-weight: bold; background: transparent;")
        hlay.addWidget(lbl)

        self._scroll = QScrollArea()
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._scroll.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setFixedHeight(28)
        self._scroll.setStyleSheet("background: transparent; border: none;")

        self._chip_container = QWidget()
        self._chip_container.setStyleSheet("background: transparent;")
        self._chip_layout = QHBoxLayout(self._chip_container)
        self._chip_layout.setContentsMargins(0, 2, 0, 2)
        self._chip_layout.setSpacing(4)
        self._chip_layout.addStretch()
        self._scroll.setWidget(self._chip_container)
        hlay.addWidget(self._scroll, 1)

        vlay.addWidget(bar)
        self.hide()

    def set_nodes(self, groups: List[Tuple]) -> None:
        """groups: [(taxid, name, hex_color)]"""
        while self._chip_layout.count() > 1:
            item = self._chip_layout.takeAt(0)
            if item.widget():
                item.widget().deleteLater()
        self._chips = {}
        for i, (taxid, name, hexc) in enumerate(groups):
            chip = _NodeChip(str(taxid), name, hexc, self)
            chip.toggled.connect(self._emit_visibility)
            chip.color_requested.connect(self._on_color_requested)
            chip.remove_requested.connect(self._on_chip_removed)
            self._chip_layout.insertWidget(i, chip)
            self._chips[str(taxid)] = chip
        self.setVisible(len(groups) > 1)

    def active_taxids(self) -> List[str]:
        return [tid for tid, chip in self._chips.items() if chip.is_active()]

    def _emit_visibility(self) -> None:
        self.visibility_changed.emit(self.active_taxids())

    def _on_color_requested(self, taxid: str, current_hex: str) -> None:
        from qtpy.QtWidgets import QColorDialog
        color = QColorDialog.getColor(QColor(current_hex), self, "Node color")
        if color.isValid():
            if taxid in self._chips:
                self._chips[taxid].set_color(color.name())
            self.color_changed.emit(taxid, color.name())

    def _on_chip_removed(self, taxid: str) -> None:
        if taxid in self._chips:
            chip = self._chips.pop(taxid)
            chip.deleteLater()
        self._emit_visibility()
        if len(self._chips) <= 1:
            self.hide()


class _InspectorTabs(QStackedWidget):
    """W60: the inspector's content pages; the matching QTabBar lives in the header row (one-row header)."""

    def __init__(self, bar):
        super().__init__()
        self._bar = bar
        bar.currentChanged.connect(self._bar_changed)

    def addTab(self, widget, label: str) -> int:
        self._bar.blockSignals(True)
        self._bar.addTab(label)
        self._bar.blockSignals(False)
        return self.addWidget(widget)

    def tabText(self, i: int) -> str:
        return self._bar.tabText(i)

    def _bar_changed(self, i: int) -> None:
        if 0 <= i < self.count() and i != super().currentIndex():
            super().setCurrentIndex(i)

    def setCurrentIndex(self, i: int) -> None:
        if 0 <= i < self.count():
            if self._bar.currentIndex() != i:
                self._bar.blockSignals(True)
                self._bar.setCurrentIndex(i)
                self._bar.blockSignals(False)
            super().setCurrentIndex(i)


# ─── Geneious-style bottom inspector bar ──────────────────────────────────────

class _BottomInspectorBar(QWidget):
    """Always-visible thin header bar with expandable Alignment/Coverage/Damage tabs.

    Mimics Geneious's lower inspector: a compact strip showing the selected taxon name
    and read count, with a Load button that expands the tabs on click.
    """

    load_requested        = Signal()   # user clicked Load All
    load_aln_requested    = Signal()   # Alignment only
    load_cov_requested    = Signal()   # Coverage only
    load_dmg_requested    = Signal()   # Damage only
    expand_requested      = Signal()   # wants more height (main window calls resizeDocks)
    shrink_requested      = Signal()   # wants less height (−120px step)
    collapse_requested    = Signal()   # wants full collapse to header-only height
    grow_requested        = Signal()   # the up-arrow: +120 px (restores the previous height when collapsed)
    overlay_nodes_changed = Signal(list)   # active overlay taxids changed
    open_large_alignment_requested = Signal()   # W41a: "Large view alignment" -> the large alignment window
    tab_shown             = Signal(int)   # W60: a tab was clicked / became visible: load its small default set
    selection_changed     = Signal()      # W60: the header's selected node changed
    reload_tab_requested  = Signal(int)   # W60: '...' menu -> reload this tab
    load_entire_requested = Signal(int)   # W60: '...' menu -> load the entire node on this tab

    def __init__(self, parent=None):
        super().__init__(parent)
        self._expanded = False
        self._pending  = True    # tabs not yet loaded
        self._loaded_name = ""   # name of the taxon/selection actually shown in the panels
        self._last_expanded_h = 0   # W33: height just before the last collapse (restored by expand)
        self._build_ui()

    def set_panels(self, aln, cov, dmg, auth=None) -> None:
        self._tabs.addTab(aln, "Alignment")
        self._tabs.addTab(cov, "Coverage")
        self._tabs.addTab(dmg, "Damage")
        if auth is not None:
            self._tabs.addTab(auth, "Authentication")
            self._auth_panel = auth

    def _build_ui(self) -> None:
        """W60: ONE header row: tabs (left) | Large view alignment | selected node + reads | ... menu | ? | one
        collapse/expand arrow (right).  The Load buttons are gone: tabs load their small default set when shown."""
        vlay = QVBoxLayout(self)
        vlay.setContentsMargins(0, 0, 0, 0)
        vlay.setSpacing(0)

        hdr = QFrame()
        hdr.setFixedHeight(42)
        hdr.setStyleSheet("QFrame { background: #131a28; border-top: 1px solid #2c3a4a; }")
        hlay = QHBoxLayout(hdr)
        hlay.setContentsMargins(8, 0, 8, 0)
        hlay.setSpacing(6)

        self._tabbar = QTabBar()
        self._tabbar.setObjectName("inspector_tabbar")
        self._tabbar.setDrawBase(False)
        self._tabbar.setExpanding(False)
        self._tabbar.setFocusPolicy(Qt.NoFocus)
        self._tabbar.setStyleSheet(
            "QTabBar { background: transparent; }"
            "QTabBar::tab { background: transparent; color: #7890a0; padding: 4px 14px; border: none; "
            "  border-right: 1px solid #2c3a4a; }"
            "QTabBar::tab:selected { color: palette(window-text); border-bottom: 2px solid #3498e0; }"
            "QTabBar::tab:hover { color: palette(window-text); }"
        )
        hlay.addWidget(self._tabbar)

        _btn_ss = (
            "QPushButton { background: #1c3050; color: #90caf9; "
            "  border: 1px solid #3498e0; border-radius: 3px; "
            "  font-size: 8pt; padding: 2px 8px; }"
            "QPushButton:hover { background: #224060; }"
            "QPushButton:disabled { color: #3a5060; border-color: #2a4060; background: #131a28; }"
        )
        self._btn_ss = _btn_ss
        self._large_aln_btn = QPushButton("Large view alignment")
        self._large_aln_btn.setFixedHeight(24)
        self._large_aln_btn.setEnabled(False)
        self._large_aln_btn.setToolTip("Open large alignment window: a resizable, zoomable per-species read alignment "
                                       "(Geneious-style) for the selected taxon")
        self._large_aln_btn.setStyleSheet(_btn_ss)
        self._large_aln_btn.clicked.connect(self.open_large_alignment_requested.emit)
        hlay.addWidget(self._large_aln_btn)
        hlay.addWidget(ExplainerButton("alignment.window"))

        hlay.addStretch()

        self._name_lbl = QLabel("No taxon selected")
        self._name_lbl.setStyleSheet(
            "color: palette(window-text); font-size: 9pt; font-weight: bold; background: transparent;")
        self._name_lbl.setToolTip("Name of the currently selected taxon (or selection). Select a node in the tree "
                                  "or list; the visible tab loads for it automatically.")
        hlay.addWidget(self._name_lbl)
        self._reads_lbl = QLabel("")
        self._reads_lbl.setStyleSheet("color: #7890a0; font-size: 9pt; background: transparent;")
        self._reads_lbl.setToolTip("Total read count (hard reads) assigned to this taxon.")
        hlay.addWidget(self._reads_lbl)

        hlay.addStretch()

        # '...' overflow menu: every function the removed Load buttons offered stays reachable here (and on right-click)
        self._more_btn = QToolButton()
        self._more_btn.setText("…")
        self._more_btn.setToolTip("More: reload this tab, reload all tabs, load the entire node, taller / shorter")
        self._more_btn.setPopupMode(QToolButton.InstantPopup)
        self._more_btn.setStyleSheet(
            "QToolButton { background: transparent; color: palette(window-text); border: 1px solid #7890a0; "
            "border-radius: 3px; font-size: 11pt; padding: 0 6px; }"
            "QToolButton:hover { background: rgba(120,144,160,60); }"
            "QToolButton::menu-indicator { image: none; }"
        )
        self._more_btn.setFixedHeight(24)
        self._more_menu = QMenu(self._more_btn)
        self._act_reload_tab = self._more_menu.addAction("Reload this tab")
        self._act_reload_all = self._more_menu.addAction("Reload all tabs")
        self._more_menu.addSeparator()
        self._act_load_entire = self._more_menu.addAction("Load entire node (this tab)")
        self._more_menu.addSeparator()
        self._act_taller = self._more_menu.addAction("Make taller (+120 px)")
        self._act_shorter = self._more_menu.addAction("Make shorter (-120 px)")
        self._act_reload_tab.triggered.connect(lambda _=False: self.reload_tab_requested.emit(self._tabs.currentIndex()))
        self._act_reload_all.triggered.connect(lambda _=False: self.load_requested.emit())
        self._act_load_entire.triggered.connect(lambda _=False: self.load_entire_requested.emit(self._tabs.currentIndex()))
        self._act_taller.triggered.connect(lambda _=False: self.grow_requested.emit())
        self._act_shorter.triggered.connect(lambda _=False: self.shrink_requested.emit())
        self._more_btn.setMenu(self._more_menu)
        hlay.addWidget(self._more_btn)
        hdr.setContextMenuPolicy(Qt.CustomContextMenu)
        hdr.customContextMenuRequested.connect(lambda pos, h=hdr: self._more_menu.exec(h.mapToGlobal(pos)))

        hlay.addWidget(ExplainerButton("inspector.bottom_panel"))

        self._toggle_btn = QPushButton("▲")
        self._toggle_btn.setFixedSize(28, 24)
        self._toggle_btn.setToolTip("Expand / collapse the inspector")
        self._toggle_btn.setStyleSheet(
            "QPushButton { background: transparent; color: palette(window-text); border: 1px solid #7890a0; "
            "border-radius: 3px; font-size: 11pt; }"
            "QPushButton:hover { background: rgba(120,144,160,60); }"
        )
        self._toggle_btn.clicked.connect(self._toggle)
        hlay.addWidget(self._toggle_btn)

        vlay.addWidget(hdr)
        self._hdr = hdr

        # overlay node strip (shown when >1 node selected)
        self._overlay_strip = _OverlayStrip(self)
        self._overlay_strip.visibility_changed.connect(self.overlay_nodes_changed)
        self._overlay_strip.color_changed.connect(self._on_overlay_color_changed)
        vlay.addWidget(self._overlay_strip)

        # 2026-12-07: node-click loading policy (Always / Ask / Manual): inline ask bar, tab state + Load/Stop/Start
        from .nodeclick_load import LoadStateStrip, NodeClickAskBar
        self.ask_bar = NodeClickAskBar(self)
        vlay.addWidget(self.ask_bar)
        self.state_strip = LoadStateStrip(self)
        self.state_strip.setVisible(False)
        vlay.addWidget(self.state_strip)

        # content (hidden until expanded); the tab bar lives in the header above
        self._tabs = _InspectorTabs(self._tabbar)
        self._tabs.setStyleSheet("QStackedWidget { border-top: 1px solid #2c3a4a; }")
        self._tabs.hide()
        vlay.addWidget(self._tabs)
        self._tabbar.tabBarClicked.connect(self._on_tab_clicked)
        self._tabs.currentChanged.connect(self._on_tab_changed)

    # ── public API ──────────────────────────────────────────────────────────────

    def set_selection(self, name: str, reads: int) -> None:
        """Called on every node click to update the header strip."""
        self._name_lbl.setText(name or "No taxon selected")
        self._reads_lbl.setText(f"· {reads:,} reads" if reads > 0 else "")
        self._large_aln_btn.setEnabled(bool(name))
        self._pending = True
        self.ask_bar.hide()      # a question about the previous node is stale; the controller re-asks for this one
        self.selection_changed.emit()

    def mark_loaded(self) -> None:
        """Call after panels have been populated: remember the shown selection, show the tabs."""
        self._loaded_name = self._name_lbl.text()
        self._pending = False
        self._tabs.show()
        if not self._expanded:
            self.set_expanded_state(True)
            self.expand_requested.emit()

    def reset_for_new_db(self) -> None:
        self._name_lbl.setText("No taxon selected")
        self._reads_lbl.setText("")
        self._large_aln_btn.setEnabled(False)
        self._loaded_name = ""
        self._pending = True
        self.set_expanded_state(False)

    def switch_tab(self, index: int) -> None:
        if 0 <= index < self._tabs.count():
            self._tabs.setCurrentIndex(index)

    def current_tab(self) -> int:
        return self._tabs.currentIndex()

    def is_expanded(self) -> bool:
        return self._expanded

    def collapsed_height(self) -> int:
        """Height of the header-only (minimised) bar: the header strip plus the overlay strip when it is showing."""
        h = self._hdr.height() if self._hdr.height() > 0 else 42
        if self._overlay_strip.isVisibleTo(self):
            h += max(0, self._overlay_strip.sizeHint().height())
        return h

    def last_expanded_height(self) -> int:
        return self._last_expanded_h

    def set_expanded_state(self, expanded: bool) -> None:
        """Single place that flips the expanded state: tabs (the content) are shown exactly when expanded, so the
        header can never sit on a tall empty area (W33: the up-arrow used to enlarge the dock with the tabs hidden)."""
        expanded = bool(expanded)
        if self._expanded and not expanded and self.height() > self.collapsed_height() + 20:
            self._last_expanded_h = self.height()
        self._expanded = expanded
        self._tabs.setVisible(expanded)
        if hasattr(self, "state_strip"):
            self.state_strip.setVisible(expanded)
            if not expanded:
                self.ask_bar.hide()
        self._toggle_btn.setText("▼" if expanded else "▲")
        self._toggle_btn.setToolTip("Collapse the inspector" if expanded else "Expand the inspector")

    def set_overlay_nodes(self, groups) -> None:
        """Update the overlay strip with the given node groups [(taxid, name, hex_color)]."""
        self._overlay_strip.set_nodes(groups)

    def active_overlay_taxids(self) -> List[str]:
        return self._overlay_strip.active_taxids()

    def update_overlay_color(self, taxid: str, hex_color: str) -> None:
        if hasattr(self._overlay_strip, "_chips") and taxid in self._overlay_strip._chips:
            self._overlay_strip._chips[taxid].set_color(hex_color)

    # ── internal ────────────────────────────────────────────────────────────────

    def _on_overlay_color_changed(self, taxid: str, hex_color: str) -> None:
        self.overlay_nodes_changed.emit(self.active_overlay_taxids())

    def _on_tab_clicked(self, index: int) -> None:
        """A click on ANY tab (even the already-current one, even while collapsed) opens the inspector on that tab and
        asks for its small default load."""
        if index < 0:
            return
        self._tabs.setCurrentIndex(index)
        if not self._expanded:
            self.set_expanded_state(True)
            self.expand_requested.emit()
        self.tab_shown.emit(index)

    def _on_tab_changed(self, index: int) -> None:
        if self._expanded and index >= 0:
            self.tab_shown.emit(index)

    def _on_load(self) -> None:
        self.set_expanded_state(True)
        self.load_requested.emit()

    def _on_load_aln(self) -> None:
        self.set_expanded_state(True)
        self._tabs.setCurrentIndex(0)
        self.expand_requested.emit()
        self.load_aln_requested.emit()

    def _on_load_cov(self) -> None:
        self.set_expanded_state(True)
        self._tabs.setCurrentIndex(1)
        self.expand_requested.emit()
        self.load_cov_requested.emit()

    def _on_load_dmg(self) -> None:
        self.set_expanded_state(True)
        self._tabs.setCurrentIndex(2)
        self.expand_requested.emit()
        self.load_dmg_requested.emit()

    def _toggle(self) -> None:
        if self._expanded:
            self.set_expanded_state(False)
            self.collapse_requested.emit()   # full collapse to the header-only height
        else:
            self.set_expanded_state(True)    # content always visible when expanded (panels show their own empty state)
            self.expand_requested.emit()
            self.tab_shown.emit(self._tabs.currentIndex())


# ─── File dialog with editable path bar ──────────────────────────────────────

def _open_file_with_path_bar(parent, title: str, start_dir: str, filter_str: str) -> str:
    """QFileDialog (non-native) with the 'Look in:' bar made directly editable.

    Returns the selected file path, or '' if cancelled.
    """
    import os
    from pathlib import Path as _P

    dlg = QFileDialog(parent, title, str(start_dir), filter_str)
    dlg.setOption(QFileDialog.DontUseNativeDialog, True)
    dlg.setFileMode(QFileDialog.ExistingFile)

    # Make the built-in "Look in:" combo box directly typeable with tab/auto-complete.
    try:
        from qtpy.QtWidgets import QComboBox, QCompleter, QApplication
        from qtpy.QtWidgets import QFileSystemModel
        from qtpy.QtCore import QDir
        # Qt/QObject/QEvent are already imported at module level (top of this
        # file) -- do NOT re-import them locally here. A local re-import
        # shadows the module globals with closure-cell variables captured by
        # the nested _PasteFixFilter class below; twice in production
        # (crash_2026-06-22_11-20-03.txt, crash_2026-07-08_12-46-26.txt) this
        # produced "NameError: cannot access free variable 'QEvent' where it
        # is not associated with a value in enclosing scope" the moment
        # eventFilter() fired on a real keypress -- the underlying Qt
        # QComboBox (and its installed event filter) outlives this
        # function's own local Python frame, and by the time Qt calls back
        # into eventFilter() the closure cell is empty. Using the stable
        # module-level names via a normal global lookup instead of a local
        # closure removes the fragility entirely.

        combos = dlg.findChildren(QComboBox)
        if combos:
            look_in = combos[0]  # first QComboBox = address/look-in bar
            look_in.setEditable(True)
            look_in.setInsertPolicy(QComboBox.NoInsert)
            le = look_in.lineEdit()
            le.setPlaceholderText("Type or paste a path and press Enter")
            le.setClearButtonEnabled(True)

            # Filesystem completer — suggests dirs as you type, Tab completes.
            fs_model = QFileSystemModel(dlg)
            fs_model.setRootPath(QDir.rootPath())
            fs_model.setFilter(QDir.AllDirs | QDir.NoDotAndDotDot)
            completer = QCompleter(fs_model, dlg)
            completer.setCompletionMode(QCompleter.PopupCompletion)
            completer.setCaseSensitivity(Qt.CaseInsensitive)
            completer.setMaxVisibleItems(12)
            le.setCompleter(completer)

            # The QComboBox intercepts Ctrl+V before it reaches the line edit,
            # which causes it to paste/overwrite with the combo's own selection
            # instead of the system clipboard. Override at the combo level.
            class _PasteFixFilter(QObject):
                def eventFilter(self, obj, event):
                    if event.type() == QEvent.KeyPress:
                        if (event.modifiers() == Qt.ControlModifier
                                and event.key() == Qt.Key_V):
                            text = QApplication.clipboard().text()
                            if text:
                                le.insert(text)
                            return True  # consume — don't let combo handle it
                    return False

            _paste_filter = _PasteFixFilter(dlg)
            look_in.installEventFilter(_paste_filter)

            def _navigate():
                p = le.text().strip()
                if os.path.isdir(p):
                    dlg.setDirectory(p)
                elif os.path.isfile(p):
                    dlg.setDirectory(str(_P(p).parent))
                    dlg.selectFile(p)

            le.returnPressed.connect(_navigate)
            dlg.directoryEntered.connect(le.setText)
    except Exception:
        pass  # degrade silently — dialog still works

    # No select-all / copy on focus, click or right-click in any path line of this dialog (remote-desktop PRIMARY
    # mirroring made the OLD path replace a freshly copied one); Ctrl+V pastes the CLIPBOARD at the cursor.
    try:
        from .path_edit_guard import guard_path_edit
        for _le in dlg.findChildren(QLineEdit):
            guard_path_edit(_le)
    except Exception:
        pass

    if dlg.exec() == QFileDialog.Accepted:
        files = dlg.selectedFiles()
        return files[0] if files else ""
    return ""


# ─── Main window ──────────────────────────────────────────────────────────────

class _CappedHintTabs(QTabWidget):
    """Tab widget whose preferred width is capped, so no tab's content (e.g. a wide table) can make the dock it sits in
    open wide: the dock takes its width from the layout defaults / the user's drag, never from a page's sizeHint."""
    MAX_HINT_WIDTH = 360

    def sizeHint(self):
        s = super().sizeHint()
        return QSize(min(s.width(), self.MAX_HINT_WIDTH), s.height())


class _DockTitleBar(QWidget):
    """Compact QDockWidget title bar with a hide-panel arrow button.

    Replaces the default Qt title bar so the colour and height match the
    rest of the dark theme.  The arrow button calls dock.hide(); the panel
    can be restored from View → <name> or the matching keyboard shortcut.
    """

    def __init__(self, title: str, dock: "QDockWidget", side: str = "right",
                 shortcut_hint: str = "", parent=None):
        super().__init__(parent)
        self._dock = dock
        # Arrow pointing away from dock edge = "push this panel away"
        arrow = "▶" if side == "right" else "◀"

        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 0, 4, 0)
        lay.setSpacing(4)

        lbl = QLabel(title)
        lbl.setStyleSheet(
            "color: #9ea8b4; font-size: 8pt; font-weight: bold; background: transparent;"
        )
        lay.addWidget(lbl)
        lay.addStretch()

        hide_btn = QPushButton(arrow)
        hide_btn.setFixedSize(20, 20)
        tip = "Hide panel"
        if shortcut_hint:
            tip += f"  ({shortcut_hint} to restore)"
        hide_btn.setToolTip(tip)
        hide_btn.setStyleSheet(
            "QPushButton { background: transparent; color: #7890a0; "
            "border: none; font-size: 9pt; }"
            "QPushButton:hover { color: palette(window-text); }"
        )
        hide_btn.clicked.connect(dock.hide)
        lay.addWidget(hide_btn)

        self.setFixedHeight(26)
        self.setStyleSheet(
            "background: #192030; border-bottom: 1px solid #2c3a4a;"
        )


class FilletMainWindow(QMainWindow):
    theme_changed = Signal()   # emitted after apply_theme(); panels re-style (W28)

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Fillet — aDNA Metagenomic Browser")
        self.resize(1400, 900)
        self._db = None
        self._db_hash: str = ""
        self._tree_data: Optional[dict] = None
        self._samples: List[str] = []
        self._sample_colors: Dict[str, QColor] = {}
        self._last_selected_taxid: Optional[str] = None
        self._last_selected_name: str = ""
        self._last_selected_node: Optional[dict] = None
        # Cache of {taxid: {sample_id: ct_pos1}} populated after DmgWorker runs.
        # Used to update spider Damage spoke and auth panel Y-axis with real terminus C→T.
        self._dmg_terminus_cache: Dict[str, dict] = {}
        self._panel_load_timer: Optional[QTimer] = None
        self._lineage_map: Dict[str, List[dict]] = {}
        self._node_map: Dict[str, dict] = {}
        self._merged_sources: List[str] = []   # paths of all merged SQLites
        self._retiring_workers: List = []       # workers cleared but not yet finished
        self._dirty_views: set = set()          # views that need (re)building before display
        self._settings = QSettings("TackleBox", "Fillet")
        self._filter_refresh_timer = QTimer(self)
        self._filter_refresh_timer.setSingleShot(True)
        self._filter_refresh_timer.setInterval(150)
        self.setAcceptDrops(True)
        self.log_window = _TerminalLogWindow()
        self._build_ui()
        self._restore_geometry()

    def _build_ui(self) -> None:
        self._build_menu()
        self._build_toolbar()
        self._build_toolbar2()
        self._build_central()
        self._build_docks()
        self._build_statusbar()
        self._build_shortcuts()
        self._wire_explainers()
        self._restore_toolbar_settings()

    def _wire_explainers(self) -> None:
        """W41a: explainer popups -> a spoke link opens the spider chart's own spoke popup; the popup follows the theme
        through theme_sync (resync_all -> refresh_explainers)."""
        hub = ExplainerHub.instance()
        try:
            hub.spokeRequested.disconnect(self._open_spoke_popup)
        except Exception:
            pass
        hub.spokeRequested.connect(self._open_spoke_popup)

    def _open_spoke_popup(self, key: str) -> None:
        sp = getattr(getattr(self, "_detail_panel", None), "_spider", None)
        if sp is not None:
            sp._open_spoke_from_overview(key)

    def _build_menu(self) -> None:
        from qtpy.QtWidgets import QAction
        mb = self.menuBar()

        fm = mb.addMenu("&File")
        act_open = QAction("&Load sample(s)…", self)
        act_open.setShortcut(QKeySequence.Open)
        act_open.triggered.connect(self.open_db_dialog)
        fm.addAction(act_open)

        self._recent_menu = fm.addMenu("Open &Recent")
        self._update_recent_menu()

        self._act_reload = QAction("Reload &database", self)
        self._act_reload.setShortcut(QKeySequence("F5"))
        self._act_reload.setEnabled(False)
        self._act_reload.setToolTip("Reload from disk (useful after re-running classify on the same output path)")
        self._act_reload.triggered.connect(self._reload_current_db)
        fm.addAction(self._act_reload)

        fm.addSeparator()
        act_open_proj = QAction("Open &project…", self)
        act_open_proj.setShortcut(QKeySequence("Ctrl+Shift+P"))
        act_open_proj.triggered.connect(self.open_project)
        fm.addAction(act_open_proj)

        self._act_save_proj = QAction("&Save project…", self)
        self._act_save_proj.setShortcut(QKeySequence.Save)
        self._act_save_proj.setEnabled(False)
        self._act_save_proj.triggered.connect(self.save_project)
        fm.addAction(self._act_save_proj)

        fm.addSeparator()
        act_wizard = QAction("&New analysis (launch wizard)…", self)
        act_wizard.setShortcut(QKeySequence("Ctrl+Shift+N"))
        act_wizard.setToolTip("Set up and start a run with the launch wizard")
        act_wizard.triggered.connect(lambda: self.open_launch_wizard())
        fm.addAction(act_wizard)
        self._act_new_analysis = act_wizard

        act_profile = QAction("Open run &profile…", self)
        act_profile.setToolTip("Open a saved run profile (fillet_run.toml) in the launch wizard")
        act_profile.triggered.connect(self.open_run_profile)
        fm.addAction(act_profile)
        self._act_open_run_profile = act_profile

        act_run = QAction("Classi&fy…", self)
        act_run.setShortcut(QKeySequence("Ctrl+R"))
        act_run.triggered.connect(self.run_analysis_dialog)
        fm.addAction(act_run)

        fm.addSeparator()
        act_add = QAction("&Add samples from database…", self)
        act_add.setShortcut(QKeySequence("Ctrl+Shift+O"))
        act_add.setToolTip("Merge another .fillet database into the current view")
        act_add.triggered.connect(self.open_additional_db)
        fm.addAction(act_add)

        self._act_save_merged = QAction("Save comb&ined database…", self)
        self._act_save_merged.setEnabled(False)
        self._act_save_merged.setToolTip("Save the current merged view as a new .fillet database")
        self._act_save_merged.triggered.connect(self.save_merged_db)
        fm.addAction(self._act_save_merged)

        self._act_merge_reclassify = QAction("&Merge samples && Rerun RELIC-LCA…", self)
        self._act_merge_reclassify.setShortcut(QKeySequence("Ctrl+M"))
        self._act_merge_reclassify.setToolTip(
            "Pool alignment evidence from selected samples and re-run RELIC-LCA "
            "as a single combined sample"
        )
        self._act_merge_reclassify.triggered.connect(self._open_merge_dialog)
        fm.addAction(self._act_merge_reclassify)

        fm.addSeparator()
        act_batch = QAction("Ope&n batch output…", self)
        act_batch.setShortcut(QKeySequence("Ctrl+B"))
        act_batch.setToolTip("Open a batch output directory and show progress in the Batch panel")
        act_batch.triggered.connect(self._open_batch_output)
        fm.addAction(act_batch)

        fm.addSeparator()
        act_export = QAction("&Export top taxa CSV…", self)
        act_export.triggered.connect(self.export_csv)
        fm.addAction(act_export)

        act_export_biom = QAction("Export &BIOM v1.0…", self)
        act_export_biom.setToolTip("Export taxa table as BIOM v1.0 (JSON) format for use in QIIME2, phyloseq, etc.")
        act_export_biom.triggered.connect(self.export_biom)
        fm.addAction(act_export_biom)

        act_export_html = QAction("Export &HTML report…", self)
        act_export_html.setToolTip("Generate a self-contained HTML summary report with top taxa, stats, and damage overview")
        act_export_html.triggered.connect(self.export_html_report)
        fm.addAction(act_export_html)

        fm.addSeparator()
        act_export_sel = QAction("Export selec&tion as TSV…", self)
        act_export_sel.setToolTip("Export currently selected taxa (Ctrl+click) as a TSV file")
        act_export_sel.setShortcut(QKeySequence("Ctrl+Shift+S"))
        act_export_sel.triggered.connect(self._export_selection_tsv)
        fm.addAction(act_export_sel)

        act_save_sel = QAction("Sa&ve selection…", self)
        act_save_sel.setToolTip("Save current taxon selection by name for later recall")
        act_save_sel.triggered.connect(self._save_named_selection)
        fm.addAction(act_save_sel)

        self._saved_sel_menu = fm.addMenu("L&oad saved selection")
        self._rebuild_saved_selections_menu()

        fm.addSeparator()
        act_open_compressed = QAction("Open &compressed database…", self)
        # Was Ctrl+Shift+O, colliding with act_add's own Ctrl+Shift+O above --
        # both actions share this window as their shortcut context, so Qt
        # could not reliably trigger either one via that key combo.
        act_open_compressed.setShortcut(QKeySequence("Ctrl+Shift+Z"))
        act_open_compressed.setToolTip(
            "Open a compressed .fillet.zip or .fillet.zst archive — "
            "decompresses to a temp file and loads it automatically"
        )
        act_open_compressed.triggered.connect(self._open_compressed_db)
        fm.addAction(act_open_compressed)

        self._act_export_compressed = QAction("E&xport compressed archive…", self)
        self._act_export_compressed.setShortcut(QKeySequence("Ctrl+Shift+E"))
        self._act_export_compressed.setToolTip(
            "Save the current .fillet database as a compressed archive "
            "(.fillet.zip ~10× smaller; or .fillet.zst if zstandard is installed)"
        )
        self._act_export_compressed.setEnabled(False)
        self._act_export_compressed.triggered.connect(self._export_compressed_db)
        fm.addAction(self._act_export_compressed)

        fm.addSeparator()
        act_quit = QAction("&Quit", self)
        act_quit.setShortcut(QKeySequence.Quit)
        act_quit.triggered.connect(self.close)
        fm.addAction(act_quit)

        vm = mb.addMenu("&View")
        self._act_list = QAction("&List", self)
        self._act_list.setCheckable(True)
        self._act_tree = QAction("&Tree", self)
        self._act_tree.setCheckable(True)
        self._act_tree.setChecked(True)
        self._act_krona = QAction("Kro&na", self)
        self._act_krona.setCheckable(True)
        self._act_data = QAction("&Data table", self)
        self._act_data.setCheckable(True)
        self._act_analyze_view = QAction("&Analyze", self)
        self._act_analyze_view.setCheckable(True)
        self._act_analyze_view.setShortcut(QKeySequence("Ctrl+Shift+A"))
        # Dark Taxa moved from a permanent left-dock tab into this same
        # view-switcher group (2026-07-24) -- it isn't important enough to
        # occupy standing front-page real estate, per Tyler's own framing.
        self._act_dark_taxa_view = QAction("Dar&k Taxa", self)
        self._act_dark_taxa_view.setCheckable(True)
        self._act_list.triggered.connect(lambda: self._switch_view("list"))
        self._act_tree.triggered.connect(lambda: self._switch_view("tree"))
        self._act_krona.triggered.connect(lambda: self._switch_view("krona"))
        self._act_data.triggered.connect(lambda: self._switch_view("data"))
        self._act_analyze_view.triggered.connect(lambda: self._switch_view("analyze"))
        self._act_dark_taxa_view.triggered.connect(lambda: self._switch_view("dark_taxa"))
        vm.addAction(self._act_list)
        vm.addAction(self._act_tree)
        # Krona view detached from the GUI for v1 (2026-10-21, Tyler: "low
        # priority... detach for now until we have capacity/interest later
        # to get streamlined"). self._act_krona is still constructed above
        # (so _switch_view's existing checked-state-sync code keeps working
        # unmodified) but deliberately never added to this menu, so a user
        # has no way to reach it. KronaPanel/_krona_panel/_switch_view's own
        # "krona" handling are all left fully intact for a future re-attach
        # -- see project_gui_features_detached_for_v1.md.
        vm.addAction(self._act_data)
        vm.addAction(self._act_analyze_view)
        vm.addAction(self._act_dark_taxa_view)
        vm.addSeparator()
        self._act_inspect_dock = QAction("&Inspector panels", self)
        self._act_inspect_dock.setCheckable(True)
        self._act_inspect_dock.setChecked(False)
        self._act_inspect_dock.triggered.connect(
            lambda checked: self._inspect_dock.setVisible(checked)
        )
        vm.addAction(self._act_inspect_dock)

        self._act_tab_aln = QAction("Show Alignm&ent tab", self)
        self._act_tab_aln.triggered.connect(lambda: self._show_inspector_tab(0))
        vm.addAction(self._act_tab_aln)

        self._act_tab_cov = QAction("Show &Coverage tab", self)
        self._act_tab_cov.triggered.connect(lambda: self._show_inspector_tab(1))
        vm.addAction(self._act_tab_cov)

        self._act_tab_dmg = QAction("Show Da&mage tab", self)
        self._act_tab_dmg.triggered.connect(lambda: self._show_inspector_tab(2))
        vm.addAction(self._act_tab_dmg)

        self._act_tab_auth = QAction("Show A&uthentication tab", self)
        self._act_tab_auth.triggered.connect(lambda: self._show_inspector_tab(3))
        vm.addAction(self._act_tab_auth)

        self._act_lookup_dock = QAction("&Organism lookup", self)
        self._act_lookup_dock.setCheckable(True)
        self._act_lookup_dock.setChecked(False)
        self._act_lookup_dock.triggered.connect(
            lambda checked: self._lookup_dock.setVisible(checked)
        )
        vm.addAction(self._act_lookup_dock)

        self._act_bookmarks_dock = QAction("&Bookmarks", self)
        self._act_bookmarks_dock.setCheckable(True)
        self._act_bookmarks_dock.setChecked(False)
        self._act_bookmarks_dock.triggered.connect(
            lambda checked: self._bookmarks_dock.setVisible(checked)
        )
        vm.addAction(self._act_bookmarks_dock)

        self._act_sample_dock = QAction("&Samples panel", self)
        self._act_sample_dock.setCheckable(True)
        self._act_sample_dock.setChecked(True)
        # Was Ctrl+Shift+P, colliding with act_open_proj's own Ctrl+Shift+P
        # (File > Open project) -- both actions share this window as their
        # shortcut context, so Qt could not reliably trigger either via that
        # key combo.
        self._act_sample_dock.setShortcut(QKeySequence("Ctrl+Shift+K"))
        self._act_sample_dock.triggered.connect(
            lambda checked: self._sample_dock.setVisible(checked)
        )
        vm.addAction(self._act_sample_dock)

        self._act_detail_dock = QAction("Ta&xon Details", self)
        self._act_detail_dock.setCheckable(True)
        self._act_detail_dock.setChecked(True)   # visible by default
        self._act_detail_dock.setShortcut(QKeySequence("Ctrl+Shift+D"))
        self._act_detail_dock.triggered.connect(
            lambda checked: self._detail_dock.setVisible(checked)
        )
        vm.addAction(self._act_detail_dock)

        self._act_log_dock = QAction("Terminal Lo&g", self)
        self._act_log_dock.setCheckable(True)
        self._act_log_dock.setChecked(False)
        self._act_log_dock.setShortcut(QKeySequence("Ctrl+Shift+L"))
        self._act_log_dock.triggered.connect(
            lambda checked: self.log_window.show() if checked else self.log_window.hide()
        )
        vm.addAction(self._act_log_dock)

        self._act_reset_docks = QAction("Reset side-dock &widths", self)
        self._act_reset_docks.setToolTip("Restore the default widths of the left and right side docks (equal, about 19.5% of the window each).")
        self._act_reset_docks.triggered.connect(lambda *_: self.reset_dock_layout())
        vm.addAction(self._act_reset_docks)

        vm.addSeparator()
        self._act_branch_style = QAction("&Rounded branches", self)
        self._act_branch_style.setCheckable(True)
        self._act_branch_style.setChecked(False)
        self._act_branch_style.triggered.connect(self._on_branch_style_changed)
        vm.addAction(self._act_branch_style)

        am = mb.addMenu("&Analysis")

        self._act_analyze = QAction("Go to &Analyze view", self)
        self._act_analyze.setCheckable(True)
        # No shortcut here -- View > &Analyze (_act_analyze_view, above) already
        # owns Ctrl+Shift+A and triggers the identical lambda. Two enabled
        # QActions sharing a key sequence in the same shortcut context is a
        # genuine Qt ambiguous-shortcut collision (confirmed during the
        # 2026-07-12 audit pass that also fixed the Ctrl+Shift+O/P collisions)
        # -- Qt blocks BOTH from firing, it doesn't matter that they call the
        # same slot.
        self._act_analyze.triggered.connect(lambda: self._switch_view("analyze"))
        am.addAction(self._act_analyze)

        self._act_legacy_run = QAction("Legacy run dialog…", self)
        self._act_legacy_run.setToolTip("The earlier single-sample run dialog")
        self._act_legacy_run.triggered.connect(self.run_analysis_dialog)
        am.addAction(self._act_legacy_run)

        am.addSeparator()

        # Quick chart navigation submenu
        quick_menu = am.addMenu("Quick &chart")
        for _chart_name in [
            "Heatmap", "Stacked Bar", "Bubble Plot", "Bar Chart",
            "PCoA", "Alpha Diversity", "Rarefaction Curves",
            "Sample Correlation", "Scatter Plot",
            "Damage vs Reads", "Damage vs Breadth", "Tier Summary",
        ]:
            _act = QAction(_chart_name, self)
            _act.triggered.connect(lambda checked, n=_chart_name: self._goto_chart(n))
            quick_menu.addAction(_act)
        self._act_evidence_heatmap = QAction("Evidence heatmap", self)
        self._act_evidence_heatmap.setToolTip(
            "Taxa x samples, one number per cell, each cell marked with its evidence tier symbol")
        self._act_evidence_heatmap.triggered.connect(self._goto_evidence_heatmap)
        quick_menu.addAction(self._act_evidence_heatmap)
        self._act_evidence_heatmap_files = QAction("Export evidence heatmap files…", self)
        self._act_evidence_heatmap_files.setToolTip(
            "Write the evidence heatmap of the open file as PDF (editable text), SVG, PNG and a TSV of the numbers")
        self._act_evidence_heatmap_files.triggered.connect(self._export_evidence_heatmap_files)
        am.addAction(self._act_evidence_heatmap_files)

        am.addSeparator()

        act_exp_png =QAction("Export chart as &PNG…", self)
        act_exp_png.triggered.connect(lambda: self._analysis_panel._export("png"))
        am.addAction(act_exp_png)

        act_exp_svg = QAction("Export chart as &SVG…", self)
        act_exp_svg.triggered.connect(lambda: self._analysis_panel._export("svg"))
        am.addAction(act_exp_svg)

        act_exp_csv = QAction("Export chart data as CS&V…", self)
        act_exp_csv.triggered.connect(lambda: self._analysis_panel._export("csv"))
        am.addAction(act_exp_csv)

        act_copy_clip = QAction("Cop&y chart to clipboard", self)
        act_copy_clip.setShortcut(QKeySequence("Ctrl+Shift+C"))
        act_copy_clip.triggered.connect(self._copy_chart_to_clipboard)
        am.addAction(act_copy_clip)

        am.addSeparator()

        act_exp_all = QAction("Export all charts to &folder…", self)
        act_exp_all.setToolTip("Render every chart type and save as PNG files to a chosen folder")
        act_exp_all.triggered.connect(self._export_all_charts)
        am.addAction(act_exp_all)

        am.addSeparator()

        act_extract = QAction("&Extract reads for selected…", self)
        act_extract.setShortcut(QKeySequence("Ctrl+E"))
        act_extract.triggered.connect(self.extract_reads)
        am.addAction(act_extract)

        am.addSeparator()

        act_deconvolve = QAction("&Deconvolve ambiguous clades…", self)
        act_deconvolve.setToolTip(
            "After-action within-clade deconvolution: re-analyse specific LCA-collapsed clades "
            "using a targeted mini reference database for sharper species-level resolution. "
            "Recommended for bone samples with high endogenous content."
        )
        act_deconvolve.triggered.connect(self._open_deconvolve_dialog)
        am.addAction(act_deconvolve)

        am.addSeparator()

        self._act_sim_explorer = QAction("Simu&lation Explorer…", self)
        self._act_sim_explorer.setToolTip(
            "Open the Simulation Explorer: run-level scorecard figures (recall/divergence, "
            "TAS category breakdown, per-sample TAS) plus a per-taxon table, cross-linked to "
            "the main tree. Only available for files with --simulation ground-truth data."
        )
        self._act_sim_explorer.setEnabled(False)
        self._act_sim_explorer.triggered.connect(self._open_simulation_explorer)
        am.addAction(self._act_sim_explorer)

        am.addSeparator()

        act_exp_sel = QAction("Export ta&xa selection as TSV…", self)
        act_exp_sel.setToolTip("Export current multi-selected taxa as taxid+name TSV")
        act_exp_sel.triggered.connect(self._export_selection_tsv)
        am.addAction(act_exp_sel)

        act_save_sel = QAction("Save &taxon selection…", self)
        act_save_sel.setToolTip("Save current selection by name for later recall")
        act_save_sel.triggered.connect(self._save_named_selection)
        am.addAction(act_save_sel)

        # ── Selection menu ────────────────────────────────────────────────────
        self._sel_menu = mb.addMenu("Se&lection")

        # Basic selection
        act_sel_all = QAction("Select &All Nodes", self)
        act_sel_all.setShortcut(QKeySequence("Ctrl+A"))
        act_sel_all.setToolTip("Select all nodes in the current tree view")
        act_sel_all.triggered.connect(self._sel_all_nodes)
        self._sel_menu.addAction(act_sel_all)

        act_sel_leaves = QAction("Select &Leaves", self)
        act_sel_leaves.setToolTip("Select only leaf nodes (taxa with no visible children)")
        act_sel_leaves.triggered.connect(self._sel_leaves)
        self._sel_menu.addAction(act_sel_leaves)

        act_sel_direct = QAction("Select Nodes with &Direct Reads", self)
        act_sel_direct.setToolTip("Select taxa that have reads assigned directly (not via descendant counts)")
        act_sel_direct.triggered.connect(self._sel_direct_reads)
        self._sel_menu.addAction(act_sel_direct)

        act_sel_clade = QAction("Select Nodes wit&h Clade Reads", self)
        act_sel_clade.setToolTip("Select all taxa that have at least 1 clade read")
        act_sel_clade.triggered.connect(self._sel_clade_reads)
        self._sel_menu.addAction(act_sel_clade)

        act_sel_invert = QAction("&Invert Selection", self)
        act_sel_invert.setShortcut(QKeySequence("Ctrl+I"))
        act_sel_invert.setToolTip("Toggle: select unselected nodes, deselect selected ones")
        act_sel_invert.triggered.connect(self._sel_invert)
        self._sel_menu.addAction(act_sel_invert)

        act_sel_clear = QAction("&Clear Selection", self)
        act_sel_clear.setShortcut(QKeySequence("Escape"))
        act_sel_clear.setToolTip("Deselect all nodes")
        act_sel_clear.triggered.connect(self._sel_clear)
        self._sel_menu.addAction(act_sel_clear)

        self._sel_menu.addSeparator()

        # By rank submenu
        rank_sub = self._sel_menu.addMenu("Select by &Rank…")
        for _rank in ("kingdom", "phylum", "class", "order", "family", "genus", "species"):
            _a = QAction(_rank.capitalize(), self)
            _a.triggered.connect(lambda _c=False, r=_rank: self._sel_by_rank(r))
            rank_sub.addAction(_a)

        # Top N submenu
        topn_sub = self._sel_menu.addMenu("Select Top &N by Reads…")
        for _n in (10, 25, 50, 100):
            _a = QAction(f"Top {_n}", self)
            _a.triggered.connect(lambda _c=False, n=_n: self._sel_top_n(n))
            topn_sub.addAction(_a)

        act_sel_thresh = QAction("Select b&y Read Threshold…", self)
        act_sel_thresh.setToolTip("Select all nodes with clade reads ≥ a threshold you specify")
        act_sel_thresh.triggered.connect(self._sel_by_reads_threshold)
        self._sel_menu.addAction(act_sel_thresh)

        act_sel_post = QAction("Select by &Posterior Threshold…", self)
        act_sel_post.setToolTip("Select taxa with mean posterior probability ≥ threshold")
        act_sel_post.triggered.connect(self._sel_by_posterior)
        self._sel_menu.addAction(act_sel_post)

        from .evidence_filter import EVIDENCE_PRESETS as _EP, preset_label as _pl, preset_tooltip as _ptt
        self._sel_tier_menu = self._sel_menu.addMenu("Select by evidence &tier")
        self._sel_tier_menu.setToolTipsVisible(True)
        for _key, _mt, _mr in _EP:         # same six-tier names as the toolbar Presets menu
            _act = self._sel_tier_menu.addAction(_pl(_key), lambda _c=False, k=_key: self._sel_evidence(k))
            _act.setToolTip(_ptt(_key, selecting=True))

        act_sel_dmg = QAction("Select Da&maged (damage > 0.02)", self)
        act_sel_dmg.setToolTip("Select taxa whose mean per-read damage score (a fraction) is above 0.02. A convenience filter, not a verdict:\n"
            "no fixed value separates genuine ancient DNA from modern DNA.")
        act_sel_dmg.triggered.connect(self._sel_damaged)
        self._sel_menu.addAction(act_sel_dmg)

        self._sel_menu.addSeparator()

        # From primary node
        act_sel_subtree = QAction("Select &Subtree of Primary Node", self)
        act_sel_subtree.setToolTip("Select all descendants of the currently focused node")
        act_sel_subtree.triggered.connect(self._sel_subtree_of_primary)
        self._sel_menu.addAction(act_sel_subtree)

        act_sel_ancestors = QAction("Select Ancestors t&o Root", self)
        act_sel_ancestors.setToolTip("Select the path from the focused node up to the root")
        act_sel_ancestors.triggered.connect(self._sel_ancestors_of_primary)
        self._sel_menu.addAction(act_sel_ancestors)

        act_sel_siblings = QAction("Select Si&blings of Primary Node", self)
        act_sel_siblings.setToolTip("Select other children of the focused node's parent")
        act_sel_siblings.triggered.connect(self._sel_siblings_of_primary)
        self._sel_menu.addAction(act_sel_siblings)

        self._sel_menu.addSeparator()

        act_save_sel2 = QAction("Sa&ve Selection…", self)
        act_save_sel2.setToolTip("Save current selection under a name for recall later")
        act_save_sel2.triggered.connect(self._save_named_selection)
        self._sel_menu.addAction(act_save_sel2)

        self._sel_load_sub = self._sel_menu.addMenu("&Load Saved Selection")
        self._rebuild_saved_selections_menu()   # also populates this

        act_exp_sel2 = QAction("&Export Selection as TSV…", self)
        act_exp_sel2.setToolTip("Export currently selected taxa as TSV")
        act_exp_sel2.triggered.connect(self._export_selection_tsv)
        self._sel_menu.addAction(act_exp_sel2)

        self._sel_menu.addSeparator()

        act_sel_panel = QAction("Sho&w Selection Panel", self)
        act_sel_panel.setToolTip("Open the dedicated Selection panel dock")
        act_sel_panel.setCheckable(True)
        act_sel_panel.setChecked(False)
        act_sel_panel.triggered.connect(
            lambda checked: self._sel_panel_dock.setVisible(checked)
        )
        self._act_sel_panel = act_sel_panel
        self._sel_menu.addAction(act_sel_panel)

        hm = mb.addMenu("&Help")
        # W191: the Fillet Manual (F1 is handled by an application-level key filter in manual_window.py so that it never
        # collides with the per-widget F1 explainer shortcuts; the "\t" only prints the key in the menu).
        act_manual = QAction("Fillet &Manual\tF1", self)
        act_manual.setToolTip("Open the Fillet Manual: every explainer, the glossary and the visual keys in one window")
        act_manual.triggered.connect(lambda _c=False: self._show_manual())
        self._act_manual = act_manual
        hm.addAction(act_manual)
        hm.addSeparator()
        act_shortcuts = QAction("&Keyboard shortcuts…", self)
        act_shortcuts.triggered.connect(self._show_shortcuts)
        hm.addAction(act_shortcuts)
        act_settings = QAction("&Settings…", self)
        act_settings.setShortcut(QKeySequence("Ctrl+,"))
        act_settings.triggered.connect(self._show_settings)
        hm.addAction(act_settings)
        act_expl_index = QAction("Explainer &index…", self)           # W41a
        act_expl_index.setToolTip("Plain-language pages for what the interface shows (searchable list)")
        act_expl_index.triggered.connect(self._show_explainer_index)
        self._act_explainer_index = act_expl_index
        hm.addAction(act_expl_index)
        hm.addSeparator()
        act_bug = QAction("Report a &Bug…", self)
        act_bug.triggered.connect(self._show_bug_report)
        hm.addAction(act_bug)
        hm.addSeparator()
        act_about = QAction("&About Fillet", self)
        act_about.triggered.connect(self._show_about)
        hm.addAction(act_about)

    def _build_toolbar(self) -> None:
        tb = QToolBar("Main toolbar")
        tb.setObjectName("main_toolbar")
        tb.setMovable(False)
        tb.setIconSize(QSize(18, 18))
        self.addToolBar(tb)

        btn_open = QPushButton("Open…")
        btn_open.clicked.connect(self.open_db_dialog)
        btn_open.setFixedHeight(26)
        tb.addWidget(btn_open)

        btn_run = QPushButton("Run…")
        btn_run.clicked.connect(lambda: self.open_launch_wizard())
        self._btn_run = btn_run
        btn_run.setFixedHeight(26)
        tb.addWidget(btn_run)

        tb.addSeparator()

        # View mode dropdown — compact single control replaces 6 separate buttons
        tb.addWidget(QLabel(" View: "))
        self._view_mode_combo = QComboBox()
        for label, mode in [
            ("Tree",      "tree"),
            ("☰ List",    "list"),
            # Krona view detached from the GUI for v1 -- see the matching
            # comment above vm.addAction(self._act_data) and
            # project_gui_features_detached_for_v1.md. ("◑ Krona", "krona")
            ("⊞ Data",    "data"),
            ("Analyze",   "analyze"),
            ("◫ Batch",   "batch"),
            ("Dark Taxa", "dark_taxa"),
        ]:
            self._view_mode_combo.addItem(label, mode)
        self._view_mode_combo.setFixedHeight(26)
        self._view_mode_combo.setMinimumWidth(100)
        self._view_mode_combo.setToolTip(
            "Switch the main view.\n"
            "Tree — phylogenetic dendrogram\n"
            "List — sortable top-taxa table\n"
            "Data — full metrics spreadsheet\n"
            "Analyze — interactive charts & statistics\n"
            "Batch — batch pipeline monitor\n"
            "Dark Taxa — screened-but-unclassified taxa"
        )
        self._view_mode_combo.currentIndexChanged.connect(
            lambda i: self._switch_view(self._view_mode_combo.currentData())
        )
        tb.addWidget(self._view_mode_combo)

        # Keep hidden button references so _switch_view stays compatible
        self._btn_list    = QPushButton(); self._btn_list.setVisible(False);    self._btn_list.setCheckable(True)
        self._btn_tree    = QPushButton(); self._btn_tree.setVisible(False);    self._btn_tree.setCheckable(True)
        self._btn_krona   = QPushButton(); self._btn_krona.setVisible(False);   self._btn_krona.setCheckable(True)
        self._btn_data    = QPushButton(); self._btn_data.setVisible(False);    self._btn_data.setCheckable(True)
        self._btn_batch   = QPushButton(); self._btn_batch.setVisible(False);   self._btn_batch.setCheckable(True)
        self._btn_analyze = QPushButton(); self._btn_analyze.setVisible(False); self._btn_analyze.setCheckable(True)

        tb.addSeparator()

        btn_colours = QPushButton("◆ Colours…")
        btn_colours.setFixedHeight(26)
        btn_colours.setToolTip(
            "Colours & theme — customise GUI, tree, chart, sample and tier colours.\n"
            "Full colour picker (wheel, HSV/RGB, hex, alpha). Includes theme switcher."
        )
        btn_colours.clicked.connect(self._show_colours_dialog)
        tb.addWidget(btn_colours)

        tb.addSeparator()

        btn_settings = QPushButton("⚙ Settings")
        btn_settings.setFixedHeight(26)
        btn_settings.setToolTip("Open settings dialog (Ctrl+,)")
        btn_settings.clicked.connect(self._show_settings)
        tb.addWidget(btn_settings)

        tb.addSeparator()

        btn_bug = QPushButton("⚠ Bug…")
        btn_bug.setFixedHeight(26)
        btn_bug.setToolTip(
            "Report a bug or suggest an improvement.\n"
            "Collects your description + session log + system info into a report file."
        )
        btn_bug.clicked.connect(self._show_bug_report)
        tb.addWidget(btn_bug)

        # Theme combo — no longer in main toolbar but kept for programmatic access
        self._theme_tb_combo = QComboBox()
        for tn in THEMES:
            self._theme_tb_combo.addItem(tn, tn)
        self._theme_tb_combo.currentTextChanged.connect(self._on_theme_tb_changed)

    def _on_theme_tb_changed(self, name: str) -> None:
        apply_theme(name)
        tree_style = self._settings.value("display/treeStyle", "Auto (match theme)")
        apply_tree_style(tree_style, name)
        self._settings.setValue("display/theme", name)
        if hasattr(self, "_tree_widget"):
            self._tree_widget.refresh_theme()
        self._emit_theme_changed()

    def _emit_theme_changed(self) -> None:
        """Tell every panel that the app theme changed so it can re-style (W28 light-theme legibility)."""
        self.theme_changed.emit()
        try:   # W55: the Parameters tab's section bands are item brushes (not style sheets): rebuild them
            _pp = getattr(self, "_params_panel", None)
            if _pp is not None and _pp._params:
                _pp.load_params(_pp._params)
        except Exception:
            pass
        try:   # spider widget palette follows the app theme (Dark Navy values reproduce the old constants)
            from .spider_widget import apply_spider_palette
            apply_spider_palette(C_PANEL.name(), C_BORDER.name(), C_TEXT.name(), C_DIM.name())
            _sp = getattr(self, "_spider", None)
            if _sp is None and getattr(self, "_detail_panel", None) is not None:
                _sp = getattr(self._detail_panel, "_spider", None)    # W33: the chart lives in the details panel
            if _sp is not None:
                _sp.refresh_theme()
        except Exception:
            pass
        try:   # W33: every widget style sheet / matplotlib canvas / popup follows the theme (gui/theme_sync.py)
            from . import theme_sync
            theme_sync.install_style_sync()
            theme_sync.resync_all()
        except Exception:
            pass
        for _w in list(self.__dict__.get("_alignment_windows", [])):     # W41a: open large alignment windows
            try:
                _w.refresh_theme()
            except Exception:
                pass
        lp = getattr(self, "_legend_panel", None)
        if lp is not None:
            try:
                lp._render(lp._sample_colors, lp._sample_types)
            except Exception:
                pass
        dt = getattr(self, "_data_table", None)
        if dt is not None:
            try:
                dt._apply_column_colors()    # numeric-cell gradient is baked into the items
            except Exception:
                pass
        for attr, meth in (("_analysis_panel", "update_chart_colours"),):
            w = getattr(self, attr, None)
            if w is not None and hasattr(w, meth):
                try:
                    getattr(w, meth)()
                except Exception:
                    pass
        for attr in ("_cov_panel", "_krona_panel", "_dmg_panel"):
            w = getattr(self, attr, None)
            if w is None:
                continue
            view = getattr(w, "_view", None) or getattr(w, "_plot", None)
            for target in (view, w):
                if target is not None and hasattr(target, "refresh_theme"):
                    try:
                        target.refresh_theme()
                    except Exception:
                        pass
                    break
            else:
                w.update()

    def _show_colours_dialog(self) -> None:
        from .colours_dialog import ColoursDialog
        dlg = ColoursDialog(self)
        dlg.applied.connect(self._on_colours_applied)
        dlg.exec()

    def _on_colours_applied(self) -> None:
        if hasattr(self, "_tree_widget"):
            self._tree_widget.refresh_theme()
        if hasattr(self, "_analysis_panel"):
            self._analysis_panel.update_chart_colours()
        self._emit_theme_changed()     # W33: custom colours reach the spider, panels and popups too

    def _build_toolbar2(self) -> None:
        tb2 = QToolBar("Tree toolbar")
        tb2.setObjectName("tree_toolbar")
        tb2.setMovable(False)
        tb2.setIconSize(QSize(18, 18))
        self.addToolBar(tb2)

        # Rank filter (expand/collapse/fit are in the floating overlay d-pad)
        tb2.addWidget(QLabel(" Rank: "))
        self._rank_combo = QComboBox()
        self._rank_combo.addItems(["all", "order", "family", "genus", "species"])
        self._rank_combo.setCurrentText("family")
        self._rank_combo.currentTextChanged.connect(self._on_rank_filter)
        self._rank_combo.setFixedHeight(26)
        self._rank_combo.setToolTip(
            "Collapse tree to show nodes at this rank and above.\n"
            "'all' = show every node; 'family' = collapse below family level."
        )
        tb2.addWidget(self._rank_combo)
        attach_explainer(self._rank_combo, "toolbar.rank_clade", base_tooltip=self._rank_combo.toolTip())   # W41a

        # Clade filter
        tb2.addWidget(QLabel(" Clade: "))
        self._clade_combo = QComboBox()
        _clade_items = [
            ("All",         None),
            ("Bacteria",    2),
            ("Archaea",     2157),
            ("Eukaryota",   2759),
            ("→ Animals",   33208),
            ("→ Plants",    33090),
            ("→ Fungi",     4751),
            ("Viruses",     10239),
        ]
        for label, taxid in _clade_items:
            self._clade_combo.addItem(label, taxid)
        self._clade_combo.currentIndexChanged.connect(self._on_clade_filter)
        self._clade_combo.setFixedHeight(26)
        self._clade_combo.setToolTip(
            "Focus the tree on a specific clade.\n"
            "All nodes outside that clade are collapsed.\n"
            "Works together with the Rank filter."
        )
        tb2.addWidget(self._clade_combo)
        attach_explainer(self._clade_combo, "toolbar.rank_clade", base_tooltip=self._clade_combo.toolTip())   # W41a

        # Support filter
        # Evidence filter: minimum evidence tier (the six tier symbols) + a settings window with a minimum read count.
        # Replaces the old "Min. support" levels combo (default Confident, which silently hid taxa on open).
        # _support_key is what remains of it: only the "Flagged only" preset still uses a support level.
        self._support_key = "all"
        from .evidence_filter import EvidenceFilterWindow, EvidenceTierStrip
        tb2.addWidget(QLabel(" Min. tier: "))
        self._tier_strip = EvidenceTierStrip(cell=20)
        self._tier_strip.max_tier_changed.connect(lambda t: self._set_evidence_filter(max_tier=t))
        tb2.addWidget(self._tier_strip)
        self._btn_evidence = QPushButton("Filter…")
        self._btn_evidence.setFixedHeight(26)
        self._btn_evidence.setToolTip("Set the minimum evidence tier and minimum read count (direct or cumulative) shown.")
        self._btn_evidence.clicked.connect(self._show_evidence_filter_window)
        tb2.addWidget(self._btn_evidence)
        self._evidence_window = EvidenceFilterWindow(self)
        self._evidence_window.changed.connect(
            lambda t, r, b: self._set_evidence_filter(max_tier=t, min_reads=r, basis=b))
        self._evidence_state = (6, 0, "direct")          # (weakest tier shown, minimum reads, "direct" | "cumulative")
        self._support_explainer_btn = ExplainerButton("toolbar.evidence_filter")
        tb2.addWidget(self._support_explainer_btn)

        tb2.addSeparator()

        # Search
        self._search_box = QLineEdit()
        self._search_box.setPlaceholderText("Search…")
        self._search_box.setFixedWidth(150)
        self._search_box.setFixedHeight(26)
        self._search_box.setToolTip(
            "Search taxa by name or taxid.\n"
            "Type to highlight matching nodes; Enter to jump to next match."
        )
        self._search_box.textChanged.connect(self._on_search)
        self._search_box.returnPressed.connect(self._on_search_enter)
        tb2.addWidget(self._search_box)

        tb2.addSeparator()

        # Display options button (opens _TreeOptionsPanel)
        self._btn_display_opts = QPushButton("◈ Display…")
        self._btn_display_opts.setFixedHeight(26)
        self._btn_display_opts.setToolTip(
            "Tree visual options: layout, node shape, color, labels, norm, scale,\n"
            "rounded branches, min reads/damage filters"
        )
        self._btn_display_opts.clicked.connect(self._show_display_opts)
        tb2.addWidget(self._btn_display_opts)

        # Presets dropdown
        self._btn_presets = QPushButton("★ Presets▾")
        self._btn_presets.setFixedHeight(26)
        self._btn_presets.setToolTip("Apply a filter preset")
        self._btn_presets.clicked.connect(self._show_presets_menu)
        tb2.addWidget(self._btn_presets)
        attach_explainer(self._btn_presets, "selection.presets", base_tooltip=self._btn_presets.toolTip())   # W41a

        # Export dropdown
        self._btn_export = QPushButton("↗ Export▾")
        self._btn_export.setFixedHeight(26)
        self._btn_export.setToolTip("Export tree data or image")
        self._btn_export.clicked.connect(self._show_export_menu)
        tb2.addWidget(self._btn_export)
        attach_explainer(self._btn_export, "export.theme", base_tooltip=self._btn_export.toolTip())   # W41a

        tb2.addSeparator()

        # ☰ Selection menu — quick multi-select options
        self._btn_sel_menu = QPushButton("☰ Select▾")
        self._btn_sel_menu.setFixedHeight(26)
        self._btn_sel_menu.setToolTip("Quick selection: top taxa by reads, clear, save/load")
        self._btn_sel_menu.clicked.connect(self._show_selection_menu)
        tb2.addWidget(self._btn_sel_menu)
        attach_explainer(self._btn_sel_menu, "selection.presets", base_tooltip=self._btn_sel_menu.toolTip())   # W41a

        tb2.addSeparator()

        # ⚙ Tools menu — consolidates tips, shortcuts, redraw, compare (frees toolbar space)
        self._btn_tree_tools = QPushButton("⚙ Tools▾")
        self._btn_tree_tools.setFixedHeight(26)
        self._btn_tree_tools.setToolTip(
            "Tree tools: tips toggle, keyboard shortcut overlay, redraw, compare samples"
        )
        self._btn_tree_tools.clicked.connect(self._show_tree_tools_menu)
        tb2.addWidget(self._btn_tree_tools)

        # Hidden tips button kept for programmatic toggling / settings restore
        self._tips_btn = QPushButton("? Tips")
        self._tips_btn.setVisible(False)
        self._tips_btn.setCheckable(True)
        self._tips_btn.setChecked(True)
        self._tips_btn.clicked.connect(self._on_tips_toggled)

        tb2.addSeparator()

        # Subtree focus indicator — hidden by default
        self._focus_label = QLabel("  Subtree view  ")
        self._focus_label.setStyleSheet(
            "color: #00e5ff; font-weight: bold; background: #1a3a3a; "
            "border-radius: 4px; padding: 0 4px;"
        )
        self._focus_label.setToolTip("Subtree focus active. Right-click → Return to full tree.")
        self._focus_label.setVisible(False)
        tb2.addWidget(self._focus_label)

        self._btn_clear_focus = QPushButton("Full tree")
        self._btn_clear_focus.setFixedHeight(26)
        self._btn_clear_focus.setToolTip("Return to full tree (clear subtree focus)")
        self._btn_clear_focus.setStyleSheet("color: #00e5ff;")
        self._btn_clear_focus.setVisible(False)
        self._btn_clear_focus.clicked.connect(self._clear_tree_focus)
        tb2.addWidget(self._btn_clear_focus)

        # Initialize the floating panels (hidden)
        self._display_opts_panel = _TreeOptionsPanel(self, self)
        self._compare_panel_widget = _ComparePanel(self, self)

        # Reference combos used by restore/save — point to panel's internal combos
        self._layout_combo      = self._display_opts_panel._layout_combo
        self._node_display_combo = self._display_opts_panel._shape_combo
        self._color_by_combo    = self._display_opts_panel._color_combo
        self._label_mode_combo  = self._display_opts_panel._labels_combo
        self._norm_combo        = self._display_opts_panel._norm_combo
        self._scale_combo       = self._display_opts_panel._scale_combo
        self._count_combo         = self._display_opts_panel._count_combo
        self._label_filter_combo  = self._display_opts_panel._label_filter_combo
        self._min_reads_spin      = self._display_opts_panel._min_reads_spin
        self._min_damage_spin   = self._display_opts_panel._min_damage_spin
        self._cmp_a_combo       = self._compare_panel_widget._cmp_a_combo
        self._cmp_b_combo       = self._compare_panel_widget._cmp_b_combo
        self._cmp_btn           = self._compare_panel_widget._cmp_btn

    def _on_tips_toggled(self, checked: bool) -> None:
        if hasattr(self, '_detail_panel'):
            self._detail_panel.set_tips_enabled(checked)

    def _show_display_opts(self) -> None:
        if self._display_opts_panel.isVisible():
            self._display_opts_panel.hide()
        else:
            self._display_opts_panel.show_near(self._btn_display_opts)

    def _show_compare_panel(self) -> None:
        if self._compare_panel_widget.isVisible():
            self._compare_panel_widget.hide()
        else:
            self._compare_panel_widget.show_near(self._btn_tree_tools)

    # ── Evidence-tier / minimum-read display filter (toolbar) ──────────────────────────────────────────────
    def _show_evidence_filter_window(self) -> None:
        win = self._evidence_window
        win.set_state(*self._evidence_state)
        win.show_near(self._btn_evidence)

    def evidence_filter(self) -> tuple:
        """(weakest tier shown, minimum reads, "direct" | "cumulative"); (6, 0, ...) shows everything."""
        return self._evidence_state

    def _set_evidence_filter(self, max_tier=None, min_reads=None, basis=None, persist: bool = True) -> None:
        """Set the display filter, sync the toolbar strip + window, apply to the tree and list, and remember it."""
        from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads, is_active, summary_text
        t0, r0, b0 = self._evidence_state
        mt = t0 if max_tier is None else clean_max_tier(max_tier)
        mr = r0 if min_reads is None else clean_min_reads(min_reads)
        bs = b0 if basis is None else clean_basis(basis)
        self._evidence_state = (mt, mr, bs)
        self._tier_strip.set_max_tier(mt)
        self._evidence_window.set_state(mt, mr, bs)
        active = is_active(mt, mr)
        self._btn_evidence.setText("Filter… ●" if active else "Filter…")
        self._btn_evidence.setToolTip("Showing: " + summary_text(mt, mr, bs) + ". Click to change the minimum tier and read count.")
        if persist:
            s = self._settings
            s.setValue("filter/evidenceMaxTier", mt)
            s.setValue("filter/minReads", mr)
            s.setValue("filter/minReadsBasis", bs)
            s.sync()
        self._apply_evidence_filter()
        if persist:
            self._status_label.setText("Display filter: " + summary_text(mt, mr, bs))

    def _with_filter_note(self, widget):
        """Wrap a view in a container with a one-line 'Filter active' note above it (hidden while no tier / read filter is
        set).  Top Taxa, Data and Analyze still list every taxon; only the tree and the Top Taxa list obey the filter."""
        from qtpy.QtWidgets import QLabel, QVBoxLayout, QWidget
        box = QWidget()
        lay = QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        note = QLabel("")
        note.setWordWrap(True)
        note.setVisible(False)
        note.setObjectName("filterActiveNote")
        note.setStyleSheet("QLabel#filterActiveNote { background: #3a2f12; color: #f2d98a; padding: 3px 8px; font-size: 9pt; }")
        lay.addWidget(note)
        lay.addWidget(widget, 1)
        if not hasattr(self, "_filter_notes"):
            self._filter_notes = []
        self._filter_notes.append((widget, note))
        return box

    def _update_filter_notes(self) -> None:
        from .evidence_filter import is_active, summary_text
        mt, mr, bs = self._evidence_state
        active = is_active(mt, mr)
        for widget, note in getattr(self, "_filter_notes", []):
            if widget is self._top_table:
                text = "Filter active: " + summary_text(mt, mr, bs) + ". Taxa that do not pass are hidden from this list."
            else:
                text = ("Filter active: " + summary_text(mt, mr, bs) + ". This view still lists every taxon; "
                        "the filter applies to the tree and Top Taxa only.")
            note.setText(text)
            note.setVisible(active)

    def _apply_evidence_filter(self) -> None:
        """Push the current filter into the views that list taxa (tree + list view)."""
        self._update_filter_notes()
        mt, mr, bs = self._evidence_state
        self._top_table.set_evidence_filter(mt, mr, bs)
        if getattr(self, "_analysis_panel", None) is not None:
            self._analysis_panel.set_evidence_filter(mt, mr, bs)       # Community mode follows the toolbar filter
        if self._tree_data is not None:
            self._tree_widget.set_evidence_filter(mt, mr, bs)
            self._update_legend_badge_counts()
            self._apply_tree_filters()          # the rebuilt scene forgets rank / clade collapse

    def _set_support_key(self, key: str) -> None:
        """Internal support level (only the Flagged preset uses anything but 'all')."""
        self._support_key = key
        self._top_table.set_support_filter(key)
        self._tree_widget.set_support_filter(key)

    def _show_presets_menu(self) -> None:
        from qtpy.QtWidgets import QMenu
        menu = QMenu(self)
        from .evidence_filter import EVIDENCE_PRESETS, preset_label, preset_tooltip
        for _key, _mt, _mr in EVIDENCE_PRESETS:          # the six-tier presets (one naming scheme with the Select menu)
            _a = menu.addAction(preset_label(_key), lambda _c=False, k=_key: self._preset_evidence(k))
            _a.setToolTip(preset_tooltip(_key))
        menu.setToolTipsVisible(True)
        menu.addSeparator()
        menu.addAction("Damaged only (≥0.10)", self._preset_damaged)
        menu.addAction("Flagged only",         self._preset_flagged)
        menu.addSeparator()
        menu.addAction("Reset all filters",    self._preset_reset)
        menu.exec(self._btn_presets.mapToGlobal(
            QPoint(0, self._btn_presets.height())
        ))

    def _show_export_menu(self) -> None:
        from qtpy.QtWidgets import QMenu
        menu = QMenu(self)
        menu.addAction("Export taxa as CSV…", self.export_csv)
        menu.addAction("Export tree as PNG / SVG…", self._export_tree_png)
        menu.addSeparator()
        from ..export_theme import get_export_theme, set_export_theme
        _dark = menu.addAction("Export figures on a dark background (default: white)")
        _dark.setCheckable(True)
        _dark.setChecked(get_export_theme() == "dark")
        _dark.setToolTip("Background of every exported figure (tree, charts, coverage, Krona, damage, "
                         "HTML report). Remembered; shared by all export buttons.")
        _dark.toggled.connect(lambda on: set_export_theme("dark" if on else "light"))
        menu.addSeparator()
        menu.addAction("About export themes",
                       lambda: ExplainerHub.instance().show("export.theme", near=self._btn_export))   # W41a
        menu.exec(self._btn_export.mapToGlobal(
            QPoint(0, self._btn_export.height())
        ))

    def _toggle_shortcuts_overlay(self) -> None:
        if hasattr(self, '_tree_widget'):
            self._tree_widget.toggle_shortcuts_overlay()

    def _build_central(self) -> None:
        from .tree_graphics import TaxonGraphicsTree
        from .krona_panel import KronaPanel

        self._stack = QStackedWidget()
        self._stack.setMinimumWidth(80)   # allow right dock to expand far left
        self.setCentralWidget(self._stack)

        self._top_table = TopTaxaTable()
        self._top_table.node_selected.connect(self._on_node_selected)
        self._top_table.show_in_tree_requested.connect(self._show_taxid_in_tree)
        self._top_table.extract_requested.connect(lambda t: self.extract_reads_for_taxids([t]))
        self._top_table.open_alignment_requested.connect(self.open_large_alignment_window)     # W41a
        self._stack.addWidget(self._with_filter_note(self._top_table))   # 0

        self._tree_widget = TaxonGraphicsTree()
        self._tree_widget.node_selected.connect(self._on_node_selected)
        self._tree_widget.selection_cleared.connect(self._on_selection_cleared)
        self._tree_widget.extract_requested.connect(self.extract_reads_for_taxids)
        self._tree_widget.mark_changed.connect(self._on_mark_changed)
        self._tree_widget.user_tier_requested.connect(self._on_user_tier_requested)
        self._tree_widget.multi_selection_changed.connect(self._on_multi_selection_changed)
        self._tree_widget.subtree_focus_changed.connect(self._on_subtree_focus_changed)
        self._tree_widget.show_in_list_requested.connect(self._show_taxid_in_list)
        self._tree_widget.rerun_requested.connect(self.run_analysis_dialog)
        self._tree_widget.reclassify_requested.connect(self.reclassify_subtree_dialog)
        self._tree_widget.open_alignment_requested.connect(self.open_large_alignment_window)     # W41a
        self._tree_widget.bookmark_requested.connect(
            lambda tid, nm: self._bookmarks_panel.add_bookmark(tid, nm)
        )
        self._stack.addWidget(self._tree_widget)  # 1

        self._krona_panel = KronaPanel()
        self._krona_panel.node_selected.connect(self._on_node_selected)
        self._krona_panel.show_in_tree_requested.connect(self._show_taxid_in_tree)
        self._stack.addWidget(self._krona_panel)  # 2

        # Welcome screen shown before any DB is loaded
        self._welcome = QWidget()
        _wl = QVBoxLayout(self._welcome)
        _wl.setAlignment(Qt.AlignCenter)
        _icon_path = Path(__file__).parent / "resources" / "fillet_app_splash_simple-web.png"
        if not _icon_path.exists():
            _icon_path = Path(__file__).parent / "resources" / "fillet_app_icon_simple-web.png"
        if not _icon_path.exists():
            _icon_path = Path(__file__).parent / "resources" / "splash.png"
        if _icon_path.exists():
            _raw_pm = QPixmap(str(_icon_path))
            # Banner image is wide — scale to fill width, cap height at 220px
            _spm = _raw_pm.scaledToHeight(220, Qt.SmoothTransformation)
            _slbl = QLabel()
            _slbl.setPixmap(_spm)
            _slbl.setAlignment(Qt.AlignCenter)
            _wl.addWidget(_slbl)
        self._welcome_hint = QLabel(
            "<p style='color:#7890a0; font-size:13pt; text-align:center;'>"
            "Drop a <code style='color:#3498e0;'>.fillet</code> file here,<br>"
            "or use <b>File → Open</b> to load results.</p>"
        )
        self._welcome_hint.setAlignment(Qt.AlignCenter)
        self._welcome_hint.setWordWrap(True)
        _wl.addWidget(self._welcome_hint)
        self._welcome_open_btn = QPushButton("Load sample(s)…")
        self._welcome_open_btn.setFixedWidth(180)
        self._welcome_open_btn.setFixedHeight(32)
        self._welcome_open_btn.clicked.connect(self.open_db_dialog)
        _wl.addWidget(self._welcome_open_btn, 0, Qt.AlignCenter)

        # Loading state (hidden until a DB is being loaded)
        self._welcome_loading_label = QLabel("")
        self._welcome_loading_label.setAlignment(Qt.AlignCenter)
        self._welcome_loading_label.setStyleSheet("color: #7890a0; font-size: 11pt;")
        self._welcome_loading_label.hide()
        _wl.addWidget(self._welcome_loading_label)

        self._stack.addWidget(self._welcome)  # 3

        self._batch_panel = BatchStatusPanel()
        self._stack.addWidget(self._batch_panel)  # 4

        self._data_table = TaxaDataTable()
        self._data_table.node_selected.connect(self._on_node_selected)
        self._stack.addWidget(self._with_filter_note(self._data_table))   # 5

        from .analysis_panel import AnalysisPanel
        self._analysis_panel = AnalysisPanel()
        self._analysis_panel.set_evidence_state_provider(lambda: self._evidence_state)
        self._analysis_panel.load_started.connect(lambda: self._loading_start("Loading…"))
        self._analysis_panel.load_finished.connect(lambda: self._loading_done())
        if getattr(self._analysis_panel, "_simulation_panel", None) is not None:
            self._analysis_panel._simulation_panel.explorer_requested.connect(
                self._open_simulation_explorer
            )
        self._stack.addWidget(self._with_filter_note(self._analysis_panel))  # 6

        # Dark Taxa used to be a permanent left-dock tab (front-and-center
        # real estate for a panel Tyler said "isn't that important... doesn't
        # need to take up key front page space", 2026-07-24) -- moved into
        # the same view-switcher stack as List/Tree/Krona/Batch/Data/Analyze
        # instead. Created here (not in _build_docks(), which now runs after
        # this method) so it can be added to the stack immediately.
        self._dark_taxid_panel = DarkTaxidPanel()
        self._stack.addWidget(self._dark_taxid_panel)  # 7

        self._stack.setCurrentIndex(3)  # start on welcome screen

    def _build_docks(self) -> None:
        from .alignment_panel import AlignmentViewerPanel
        from .coverage_panel import CoveragePanel
        from .damage_panel import DamagePanel
        from .auth_panel import AuthenticationPanel
        from .selection_panel import SelectionPanel

        self._sample_dock = QDockWidget("Samples", self)
        self._sample_dock.setObjectName("dock_samples")
        self._sample_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._sample_filter = SampleFilterPanel()
        self._sample_filter.filter_changed.connect(self._filter_refresh_timer.start)
        self._filter_refresh_timer.timeout.connect(self._refresh_views)
        self._sample_filter.types_changed.connect(self._on_sample_types_changed)
        self._sample_dock.setWidget(self._sample_filter)
        _sample_title = _DockTitleBar(
            "Samples", self._sample_dock, side="left",
            shortcut_hint="Ctrl+Shift+K"
        )
        self._sample_dock.setTitleBarWidget(_sample_title)
        self._sample_dock.visibilityChanged.connect(
            lambda v: getattr(self, "_act_sample_dock", None)
            and self._act_sample_dock.setChecked(v)
        )
        self.addDockWidget(Qt.LeftDockWidgetArea, self._sample_dock)

        self._detail_dock = QDockWidget("Taxon details", self)
        self._detail_dock.setObjectName("dock_taxon_details")
        self._detail_dock.setAllowedAreas(
            Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea | Qt.BottomDockWidgetArea
        )
        self._detail_panel = TaxonDetailPanel()
        self._detail_panel.navigate_requested.connect(self._show_taxid_in_tree)

        # Wrap detail panel and top-taxa panel in a tab widget
        from .top_taxa_panel import TopTaxaPanel
        self._top_taxa_panel = TopTaxaPanel()
        self._top_taxa_panel.navigate_requested.connect(self._show_taxid_in_tree)

        from .assembly_panel import AssemblyPanel
        self._assembly_panel = AssemblyPanel()
        self._assembly_panel.load_started.connect(lambda: self._loading_start("Loading assembly candidates…"))
        self._assembly_panel.load_finished.connect(lambda: self._loading_done())
        self._assembly_panel.taxon_selected.connect(self._show_taxid_in_tree)

        self._detail_tabs = _CappedHintTabs()
        self._detail_tabs.setTabPosition(QTabWidget.North)
        self._detail_tabs.setStyleSheet(
            "QTabBar::tab { font-size: 8pt; padding: 3px 8px; }"
            "QTabBar::tab:selected { color: #50c86a; }"
        )
        self._detail_tabs.addTab(self._detail_panel, "Details")
        self._detail_tabs.addTab(self._with_filter_note(self._top_taxa_panel), "Top Taxa")
        self._detail_tabs.addTab(self._assembly_panel, "Assembly")
        self._software_panel = SoftwareVersionsPanel()
        self._detail_tabs.addTab(self._software_panel, "Software")
        self._params_panel = PipelineParamsPanel()
        self._detail_tabs.addTab(self._params_panel, "Parameters")
        self._detail_tabs.currentChanged.connect(self._on_detail_tab_changed)

        _detail_title = _DockTitleBar(
            "Taxon details", self._detail_dock, side="right",
            shortcut_hint="Ctrl+Shift+D"
        )
        self._detail_dock.setTitleBarWidget(_detail_title)
        self._detail_dock.visibilityChanged.connect(
            lambda v: getattr(self, "_act_detail_dock", None)
            and self._act_detail_dock.setChecked(v)
        )
        self._detail_dock.setWidget(self._detail_tabs)
        self.addDockWidget(Qt.RightDockWidgetArea, self._detail_dock)
        self._detail_dock.setVisible(True)
        self._detail_dock.setMinimumWidth(200)

        self._aln_panel = AlignmentViewerPanel()
        self._cov_panel = CoveragePanel()
        self._dmg_panel = DamagePanel()
        self._dmg_panel.set_sample_colors(self._sample_colors)
        self._auth_panel = AuthenticationPanel()
        # W62: profile plots / multi-taxon view read the open file's payload tree; a click on a point selects the taxon
        self._auth_panel.set_profile_source(lambda: getattr(self, "_tree_data", None))
        self._auth_panel.taxonSelected.connect(self._show_taxid_in_tree)
        self.theme_changed.connect(self._auth_panel.refresh_theme)

        self._bottom_bar = _BottomInspectorBar()
        self._bottom_bar.set_panels(self._aln_panel, self._cov_panel, self._dmg_panel,
                                    self._auth_panel)
        self._aln_panel.load_finished.connect(lambda: self._on_panel_done("aln"))
        self._cov_panel.load_finished.connect(lambda: self._on_panel_done("cov"))
        self._dmg_panel.load_started.connect(self._on_dmg_load_started)
        self._dmg_panel.load_finished.connect(lambda: self._on_panel_done("dmg"))
        self._dmg_panel.terminus_ready.connect(self._on_terminus_ready)
        # Panel progress → combined progress bar
        self._panel_progress: dict = {}
        self._panels_expected: set = set()   # panels started in current load batch
        self._panels_done: set = set()       # panels that have signalled finished
        # Weights: dmg is much slower (2×n_samples steps) so counts 60%, aln+cov 20% each
        self._panel_weights = {"aln": 0.20, "cov": 0.20, "dmg": 0.60}
        self._aln_panel.progress.connect(lambda c, t: self._on_panel_progress("aln", c, t))
        self._cov_panel.progress.connect(lambda c, t: self._on_panel_progress("cov", c, t))
        self._dmg_panel.progress.connect(lambda c, t: self._on_panel_progress("dmg", c, t))
        self._bottom_bar.load_requested.connect(self._on_inspector_load)
        self._bottom_bar.load_aln_requested.connect(self._on_inspector_load_aln)
        self._bottom_bar.load_cov_requested.connect(self._on_inspector_load_cov)
        self._bottom_bar.load_dmg_requested.connect(self._on_inspector_load_dmg)
        self._bottom_bar.open_large_alignment_requested.connect(self.open_large_alignment_window)   # W41a
        self._bottom_bar.expand_requested.connect(self._on_inspector_expand)
        self._bottom_bar.shrink_requested.connect(self._on_inspector_shrink)
        self._bottom_bar.collapse_requested.connect(self._on_inspector_collapse)
        self._bottom_bar.grow_requested.connect(self._on_inspector_grow)
        self._bottom_bar.overlay_nodes_changed.connect(self._on_overlay_visibility_changed)
        # W60: tabs auto-load their small default set; selecting another node refreshes only the visible tab
        self._tab_keys: dict = {}
        self._bottom_refresh_timer = QTimer(self)
        self._bottom_refresh_timer.setSingleShot(True)
        self._bottom_refresh_timer.setInterval(250)
        self._bottom_refresh_timer.timeout.connect(self._bottom_refresh_now)
        self._bottom_bar.tab_shown.connect(self._on_bottom_tab_shown)
        self._bottom_bar.selection_changed.connect(self._on_bottom_selection_changed)
        self._bottom_bar.reload_tab_requested.connect(self._reload_bottom_tab)
        self._bottom_bar.load_entire_requested.connect(self._load_entire_bottom_tab)
        # 2026-12-07: node-click loading policy (Always / Ask / Manual) + Stop/Start + large-load guard
        from . import nodeclick_load as _ncl
        self._bottom_load_mode: str = _ncl.read_mode(self._settings)
        self._bottom_large_reads: int = _ncl.read_large_threshold(self._settings)
        self._bottom_declined: dict = {}      # tab idx -> key the user answered "Not now" / Cancel to
        self._bottom_stopped: dict = {}       # tab idx -> key whose load the user stopped
        self._bottom_bar.state_strip.set_mode(self._bottom_load_mode)
        self._bottom_bar.state_strip.modeChanged.connect(self.set_bottom_load_mode)
        self._bottom_bar.state_strip.loadRequested.connect(self._bottom_load_button)
        self._bottom_bar.state_strip.startRequested.connect(self._bottom_load_button)
        self._bottom_bar.state_strip.stopRequested.connect(self._bottom_stop_button)
        _ab = self._bottom_bar.ask_bar
        _ab.loadClicked.connect(lambda: self._bottom_ask_answer("load"))
        _ab.notNowClicked.connect(lambda: self._bottom_ask_answer("not_now"))
        _ab.alwaysClicked.connect(lambda: self._bottom_ask_answer("always"))
        _ab.manualClicked.connect(lambda: self._bottom_ask_answer("manual"))
        _ab.cappedClicked.connect(lambda: self._bottom_ask_answer("capped"))
        _ab.cancelClicked.connect(lambda: self._bottom_ask_answer("cancel"))
        self._bottom_bar.tab_shown.connect(lambda _i: self._bottom_update_state())
        self._top_taxa_panel.set_load_policy(lambda: self._bottom_load_mode, self._bottom_large_reads)

        # Multi-node overlay state: [(taxid, name, hex_color)]
        self._overlay_groups: List[Tuple] = []
        self._overlay_colors: Dict[str, str] = {}   # taxid → hex_color

        self._inspect_dock = QDockWidget("Inspector", self)
        self._inspect_dock.setObjectName("dock_inspector")
        self._inspect_dock.setAllowedAreas(Qt.BottomDockWidgetArea)
        # No DockWidgetFloatable: this dock must never be torn off into its own
        # window (it can be dragged to a second monitor and then fail to
        # reattach on the next launch, appearing lost/detached).
        self._inspect_dock.setFeatures(
            QDockWidget.DockWidgetClosable | QDockWidget.DockWidgetMovable
        )
        self._inspect_dock.setWidget(self._bottom_bar)
        self._inspect_dock.setTitleBarWidget(QWidget())   # hide the default title bar
        self.addDockWidget(Qt.BottomDockWidgetArea, self._inspect_dock)
        self._inspect_dock.setVisible(False)
        self._inspect_dock.visibilityChanged.connect(self._act_inspect_dock.setChecked)

        self._legend_dock = QDockWidget("Legend", self)
        self._legend_dock.setObjectName("dock_legend")
        self._legend_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._legend_panel = ColorLegendPanel()
        self._legend_panel.set_settings(self._settings)     # persists legend/showAllEntries
        self._init_node_size_legend()                       # node-size key + scale slider + mode selector
        self._init_legend_colour_by()                       # "Colour tree by" selector, synced with Display, Color by
        self._legend_dock.setWidget(self._legend_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._legend_dock)
        self.tabifyDockWidget(self._sample_dock, self._legend_dock)

        self._metadata_dock = QDockWidget("Metadata", self)
        self._metadata_dock.setObjectName("dock_metadata")
        self._metadata_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._metadata_panel = MetadataPanel()
        self._metadata_dock.setWidget(self._metadata_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._metadata_dock)
        self.tabifyDockWidget(self._legend_dock, self._metadata_dock)

        from .simulation_panel import SimulationSummaryPanel
        self._sim_summary_dock = QDockWidget("Simulation Summary", self)
        self._sim_summary_dock.setObjectName("dock_simulation_summary")
        self._sim_summary_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._sim_summary_panel = SimulationSummaryPanel()
        self._sim_summary_panel.load_started.connect(lambda: self._loading_start("Loading simulation summary…"))
        self._sim_summary_panel.load_finished.connect(lambda: self._loading_done())
        self._sim_summary_panel.explorer_requested.connect(self._open_simulation_explorer)
        self._sim_summary_dock.setWidget(self._sim_summary_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._sim_summary_dock)
        self.tabifyDockWidget(self._metadata_dock, self._sim_summary_dock)

        self._lookup_dock = QDockWidget("Organism Lookup", self)
        self._lookup_dock.setObjectName("dock_organism_lookup")
        self._lookup_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._lookup_panel = OrganismLookupPanel()
        self._lookup_dock.setWidget(self._lookup_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._lookup_dock)
        self.tabifyDockWidget(self._legend_dock, self._lookup_dock)
        self._lookup_dock.setVisible(False)
        self._lookup_dock.visibilityChanged.connect(self._act_lookup_dock.setChecked)

        self._bookmarks_dock = QDockWidget("Bookmarks", self)
        self._bookmarks_dock.setObjectName("dock_bookmarks")
        self._bookmarks_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._bookmarks_panel = BookmarkPanel()
        self._bookmarks_panel.navigate_requested.connect(self._show_taxid_in_tree)
        self._bookmarks_dock.setWidget(self._bookmarks_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._bookmarks_dock)
        self.tabifyDockWidget(self._lookup_dock, self._bookmarks_dock)
        self._bookmarks_dock.setVisible(False)
        self._bookmarks_dock.visibilityChanged.connect(self._act_bookmarks_dock.setChecked)

        # Dark Taxa is a view-stack page now (see _build_central()), not a
        # dock -- only the loading-indicator wiring belongs here, on the
        # already-created panel instance.
        self._dark_taxid_panel.load_started.connect(lambda: self._loading_start("Loading dark taxa…"))
        self._dark_taxid_panel.load_finished.connect(lambda: self._loading_done())

        # Selection panel dock
        self._sel_panel_dock = QDockWidget("Selection", self)
        self._sel_panel_dock.setObjectName("dock_selection")
        self._sel_panel_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        self._sel_panel = SelectionPanel()
        self._sel_panel.set_settings(self._settings)
        self._sel_panel.selection_changed.connect(self._tree_widget.set_multi_selection)
        self._sel_panel.save_requested.connect(self._on_sel_panel_save)
        self._sel_panel.load_requested.connect(self._load_named_selection)
        self._sel_panel_dock.setWidget(self._sel_panel)
        self.addDockWidget(Qt.LeftDockWidgetArea, self._sel_panel_dock)
        self.tabifyDockWidget(self._bookmarks_dock, self._sel_panel_dock)
        self._sel_panel_dock.setVisible(False)
        self._sel_panel_dock.visibilityChanged.connect(self._act_sel_panel.setChecked)

        self._detail_dock.visibilityChanged.connect(self._act_detail_dock.setChecked)

        # Wire up the logging handler → standalone terminal log window
        self._log_emitter = _LogSignalEmitter()
        self._log_handler = _GuiLogHandler(self._log_emitter)
        self._log_handler.setLevel(_logging.INFO)  # default: INFO for normal use
        _logging.getLogger().addHandler(self._log_handler)
        self._log_emitter.new_html.connect(self.log_window.append_html)
        # Level toggle in the log window adjusts handler level in real-time
        self.log_window.level_changed.connect(self._log_handler.setLevel)

        self.setTabPosition(Qt.LeftDockWidgetArea, QTabWidget.North)
        self.setTabPosition(Qt.RightDockWidgetArea, QTabWidget.North)
        self._sample_dock.raise_()  # keep Samples tab on top by default

    def _build_statusbar(self) -> None:
        sb = self.statusBar()
        sb.setSizeGripEnabled(False)

        # Single container spans the full status bar so we can control alignment.
        _sb_container = QWidget()
        _sb_lay = QHBoxLayout(_sb_container)
        _sb_lay.setContentsMargins(6, 0, 6, 0)
        _sb_lay.setSpacing(6)

        self._status_label = QLabel("No database loaded")
        self._status_label.setStyleSheet("font-size: 8pt;")
        self._status_label.setToolTip(
            "Currently loaded database — file path, number of samples, and read count."
        )
        _sb_lay.addWidget(self._status_label, 0)  # left-anchored, no stretch

        # 1.1.1: unobtrusive, dismissible hint when the open file has no GUI cache (probe runs off-thread)
        from .gui_cache_hint import GuiCacheHint
        self._cache_hint = GuiCacheHint(self)
        _sb_lay.addWidget(self._cache_hint, 0)

        _sb_lay.addStretch(1)  # equal-stretch spacer left of loading widget

        # ── Loading indicator (centered in status bar) ──────────────────────
        self._loading_widget = QWidget()
        _lw_lay = QHBoxLayout(self._loading_widget)
        _lw_lay.setContentsMargins(0, 0, 0, 0)
        _lw_lay.setSpacing(4)

        self._loading_lbl = QLabel()
        self._loading_lbl.setStyleSheet("color: #90caf9; font-size: 8pt;")
        self._loading_lbl.setMinimumWidth(110)
        self._loading_lbl.setMaximumWidth(300)
        _lw_lay.addWidget(self._loading_lbl)

        self._progress = QProgressBar()
        self._progress.setFixedWidth(240)
        self._progress.setFixedHeight(14)
        self._progress.setTextVisible(True)
        self._progress.setFormat("%p%")
        self._progress.setToolTip(
            "Progress indicator for database loading, merging, and export operations."
        )
        self._progress.setStyleSheet(
            "QProgressBar { border: 1px solid #2a4060; border-radius: 4px; "
            "               background: #0d1220; color: #dde8f0; font-size: 8pt; }"
            "QProgressBar::chunk { background: qlineargradient(x1:0, y1:0, x2:1, y2:0, "
            "                      stop:0 #1565c0, stop:1 #4fc3f7); border-radius: 3px; }"
        )
        _lw_lay.addWidget(self._progress)

        self._eta_lbl = QLabel()
        self._eta_lbl.setStyleSheet("color: #7890a0; font-size: 8pt;")
        self._eta_lbl.setFixedWidth(70)
        _lw_lay.addWidget(self._eta_lbl)

        # W60: small cancel button for bottom-panel loads (Esc does the same); visible only while one runs
        self._load_cancel_btn = QToolButton()
        self._load_cancel_btn.setText("✕")
        self._load_cancel_btn.setFixedSize(18, 16)
        self._load_cancel_btn.setToolTip("Cancel this load (Esc)")
        self._load_cancel_btn.setStyleSheet(
            "QToolButton { border: 1px solid #7890a0; border-radius: 3px; font-size: 8pt; color: #dde8f0; }"
            "QToolButton:hover { background: rgba(200,80,80,120); }")
        self._load_cancel_btn.clicked.connect(self._cancel_bottom_loads)
        self._load_cancel_btn.setVisible(False)
        _lw_lay.addWidget(self._load_cancel_btn)

        # Keep the loading widget always visible; set to idle state initially.
        self._loading_widget.setVisible(True)
        _sb_lay.addWidget(self._loading_widget, 0)

        _sb_lay.addStretch(1)  # equal-stretch spacer right of loading widget

        # Logo pinned to right edge — bear skull with transparent background
        _sb_logo = Path(__file__).parent / "resources" / "bear_skull.png"
        if not _sb_logo.exists():
            _sb_logo = Path(__file__).parent / "resources" / "logo.png"
        if _sb_logo.exists():
            from .app_icon import skull_pixmap as _skull_pixmap
            _sb_pm = _skull_pixmap(22, self.devicePixelRatioF())  # W42 crisp skull
            _sb_lbl = QLabel()
            _sb_lbl.setPixmap(_sb_pm)
            _sb_lbl.setContentsMargins(0, 0, 4, 0)
            _sb_lbl.setAttribute(Qt.WA_TranslucentBackground, True)
            _sb_lay.addWidget(_sb_lbl, 0)

        sb.addWidget(_sb_container, 1)

        # Internal load-state
        self._load_start_time: Optional[float] = None
        self._load_pulse_state: int = 0
        self._load_cursor_set: bool = False   # True while BusyCursor is pushed
        self._load_timer = QTimer(self)
        self._load_timer.setInterval(500)
        self._load_timer.timeout.connect(self._on_load_tick)
        import time as _t
        self.__time_module = _t

    @staticmethod
    def _format_duration(seconds: float) -> str:
        """Human-readable "Xh0Ym"/"XmYYs"/"Xs" duration string (no "ETA" prefix
        -- callers add their own prefix, e.g. "ETA " for a live/measured
        estimate vs "~ETA " for an up-front guess)."""
        seconds = max(0, int(seconds))
        if seconds > 3600:
            h = seconds // 3600
            m = (seconds % 3600) // 60
            return f"{h}h{m:02d}m"
        if seconds > 60:
            m = seconds // 60
            s = seconds % 60
            return f"{m}m{s:02d}s"
        return f"{seconds}s"

    def _loading_start(self, label: str = "Loading…",
                       panels: "Optional[set]" = None,
                       estimated_seconds: Optional[float] = None) -> None:
        """Begin a loading operation.

        panels: set of panel names ("aln", "cov", "dmg") that will be loaded.
        Pass None for non-panel loads (DB open, merge).  The bar stays
        indeterminate until the first real progress event arrives.
        estimated_seconds: optional up-front estimate (e.g. a rough function
        of row/read count already known before starting), shown immediately
        as "~ETA Xs" so a slow operation gives the user a heads-up right away
        instead of waiting for _loading_update()'s reactive ETA (which only
        appears once real progress has been reported AND >5s have elapsed --
        too late to warn about a load that finishes in, say, 8 seconds).
        Purely informational -- never blocks, no popup to dismiss.
        """
        import time as _t
        self._load_start_time = _t.time()
        self._load_pulse_state = 0
        self._load_base_label = label.rstrip("…").rstrip(".")
        self._loading_lbl.setText(label)
        self._eta_lbl.setText(f"~ETA {self._format_duration(estimated_seconds)}" if estimated_seconds else "")
        # Reset panel tracking
        self._panel_progress.clear()
        self._panels_expected = set(panels) if panels else set()
        self._panels_done = set()
        # Indeterminate until first progress event
        self._progress.setRange(0, 0)
        self._progress.setValue(0)
        self._loading_widget.setVisible(True)
        self._load_cancel_btn.setVisible(bool(panels))
        self._load_timer.start()
        if not self._load_cursor_set:
            QApplication.setOverrideCursor(Qt.BusyCursor)
            self._load_cursor_set = True
        self._bottom_update_state()

    def _loading_update(self, value: int, max_value: Optional[int] = None) -> None:
        """Advance progress bar to *value* out of *max_value*.

        Switches to determinate mode the first time max_value is supplied.
        Computes and shows an ETA once elapsed > 5 s and value > 0.
        """
        import time as _t
        if max_value is not None and max_value > 0:
            self._progress.setRange(0, max_value)
        cur_max = self._progress.maximum()
        if cur_max > 0:
            self._progress.setValue(max(0, min(value, cur_max)))
            if self._load_start_time is not None:
                elapsed = _t.time() - self._load_start_time
                if elapsed > 5.0 and value > 0:
                    rate = elapsed / value
                    remaining = (cur_max - value) * rate
                    self._eta_lbl.setText(f"ETA {self._format_duration(remaining)}")
                elif elapsed <= 5.0:
                    self._eta_lbl.setText("")

    def _loading_idle(self) -> None:
        """Set loading bar to idle/ready state (always visible, no activity)."""
        if self._load_start_time is not None:
            return  # a new load started before the 800ms timer fired
        self._load_timer.stop()
        self._progress.setRange(0, 100)
        self._progress.setValue(0)
        self._eta_lbl.setText("")
        self._loading_lbl.setText("")
        self._loading_widget.setVisible(True)
        if self._load_cursor_set:
            QApplication.restoreOverrideCursor()
            self._load_cursor_set = False

    def _loading_done(self, briefly: bool = True) -> None:
        """Finish loading: show 100% and stay there until the next load begins."""
        self._load_timer.stop()
        self._progress.setRange(0, 100)
        self._progress.setValue(100)
        self._eta_lbl.setText("")
        self._loading_lbl.setText("Done")
        self._load_cancel_btn.setVisible(False)
        self._load_start_time = None
        self._panels_expected = set()
        self._panels_done = set()
        if self._load_cursor_set:
            QApplication.restoreOverrideCursor()
            self._load_cursor_set = False
        self._bottom_update_state()

    def _on_panel_done(self, name: str) -> None:
        """Called when an individual panel signals load_finished.

        Marks that panel as 100% and records it as done.  Calls _loading_done
        only when every panel that was started in this batch has finished.
        """
        # Mark panel at 100% so the progress bar reflects it
        self._panel_progress[name] = (1, 1)
        self._panels_done.add(name)
        self._on_panel_progress(name, 1, 1)  # recompute bar

        # Only declare fully done when all expected panels have finished
        if self._panels_expected:
            if self._panels_done >= self._panels_expected:
                self._loading_done()
        else:
            # Non-batched call (individual button) — done immediately
            self._loading_done()

    def _on_terminus_ready(self, taxid: str, per_sample_ct: object) -> None:
        """Receive live terminus C→T rates from DmgWorker and update spider + auth panel.

        per_sample_ct: dict {sample_id: pooled C→T rate over the first 5 aligned positions}
        from DamagePanel.terminus_ready (W23: no longer the position-1 value; samples with
        fewer than 20 reference-C observations are absent).
        Uses max across samples as the representative value so the strongest-damage
        sample drives the spider Damage spoke (conservative, most informative).
        """
        if not taxid or not isinstance(per_sample_ct, dict):
            return
        self._dmg_terminus_cache[taxid] = per_sample_ct
        # Only update displayed panels if this taxid is still selected
        if self._last_selected_taxid != taxid:
            return
        ct_max = max(per_sample_ct.values()) if per_sample_ct else 0.0
        ga_max = 0.0  # ga_pos1 not yet cached; reserved for future

        # Update spider Damage spoke via TaxonDetailPanel
        if self._last_selected_node is not None:
            m = (self._last_selected_node.get("metrics") or {})
            name = self._last_selected_node.get("name") or ""
            self._detail_panel.update_spider_terminus_ct(m, name, ct_max)

        # Update auth panel right scatter Y-axis with terminus C→T. Pass the full
        # per-sample dict (not just its max) so each point can use its OWN sample's
        # rate instead of one taxon-wide value being broadcast to every point.
        self._auth_panel.update_terminus_ct(per_sample_ct, ga_max)

    def _on_panel_progress(self, name: str, current: int, total: int) -> None:
        """Receive per-panel progress and update the shared progress bar.

        Uses per-panel weights (dmg=60%, aln=20%, cov=20%) because damage is
        the slowest step.  Only panels active in this batch are included.
        If _loading_done has already been called (start_time is None) this
        is a stale signal from a previous load and is ignored.
        """
        if self._load_start_time is None:
            return   # stale signal from a panel that finished after _loading_done
        if total > 0:
            self._panel_progress[name] = (current, total)
        weights = getattr(self, "_panel_weights", {})
        # Denominator uses _panels_expected so a single completed panel doesn't
        # erroneously scale to 100% of the bar while others are still loading.
        expected = getattr(self, "_panels_expected", set()) or set(self._panel_progress.keys())
        n_expected = max(len(expected), 1)
        total_w = sum(weights.get(p, 1.0 / n_expected) for p in expected)
        if total_w == 0:
            return
        weighted_pct = 0.0
        for pname, (c, t) in self._panel_progress.items():
            if t <= 0 or pname not in expected:
                continue
            w = weights.get(pname, 1.0 / n_expected)
            weighted_pct += w * (c / t)
        overall = int(100 * weighted_pct / total_w)
        self._loading_update(overall, 100)

    def _on_load_tick(self) -> None:
        """Timer tick: update elapsed label and recompute ETA from real progress."""
        import time as _t
        base = getattr(self, "_load_base_label", "Loading")
        n_dots = self._load_pulse_state % 4
        elapsed = _t.time() - (self._load_start_time or _t.time())
        elapsed_str = f" {int(elapsed)}s" if elapsed >= 3 else ""
        self._loading_lbl.setText(base + "." * n_dots + elapsed_str)
        self._load_pulse_state += 1
        # ETA is updated in _loading_update(); tick only drives elapsed text.

    def _build_shortcuts(self) -> None:
        QShortcut(QKeySequence("Ctrl++"), self).activated.connect(self._tree_expand_all)
        QShortcut(QKeySequence("Ctrl+="), self).activated.connect(self._tree_expand_all)
        QShortcut(QKeySequence("Ctrl+-"), self).activated.connect(self._tree_collapse_all)
        QShortcut(QKeySequence("Home"), self).activated.connect(self._tree_fit)
        QShortcut(QKeySequence("Ctrl+F"), self).activated.connect(self._focus_search)
        QShortcut(QKeySequence("J"), self).activated.connect(self._select_next_taxon)
        QShortcut(QKeySequence("K"), self).activated.connect(self._select_prev_taxon)
        QShortcut(QKeySequence("Ctrl+Shift+R"), self).activated.connect(self._redraw_tree)

    def _tree_expand_all(self) -> None:
        if hasattr(self._tree_widget, "expand_all"):
            self._tree_widget.expand_all()
            # Use auto-compact fit on expand: adjusts h/v spacing once so the tree
            # fills the viewport at maximum zoom without distorting node circles.
            if hasattr(self._tree_widget, "_auto_compact_fit"):
                self._tree_widget._auto_compact_fit()
            else:
                self._tree_widget._fit_all()

    def _tree_collapse_all(self) -> None:
        if hasattr(self._tree_widget, "collapse_all"):
            self._tree_widget.collapse_all()

    def _tree_fit(self) -> None:
        if hasattr(self._tree_widget, "_fit_all"):
            self._tree_widget._fit_all()

    def _redraw_tree(self) -> None:
        """Force a full relayout and redraw of the tree graphic."""
        if hasattr(self._tree_widget, "_relayout"):
            self._tree_widget._relayout()

    # ── Inspector bar (bottom dock) ────────────────────────────────────────────

    def _confirm_load(self, panel_label: str, warn_threshold: int = 5_000) -> bool:
        """Show a quick estimate dialog when clade reads are large.

        Returns True if the user confirmed (or reads are below threshold).
        """
        from qtpy.QtWidgets import QMessageBox
        node = getattr(self, "_last_selected_node", None)
        if node is None:
            return True
        m = (node.get("metrics") or {})
        reads = int(m.get("hard_reads") or 0)
        if reads <= warn_threshold:
            return True
        # Rough estimate: ~10 s per 10 000 reads for full Aln/Cov/Dmg
        secs = max(1, int(reads / 1_000))
        if secs >= 120:
            time_str = f"~{secs // 60}–{secs // 60 + 1} min"
        elif secs >= 60:
            time_str = "~1–2 min"
        else:
            time_str = f"~{secs}–{secs + 15} s"
        msg = QMessageBox(self)
        msg.setWindowTitle("Load inspector")
        msg.setText(
            f"<b>{panel_label}</b><br><br>"
            f"This taxon has <b>{reads:,} reads</b> in its clade.<br>"
            f"Estimated load time: <b>{time_str}</b><br><br>"
            f"Proceed?"
        )
        msg.setIcon(QMessageBox.Question)
        msg.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
        msg.setDefaultButton(QMessageBox.Yes)
        return msg.exec_() == QMessageBox.Yes

    def _show_inspector_tab(self, index: int) -> None:
        """Switch to a specific inspector tab; show/expand if needed."""
        self._inspect_dock.setVisible(True)
        if hasattr(self, "_bottom_bar"):
            self._bottom_bar.switch_tab(index)
            if not self._bottom_bar.is_expanded():
                self._bottom_bar._toggle()

    def _get_inspector_taxids(self) -> tuple:
        """Return (taxid_list, display_name) respecting multi-selection.

        For a collapsed node, returns all subtree taxids so damage/coverage/auth
        panels aggregate reads from the entire collapsed clade.
        """
        multi = self._tree_widget._multi_selected_taxids
        if len(multi) > 1:
            return list(multi), f"{len(multi)} taxa"
        node = getattr(self, "_last_selected_node", None)
        subtree = (node or {}).get("collapsed_subtree_taxids")
        if subtree:
            name = self._last_selected_name or str(self._last_selected_taxid or "")
            return list(subtree), f"{name} (collapsed, {len(subtree)} taxa)"
        taxid = self._last_selected_taxid
        name  = self._last_selected_name
        return ([taxid], name) if taxid else ([], name or "")

    def _on_inspector_load(self) -> None:
        multi = self._tree_widget._multi_selected_taxids
        if len(multi) > 1 and self._overlay_groups:
            self._load_overlay_panels()
            return
        taxids, name = self._get_inspector_taxids()
        if not taxids or self._db is None:
            return
        _gui_log.info("Inspector: Load All requested for %s (%d taxid(s))", name, len(taxids))
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        self._loading_start(f"Loading all tabs for {name}…", panels={"aln", "cov", "dmg"})
        _k = self._bottom_key()
        self._tab_keys.update({0: _k, 1: _k, 2: _k})
        self._aln_panel.load_reads(taxids, name, self._db, selected)
        node_metrics = (self._last_selected_node or {}).get("metrics")
        self._cov_panel.load_coverage(taxids, name, self._db, selected, node_metrics)
        self._dmg_panel.load_damage(taxids, name, self._db, selected)
        self._bottom_bar.mark_loaded()
        self._inspector_open_for_load()

    def _load_overlay_panels(self) -> None:
        """Load all bottom panels in overlay mode for the current multi-node selection."""
        if not self._overlay_groups or self._db is None:
            return
        active = self._bottom_bar.active_overlay_taxids()
        if active:
            groups = [(tid, name, hexc) for tid, name, hexc in self._overlay_groups
                      if tid in set(active)]
        else:
            groups = list(self._overlay_groups)
        if not groups:
            return
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        # Format for panel.load_overlay: [(name, hex_color, taxids)]
        dmg_groups = [(name, hexc, [tid]) for tid, name, hexc in groups]
        cov_groups = [(name, hexc, [tid]) for tid, name, hexc in groups]
        self._loading_start("Loading overlay…", panels={"cov", "dmg"})
        self._cov_panel.load_overlay(cov_groups, self._db, selected)
        self._dmg_panel.load_overlay(dmg_groups, self._db, selected)
        # Auth scatter: show one point per node
        node_list = [self._node_map.get(tid) for tid, _, _ in groups if tid in self._node_map]
        node_list = [n for n in node_list if n]
        if node_list:
            overlay_colors = {tid: hexc for tid, _, hexc in groups}
            self._auth_panel.load_nodes(node_list, overlay_colors)
        self._bottom_bar.mark_loaded()
        self._inspector_open_for_load()

    def _on_overlay_visibility_changed(self, active_taxids: list) -> None:
        """User toggled a node chip — reload overlay panels with updated active set."""
        if not active_taxids or self._db is None:
            return
        active_set = set(active_taxids)
        groups = [(tid, name, hexc) for tid, name, hexc in self._overlay_groups
                  if tid in active_set]
        if not groups:
            return
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        dmg_groups = [(name, hexc, [tid]) for tid, name, hexc in groups]
        cov_groups = [(name, hexc, [tid]) for tid, name, hexc in groups]
        self._dmg_panel.load_overlay(dmg_groups, self._db, selected)
        self._cov_panel.load_overlay(cov_groups, self._db, selected)
        node_list = [self._node_map.get(tid) for tid, _, _ in groups if tid in self._node_map]
        node_list = [n for n in node_list if n]
        if node_list:
            overlay_colors = {tid: hexc for tid, _, hexc in groups}
            self._auth_panel.load_nodes(node_list, overlay_colors)

    def _on_inspector_load_aln(self) -> None:
        taxids, name = self._get_inspector_taxids()
        if not taxids or self._db is None:
            return
        if not self._confirm_load("Alignment panel"):
            return
        _gui_log.info("Inspector: Alignment load requested for %s (%d taxid(s))", name, len(taxids))
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        self._loading_start("Loading reads…", panels={"aln"})
        self._aln_panel.load_reads(taxids, name, self._db, selected)
        self._inspector_open_for_load()

    def _on_inspector_load_cov(self) -> None:
        taxids, name = self._get_inspector_taxids()
        if not taxids or self._db is None:
            return
        if not self._confirm_load("Coverage panel"):
            return
        _gui_log.info("Inspector: Coverage load requested for %s (%d taxid(s))", name, len(taxids))
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        self._loading_start("Loading coverage…", panels={"cov"})
        node_metrics = (self._last_selected_node or {}).get("metrics")
        self._cov_panel.load_coverage(taxids, name, self._db, selected, node_metrics)
        self._inspector_open_for_load()

    # ── W60: lazy auto-load of the bottom tabs (no Load buttons) ───────────────────────────────────
    _BOTTOM_TABS = {0: ("alignment", "aln"), 1: ("coverage", "cov"), 2: ("damage", "dmg")}

    def _bottom_load_active(self) -> bool:
        return self._load_start_time is not None and bool(self._panels_expected)

    def _bottom_key(self) -> tuple:
        multi = self._tree_widget._multi_selected_taxids
        taxids, _name = self._get_inspector_taxids()
        groups = tuple(g[0] for g in self._overlay_groups) if len(multi) > 1 and self._overlay_groups else ()
        sel = self._sample_filter.selected_samples()
        return (tuple(taxids), groups, tuple(sel) if sel is not None else None, id(self._db))

    def _overlay_groups_active(self) -> list:
        active = self._bottom_bar.active_overlay_taxids()
        if active:
            return [g for g in self._overlay_groups if g[0] in set(active)]
        return list(self._overlay_groups)

    def _load_bottom_tab(self, idx: int, force: bool = False) -> bool:
        """Load the SMALL default set of tab ``idx`` for the current selection (Authentication needs no load: it follows
        the selection itself).  A tab already showing exactly this selection is left alone unless ``force``."""
        if idx not in self._BOTTOM_TABS or self._db is None:
            return False
        taxids, name = self._get_inspector_taxids()
        if not taxids:
            return False
        key = self._bottom_key()
        if not force and self._tab_keys.get(idx) == key:
            return False
        self._tab_keys[idx] = key
        self._bottom_stopped.pop(idx, None)
        self._bottom_declined.pop(idx, None)
        self._bottom_bar.ask_bar.hide()
        what, pname = self._BOTTOM_TABS[idx]
        selected = self._sample_filter.selected_samples()
        overlay = len(self._tree_widget._multi_selected_taxids) > 1 and bool(self._overlay_groups)
        groups = self._overlay_groups_active() if overlay else []
        if overlay and not groups:
            overlay = False
        label = f"{len(groups)} taxa" if overlay else name
        _gui_log.info("Inspector: %s tab auto-load for %s (%d taxid(s))", what, label, len(taxids))
        self._loading_start(f"Loading {what} for {label}…", panels={pname})
        if idx == 0:
            self._aln_panel.load_reads(taxids, name, self._db, selected)
        elif idx == 1:
            if overlay:
                self._cov_panel.load_overlay([(n, c, [t]) for t, n, c in groups], self._db, selected)
            else:
                node_metrics = (self._last_selected_node or {}).get("metrics")
                self._cov_panel.load_coverage(taxids, name, self._db, selected, node_metrics)
        else:
            if overlay:
                self._dmg_panel.load_overlay([(n, c, [t]) for t, n, c in groups], self._db, selected)
            else:
                self._dmg_panel.load_damage(taxids, name, self._db, selected)
        self._bottom_bar.mark_loaded()
        return True

    # ── 2026-12-07: node-click loading policy (Always / Ask / Manual), Load button, Stop/Start, large-load guard ──
    _BOTTOM_TAB_TITLES = {0: "Alignment", 1: "Coverage", 2: "Damage", 3: "Authentication"}

    def set_bottom_load_mode(self, mode: str, persist: bool = True) -> None:
        """Always / Ask / Manual (remembered in QSettings)."""
        from . import nodeclick_load as _ncl
        self._bottom_load_mode = _ncl.normalise_mode(mode)
        self._bottom_bar.state_strip.set_mode(self._bottom_load_mode)
        if persist:
            _ncl.write_mode(self._settings, self._bottom_load_mode)
        if self._bottom_load_mode != _ncl.ASK:
            self._bottom_bar.ask_bar.hide()
        self._bottom_update_state()

    def bottom_load_mode(self) -> str:
        return self._bottom_load_mode

    def _bottom_selection_reads(self) -> int:
        """Reads (hard) of the current selection, from the in-memory tree metrics (no DB access)."""
        try:
            multi = list(self._tree_widget._multi_selected_taxids)
            if len(multi) > 1:
                return sum(int(((self._node_map.get(str(t)) or {}).get("metrics") or {}).get("hard_reads") or 0)
                           for t in multi)
            node = getattr(self, "_last_selected_node", None) or {}
            return int((node.get("metrics") or {}).get("hard_reads") or 0)
        except Exception:
            return 0

    def _bottom_update_state(self) -> None:
        """Refresh the state row (tab state text, Load / Stop / Start buttons) for the visible tab."""
        bar = getattr(self, "_bottom_bar", None)
        if bar is None or not hasattr(bar, "state_strip") or not hasattr(self, "_bottom_stopped"):
            return
        idx = bar.current_tab()
        title = self._BOTTOM_TAB_TITLES.get(idx, "")
        strip = bar.state_strip
        if idx not in self._BOTTOM_TABS:
            strip.set_state(f"{title}: follows the selected node (nothing to load).", loaded=True, loadable=False)
            return
        taxids, name = self._get_inspector_taxids()
        if not taxids or self._db is None:
            strip.set_state(f"{title}: no node selected.", loadable=False)
            return
        what, pname = self._BOTTOM_TABS[idx]
        key = self._bottom_key()
        reads = self._bottom_selection_reads()
        rtxt = f" ({reads:,} reads)" if reads else ""
        loading = self._bottom_load_active() and pname in self._panels_expected
        if loading:
            strip.set_state(f"{title}: loading for {name}{rtxt}...", loading=True)
        elif self._bottom_stopped.get(idx) == key:
            strip.set_state(f"{title}: stopped, not loaded for {name}{rtxt}. Press Start to load.", stopped=True)
        elif self._tab_keys.get(idx) == key:
            strip.set_state(f"{title}: loaded for {name}{rtxt}.", loaded=True)
        else:
            strip.set_state(f"{title}: not loaded for {name}{rtxt}.")

    def _bottom_show_ask(self, idx: int) -> None:
        taxids, name = self._get_inspector_taxids()
        what = self._BOTTOM_TABS[idx][0]
        reads = self._bottom_selection_reads()
        large = reads > self._bottom_large_reads
        if large:
            text = (f"{name}: {reads:,} reads (over {self._bottom_large_reads:,}). Load {what}? "
                    f"Load = entire node, Load capped = the tab's Cap.")
        else:
            text = f"Load {what} for {name} ({reads:,} reads)?" if reads else f"Load {what} for {name}?"
        self._bottom_ask_idx = idx
        self._bottom_ask_key = self._bottom_key()
        self._bottom_bar.ask_bar.show_prompt(text, large=large)

    def _bottom_request_load(self, idx: int, explicit: bool = False) -> bool:
        """Load tab ``idx`` for the current selection, honouring the mode: Ask mode asks first (and always asks first
        above the large-node threshold); Always / Manual-with-button load with the tab's existing Cap."""
        from . import nodeclick_load as _ncl
        if idx not in self._BOTTOM_TABS or self._db is None:
            self._bottom_update_state()
            return False
        taxids, _name = self._get_inspector_taxids()
        if not taxids:
            self._bottom_update_state()
            return False
        key = self._bottom_key()
        if self._tab_keys.get(idx) == key and self._bottom_stopped.get(idx) != key:
            self._bottom_bar.ask_bar.hide()
            self._bottom_update_state()
            return False
        if self._bottom_load_mode == _ncl.ASK and self._bottom_selection_reads() > self._bottom_large_reads:
            self._bottom_show_ask(idx)
            self._bottom_update_state()
            return False
        self._bottom_bar.ask_bar.hide()
        self._bottom_stopped.pop(idx, None)
        return self._load_bottom_tab(idx, force=True) if explicit else self._load_bottom_tab(idx)

    def _bottom_node_click(self, idx: int) -> None:
        """A (different) node was selected and tab ``idx`` is the visible one."""
        from . import nodeclick_load as _ncl
        mode = self._bottom_load_mode
        if idx not in self._BOTTOM_TABS:
            self._bottom_update_state()
            return
        taxids, _name = self._get_inspector_taxids()
        key = self._bottom_key()
        if not taxids or self._db is None or self._tab_keys.get(idx) == key:
            self._bottom_bar.ask_bar.hide()
            self._bottom_update_state()
            return
        if mode == _ncl.MANUAL:
            self._bottom_bar.ask_bar.hide()
            self._bottom_update_state()
        elif mode == _ncl.ASK:
            if self._bottom_declined.get(idx) == key:
                self._bottom_update_state()
            else:
                self._bottom_show_ask(idx)
                self._bottom_update_state()
        else:
            self._load_bottom_tab(idx)

    def _bottom_ask_answer(self, choice: str) -> None:
        """Buttons of the inline ask bar: load / not_now / always / manual / capped / cancel."""
        from . import nodeclick_load as _ncl
        bar = self._bottom_bar
        idx = getattr(self, "_bottom_ask_idx", bar.current_tab())
        key = getattr(self, "_bottom_ask_key", None)
        bar.ask_bar.hide()
        try:
            self._settings.setValue(_ncl.KEY_LAST_CHOICE, choice)
        except Exception:
            pass
        if choice in ("not_now", "cancel"):
            self._bottom_declined[idx] = key
        elif choice == "manual":
            self._bottom_declined[idx] = key
            self.set_bottom_load_mode(_ncl.MANUAL)
        elif choice == "always":
            self.set_bottom_load_mode(_ncl.ALWAYS)
            self._bottom_stopped.pop(idx, None)
            self._load_bottom_tab(idx, force=True)
        elif choice == "capped":
            self._bottom_stopped.pop(idx, None)
            self._load_bottom_tab(idx, force=True)
        elif choice == "load":
            self._bottom_stopped.pop(idx, None)
            large = self._bottom_selection_reads() > self._bottom_large_reads
            if self._load_bottom_tab(idx, force=True) and large:
                self._load_entire_bottom_tab(idx, confirmed=True)
        self._bottom_update_state()

    def _bottom_load_button(self) -> None:
        """'Load for this node' / Start: explicit request for the visible tab."""
        self._bottom_request_load(self._bottom_bar.current_tab(), explicit=True)

    def _bottom_stop_button(self) -> None:
        self._cancel_bottom_loads()

    def _on_bottom_tab_shown(self, idx: int) -> None:
        self._bottom_request_load(idx)

    def _on_bottom_selection_changed(self) -> None:
        """Selecting another node refreshes ONLY the visible tab (debounced); the others load when first shown."""
        self._bottom_update_state()
        self._bottom_refresh_timer.start()

    def _bottom_refresh_now(self) -> None:
        bar = self._bottom_bar
        if not (bar.is_expanded() and self._inspect_dock.isVisible()):
            return
        self._bottom_node_click(bar.current_tab())

    def _reload_bottom_tab(self, idx: int) -> None:
        self._load_bottom_tab(idx, force=True)

    def _load_entire_bottom_tab(self, idx: int, confirmed: bool = False) -> None:
        """'...' menu -> Load entire node for the current tab (asks first for very large nodes; ``confirmed`` = the user
        already answered the inline large-load question, so the modal confirmation is skipped)."""
        if idx == 0:
            lb = self._aln_panel._limit_bar
        elif idx == 1:
            lb = self._cov_panel._limit_bar
        elif idx == 2 and hasattr(self._dmg_panel, "_reload_full"):
            if not confirmed:
                self._dmg_panel._reload_full()
                return
            old = getattr(self._dmg_panel, "_confirm_large", None)
            self._dmg_panel._confirm_large = lambda *_a, **_k: True
            try:
                self._dmg_panel._reload_full()
            finally:
                if old is None:
                    try:
                        del self._dmg_panel._confirm_large
                    except AttributeError:
                        pass
                else:
                    self._dmg_panel._confirm_large = old
            return
        else:
            return
        if not confirmed:
            lb.request(None)
            return
        old_confirm = lb.confirm
        lb.confirm = lambda *_a, **_k: True
        try:
            lb.request(None)
        finally:
            lb.confirm = old_confirm

    def _on_dmg_load_started(self) -> None:
        """The Damage tab's own 'Load entire node' reload bypasses _loading_start; register it here so Esc / the
        status-bar x / Stop can cancel it.  No-op when a registered bottom load is already active."""
        if not self._bottom_load_active():
            self._loading_start("Loading damage (entire node)…", panels={"dmg"})

    def _cancel_bottom_loads(self) -> None:
        """Stop the bottom-panel loads in progress (status-bar x, Esc and the Stop button).  Only panels that are
        actually loading are cancelled; their tabs are remembered as 'stopped' so Start / Load can restart them."""
        expected = set(self._panels_expected) if self._bottom_load_active() else set()
        panels = {"aln": self._aln_panel, "cov": self._cov_panel, "dmg": self._dmg_panel}
        for pname in expected:
            p = panels.get(pname)
            try:
                if p is not None and hasattr(p, "cancel_load"):
                    p.cancel_load()
            except Exception:
                _gui_log.exception("cancel_load failed")
        key = self._bottom_key() if self._db is not None else None
        for idx, (_what, pname) in self._BOTTOM_TABS.items():
            if pname in expected:
                self._tab_keys.pop(idx, None)            # not loaded: the next click / Start loads it again
                self._bottom_stopped[idx] = key
        self._loading_done()
        self._loading_lbl.setText("Cancelled" if expected else "Done")
        self._bottom_update_state()

    # ── W41a: large alignment window (gui/alignment_window.py) ─────────────────────────────────────
    def open_large_alignment_window(self, taxid: str = "", name: str = ""):
        """Open the large Alignment window for ``taxid`` (default: the selected taxon). Several windows can be open
        at once; each keeps its own read-only connection and is referenced here so it is not garbage collected."""
        taxid = str(taxid or self._last_selected_taxid or "")
        name = name or self._last_selected_name or taxid
        if not taxid or self._db is None:
            return None
        sample = None
        try:
            sel = self._sample_filter.selected_samples()
            if sel is not None and len(sel) == 1:
                sample = sel[0]
        except Exception:
            sample = None
        from .alignment_window import open_alignment_window
        win = open_alignment_window(self, self._db, taxid, sample=sample, taxon_name=name)
        wins = self.__dict__.setdefault("_alignment_windows", [])
        wins.append(win)
        win.destroyed.connect(lambda *_a, w=win: wins.remove(w) if w in wins else None)
        win.openInCoveragePlot.connect(self._on_alignment_open_in_coverage)
        win.coverageViewChanged.connect(self._coverage_highlight_window)
        win.ledgerRequested.connect(self._on_alignment_ledger_requested)
        return win

    def _coverage_highlight_window(self, acc: str, start1: int, end1: int) -> None:
        """Mark the alignment window's current view on the Coverage panel's track for ``acc`` (no-op when absent)."""
        cp = getattr(self, "_cov_panel", None)
        if cp is not None and hasattr(cp, "highlight_window"):
            try:
                cp.highlight_window(acc, int(start1), int(end1))
            except Exception:
                pass

    def _on_alignment_open_in_coverage(self, acc: str, start1: int, end1: int) -> None:
        """'Show in coverage plot' in the alignment window: open the inspector's Coverage tab and highlight the view."""
        taxids, name = self._get_inspector_taxids()
        if taxids and self._db is not None:
            if not getattr(self._cov_panel._view, "_last_subjects", None):
                self._on_inspector_load_cov()     # nothing loaded yet: load this taxon's coverage first
        self._bottom_bar.switch_tab(1)
        if not self._bottom_bar.is_expanded():
            self._bottom_bar.set_expanded_state(True)
            self._on_inspector_expand()
        self._coverage_highlight_window(acc, start1, end1)

    def _on_alignment_ledger_requested(self, read_id: str, sample: str) -> None:
        """'Jump to ledger row' in a read popup: open the read-fate ledger (read_ledger dialog) on that read."""
        if self._db is None:
            return
        from .read_ledger_dialog import ReadLedgerDialog
        dlg = ReadLedgerDialog(str(getattr(self._db, "path", self._db_path)), sample or "", self)
        if read_id:
            dlg._search_box.setText(read_id)
            dlg._search()
        dlg.setAttribute(Qt.WA_DeleteOnClose, True)
        dlg.show()

    def _show_manual(self, target: Optional[str] = None) -> None:
        """Help > Fillet Manual (F1): the non-modal manual window, optionally at ``target`` (an explainer id / page)."""
        from .manual_window import open_manual
        open_manual(target, parent=self)

    def _show_explainer_index(self) -> None:
        """Help > Explainer index: every explainer page title in a searchable list; double-click / Enter opens it."""
        from qtpy.QtWidgets import QListWidget, QListWidgetItem
        from .. import explainers as _ex
        dlg = QDialog(self)
        dlg.setWindowTitle("Explainer index")
        dlg.resize(460, 520)
        lay = QVBoxLayout(dlg)
        lay.addWidget(QLabel("Plain-language pages for what the interface shows. Double-click one to open it."))
        search = QLineEdit()
        search.setPlaceholderText("Search…")
        lay.addWidget(search)
        lst = QListWidget()
        lst.setObjectName("explainer_index_list")
        lay.addWidget(lst, 1)
        ids = list(_ex.all_ids())
        titles = {i: _ex.get(i).title for i in ids}
        for i in sorted(ids, key=lambda k: (_ex.get(k).area, titles[k].lower())):
            it = QListWidgetItem(f"{titles[i]}    ({_ex.get(i).area})")
            it.setData(Qt.UserRole, i)
            lst.addItem(it)

        def _filter(text: str) -> None:
            t = text.strip().lower()
            for r in range(lst.count()):
                it = lst.item(r)
                eid = it.data(Qt.UserRole)
                it.setHidden(bool(t) and t not in it.text().lower() and t not in _ex.get(eid).short_text().lower())

        def _open(item=None) -> None:
            it = item or lst.currentItem()
            if it is not None:
                ExplainerHub.instance().show(it.data(Qt.UserRole), near=dlg)

        search.textChanged.connect(_filter)
        lst.itemActivated.connect(_open)
        lst.itemDoubleClicked.connect(_open)
        close = QPushButton("Close")
        close.clicked.connect(dlg.close)
        lay.addWidget(close)
        self._explainer_index_dialog = dlg
        dlg.show()

    def _on_inspector_load_dmg(self) -> None:
        taxids, name = self._get_inspector_taxids()
        if not taxids or self._db is None:
            return
        _gui_log.info("Inspector: Damage load requested for %s (%d taxid(s))", name, len(taxids))
        # NOT "or None" -- an explicit empty selection ("user unchecked every
        # sample") must stay a real [], distinct from None ("no filter
        # active"/untouched, which is_none() in the panels below also treats
        # as show-everything). Coercing [] to None here made "select zero
        # samples" indistinguishable from "select all" throughout the
        # aln/cov/dmg inspector panels.
        selected = self._sample_filter.selected_samples()
        self._loading_start("Loading damage…", panels={"dmg"})
        self._dmg_panel.load_damage(taxids, name, self._db, selected)
        self._inspector_open_for_load()

    # W33: bottom inspector sizing. The dock is "collapsed" = header strip only (content hidden AND the dock's
    # maximum height pinned to the header height so the layout cannot leave a tall blank area), "expanded" =
    # content visible and the maximum height released. Up arrow = +120 px (restores the previous height out of
    # a collapse), down arrow = -120 px (never below the panels' minimum: the next press collapses).
    _INSPECTOR_STEP = 120
    _INSPECTOR_DEFAULT_H = 300
    _QWIDGETSIZE_MAX = 16777215

    def _inspector_set_height(self, h: int) -> None:
        dock = self._inspect_dock
        dock.setMaximumHeight(self._QWIDGETSIZE_MAX)
        self.resizeDocks([dock], [int(h)], Qt.Vertical)

    def _inspector_restore_height(self) -> int:
        h = self._bottom_bar.last_expanded_height()
        if h <= 0:
            h = int(self._settings.value("inspector/height", 0) or 0)
        return max(h, self._INSPECTOR_DEFAULT_H)

    def _inspector_open_for_load(self) -> None:
        """A Load button was pressed: dock visible, content visible, at least a usable height."""
        self._bottom_bar.set_expanded_state(True)
        self._inspect_dock.setVisible(True)
        cur = self._inspect_dock.height()
        if cur < 180 or self._inspect_dock.maximumHeight() < self._QWIDGETSIZE_MAX:
            self._inspector_set_height(max(cur, self._inspector_restore_height()) if cur >= 180 else self._inspector_restore_height())

    def _on_inspector_expand(self) -> None:
        """Make sure the inspector is open with its content visible (does not keep growing on every call)."""
        self._bottom_bar.set_expanded_state(True)
        cur = self._inspect_dock.height()
        if cur < 180 or self._inspect_dock.maximumHeight() < self._QWIDGETSIZE_MAX:
            self._inspector_set_height(self._inspector_restore_height() if cur < 180 else cur)

    def _on_inspector_grow(self) -> None:
        """Up arrow: +120 px; out of a collapse it restores the previous height with the content visible."""
        bar = self._bottom_bar
        was_expanded = bar.is_expanded() and self._inspect_dock.height() > bar.collapsed_height() + 20
        bar.set_expanded_state(True)
        if not was_expanded:
            self._inspector_set_height(self._inspector_restore_height())
        else:
            self._inspector_set_height(self._inspect_dock.height() + self._INSPECTOR_STEP)

    def _on_inspector_shrink(self) -> None:
        """Down arrow: -120 px, clamped to the panels' minimum; at the minimum it collapses to the header strip."""
        bar = self._bottom_bar
        if not bar.is_expanded():
            self._on_inspector_collapse()
            return
        cur = self._inspect_dock.height()
        floor = max(self._inspect_dock.minimumSizeHint().height(), bar.collapsed_height() + 60)
        if cur <= floor + 2:
            bar.set_expanded_state(False)
            self._on_inspector_collapse()
        else:
            self._inspector_set_height(max(cur - self._INSPECTOR_STEP, floor))

    def _on_inspector_collapse(self) -> None:
        """Fully minimise the inspector to its header strip (content hidden, dock pinned to the header height)."""
        bar = self._bottom_bar
        h_before = self._inspect_dock.height()
        if bar.is_expanded():
            bar.set_expanded_state(False)
        remembered = bar.last_expanded_height()
        if remembered <= 0 and h_before > bar.collapsed_height() + 20:
            bar._last_expanded_h = h_before
            remembered = h_before
        if remembered > 0:
            self._settings.setValue("inspector/height", int(remembered))
        h = bar.collapsed_height()
        dock = self._inspect_dock
        dock.setMaximumHeight(h)
        self.resizeDocks([dock], [h], Qt.Vertical)

    def _show_selection_menu(self) -> None:
        """Selection menu: quick multi-select by top-N reads, clear, save/load."""
        menu = QMenu(self)
        menu.setStyleSheet(
            "QMenu { background: #1a2535; color: #e6edf3; border: 1px solid #2c3a4a; }"
            "QMenu::item:selected { background: #2c3a4a; }"
        )

        def _select_top_n(n: int) -> None:
            if self._tree_data is None:
                return
            nodes: list = []
            _collect_nodes(self._tree_data, nodes)
            # Virtual/pseudo-taxon nodes (__unclassified__ etc.) are
            # typically the single largest bucket by reads, so without this
            # filter they routinely won the "top N" cut and leaked their
            # synthetic taxid into the real multi-selection (and from there
            # into TSV export / saved-selection persistence).
            nodes = [nd for nd in nodes if not nd.get("is_virtual_node")]
            nodes.sort(key=lambda nd: int((nd.get("metrics") or {}).get("hard_reads") or 0),
                       reverse=True)
            top = [str(nd.get("taxid", "")) for nd in nodes[:n] if nd.get("taxid")]
            self._tree_widget.set_multi_selection(top)

        for n in (10, 20, 50):
            act = menu.addAction(f"Select top {n} by reads")
            act.triggered.connect(lambda _c=False, _n=n: _select_top_n(_n))

        menu.addSeparator()

        from .evidence_filter import EVIDENCE_PRESETS as _EP, preset_label as _pl, preset_tooltip as _ptt
        _tier_sub = menu.addMenu("Select by evidence tier")
        _tier_sub.setToolTipsVisible(True)
        for _key, _mt, _mr in _EP:
            _ta = _tier_sub.addAction(_pl(_key))
            _ta.setToolTip(_ptt(_key, selecting=True))
            _ta.triggered.connect(lambda _c=False, k=_key: self._sel_evidence(k))

        menu.addSeparator()

        act_all = menu.addAction("Select all visible nodes")
        act_all.triggered.connect(lambda: (
            self._tree_widget.set_multi_selection([
                tid for tid, nd in self._node_map.items() if not nd.get("is_virtual_node")
            ])
            if self._node_map else None
        ))

        act_clear = menu.addAction("Clear selection")
        act_clear.triggered.connect(lambda: self._tree_widget._clear_multi_selection())

        menu.addSeparator()

        act_save = menu.addAction("Save selection…")
        act_save.triggered.connect(self._save_named_selection)

        act_load_sub = menu.addMenu("Load saved selection")
        self._populate_load_selection_submenu(act_load_sub)

        menu.exec(self._btn_sel_menu.mapToGlobal(
            self._btn_sel_menu.rect().bottomLeft()
        ))

    def _populate_load_selection_submenu(self, submenu) -> None:
        """Fill submenu with saved selections from QSettings."""
        db_hash = getattr(self, "_db_hash", "global")
        prefix = f"selections/{db_hash}/"
        relevant = [k for k in self._settings.allKeys() if k.startswith(prefix)]
        if not relevant:
            act = submenu.addAction("(no saved selections)")
            act.setEnabled(False)
        else:
            for key in relevant:
                label = key[len(prefix):]
                act = submenu.addAction(label)
                act.triggered.connect(lambda _c=False, k=key: self._load_named_selection(k))

    def _show_tree_tools_menu(self) -> None:
        """Pop-up menu for tree tool actions that don't fit in the toolbar."""
        from qtpy.QtWidgets import QMenu
        menu = QMenu(self)
        menu.setStyleSheet(
            "QMenu { background: #1a2535; color: #e6edf3; border: 1px solid #2c3a4a; }"
            "QMenu::item:selected { background: #2c3a4a; }"
        )

        tips_checked = self._tips_btn.isChecked()
        act_tips = menu.addAction(
            ("✓ " if tips_checked else "  ") + "? Tips (hover explanations)"
        )
        act_tips.setToolTip("Toggle hover metric descriptions in the Taxon Details panel")
        act_tips.triggered.connect(lambda: (
            self._tips_btn.toggle(), self._on_tips_toggled(self._tips_btn.isChecked())
        ))

        act_keys = menu.addAction("⌨  Keyboard shortcuts overlay")
        act_keys.setToolTip("Show/hide the keyboard shortcut reference overlay on the tree")
        act_keys.triggered.connect(self._toggle_shortcuts_overlay)

        act_redraw = menu.addAction("↺  Redraw tree")
        act_redraw.setToolTip("Force a full relayout — fixes visual glitches after resizing")
        act_redraw.triggered.connect(self._redraw_tree)

        menu.addSeparator()

        act_compare = menu.addAction("⇌  Compare samples…")
        act_compare.setToolTip("Overlay two samples on the tree for direct comparison")
        act_compare.triggered.connect(self._show_compare_panel)

        menu.exec(self._btn_tree_tools.mapToGlobal(
            self._btn_tree_tools.rect().bottomLeft()
        ))

    def _show_taxid_in_tree(self, taxid: str) -> None:
        """Switch to tree view and navigate to the given taxid."""
        self._switch_view("tree")
        # Expand path first (rebuilds node_items), then select
        self._tree_widget.expand_to_taxid(taxid)
        self._tree_widget.select_taxid(taxid)

    def _focus_search(self) -> None:
        self._search_box.setFocus()
        self._search_box.selectAll()

    def _select_next_taxon(self) -> None:
        """J key: select the next row in the active view (list or data table)."""
        view = self._stack.currentIndex()
        if view == 0:
            cur = self._top_table.currentRow()
            nxt = min(cur + 1, self._top_table.rowCount() - 1)
            self._top_table.selectRow(nxt)
        elif view == 5:
            tbl = self._data_table._table
            cur = tbl.currentRow()
            nxt = min(cur + 1, tbl.rowCount() - 1)
            tbl.selectRow(nxt)

    def _select_prev_taxon(self) -> None:
        """K key: select the previous row in the active view (list or data table)."""
        view = self._stack.currentIndex()
        if view == 0:
            cur = self._top_table.currentRow()
            prv = max(cur - 1, 0)
            self._top_table.selectRow(prv)
        elif view == 5:
            tbl = self._data_table._table
            cur = tbl.currentRow()
            prv = max(cur - 1, 0)
            tbl.selectRow(prv)

    def _on_search(self, text: str) -> None:
        """Live-filter the list view, data table, and highlight matching tree nodes."""
        self._top_table.set_name_filter(text.strip())
        self._data_table.set_name_filter(text.strip())
        self._tree_widget.highlight_search(text)

    def _on_search_enter(self) -> None:
        """On Enter: switch to list view and select first visible result."""
        self._switch_view("list")
        self._top_table.select_first()


    def _on_detail_tab_changed(self, index: int) -> None:
        """Lazy-load Top Taxa and Assembly panels on first visit."""
        if index == 1 and getattr(self, "_top_taxa_needs_load", False) and self._tree_data is not None:
            self._top_taxa_needs_load = False
            self._top_taxa_panel.load_tree(self._tree_data, self._samples)
            self._top_taxa_panel.set_db_path(getattr(self, "_db_path", ""))
        elif index == 2 and getattr(self, "_assembly_needs_load", False) and getattr(self, "_db_path", ""):
            self._assembly_needs_load = False
            self._assembly_panel.set_data(self._tree_data, self._samples, self._sample_colors)
            self._assembly_panel.set_db_path(self._db_path)

    def open_db_dialog(self) -> None:
        start_dir = self._settings.value("mainWindow/lastOpenDir", "")
        path = _open_file_with_path_bar(
            self, "Load sample(s)", str(start_dir),
            "Fillet viewer (*.fillet *.fltcomp *.fltmerge *.viewer.sqlite *.sqlite);;All files (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastOpenDir", str(Path(path).parent))

        if self._db is not None:
            from qtpy.QtWidgets import QDialog, QVBoxLayout, QLabel, QHBoxLayout
            dlg = QDialog(self)
            dlg.setWindowTitle("Load sample(s)")
            dlg.setMinimumWidth(380)
            vbox = QVBoxLayout(dlg)
            vbox.addWidget(QLabel(
                f"<b>{Path(path).name}</b><br><br>"
                "A database is already open. How would you like to load this file?"
            ))
            hbox = QHBoxLayout()
            from qtpy.QtWidgets import QPushButton
            btn_replace = QPushButton("Replace current")
            btn_new_win = QPushButton("Open new window")
            btn_cancel  = QPushButton("Cancel")
            btn_replace.setDefault(True)
            hbox.addWidget(btn_replace)
            hbox.addWidget(btn_new_win)
            hbox.addWidget(btn_cancel)
            vbox.addLayout(hbox)
            result = [None]
            btn_replace.clicked.connect(lambda: [result.__setitem__(0, "replace"), dlg.accept()])
            btn_new_win.clicked.connect(lambda: [result.__setitem__(0, "new_win"), dlg.accept()])
            btn_cancel.clicked.connect(dlg.reject)
            if dlg.exec() != QDialog.Accepted or result[0] is None:
                return
            if result[0] == "new_win":
                new_win = FilletMainWindow()
                new_win.show()
                new_win.open_db(path)
                self._child_windows = getattr(self, '_child_windows', [])
                self._child_windows.append(new_win)
                return
            # else fall through to replace

        self.open_db(path)

    def open_db(self, path: str) -> None:
        _gui_log.info("Opening database: %s", path)
        # Show loading indicator
        self._stack.setCurrentIndex(3)
        self._welcome_hint.hide()
        self._welcome_open_btn.hide()
        self._welcome_loading_label.setText(f"Loading {Path(path).name}…")
        self._welcome_loading_label.show()
        self._loading_start(f"Loading {Path(path).name[:24]}…")
        QApplication.processEvents()

        # Cancel any in-flight load worker.  Keep the Python object alive in
        # _retiring_workers until Qt signals the thread has fully exited — dropping
        # the reference while the thread is still running causes a segfault on
        # some PyQt5 builds ("QThread: Destroyed while thread is still running").
        if getattr(self, '_db_load_worker', None) is not None:
            old = self._db_load_worker
            self._db_load_worker = None
            old.quit()
            self._retiring_workers.append(old)
            old.finished.connect(
                lambda o=old: self._retiring_workers.remove(o)
                if o in self._retiring_workers else None
            )

        worker = _DbLoadWorker(path)
        self._db_load_worker = worker
        self._db_load_path = path

        def _retire(w=worker):
            """Move worker to retiring list so it stays alive until Qt cleans up."""
            if self._db_load_worker is w:
                self._db_load_worker = None
            self._retiring_workers.append(w)
            w.finished.connect(
                lambda ww=w: self._retiring_workers.remove(ww)
                if ww in self._retiring_workers else None
            )

        def _on_loaded(db, meta, payload):
            _retire()
            self._finish_open_db(db, meta, payload, path)

        def _on_error(msg):
            _retire()
            self._welcome_loading_label.hide()
            self._welcome_hint.show()
            self._welcome_open_btn.show()
            self._loading_done(briefly=False)
            QMessageBox.critical(self, "Error opening database", msg)
            self._status_label.setText("Error opening database")

        worker.done.connect(_on_loaded)
        worker.error.connect(_on_error)
        worker.progress.connect(self._loading_update)
        worker.start()

    def _finish_open_db(self, db, meta: dict, payload: dict, path: str) -> None:
        try:
            self._welcome_loading_label.setText(f"Rendering {Path(path).name}…")
            QApplication.processEvents()

            self._db = db
            self._samples = json.loads(meta.get("samples", "[]"))
            self._sample_colors = {
                sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)]
                for i, sid in enumerate(self._samples)
            }
            self._status_label.setText(f"Loading {Path(path).name}…")
            QApplication.processEvents()

            self._loading_update(96, 100)
            self._tree_data = payload.get("tree")
            self._lineage_map = {}
            self._node_map = {}
            if self._tree_data:
                self._build_lineage_map(self._tree_data, [])
            self._sync_sel_panel_node_map()
            self.setWindowTitle(f"Fillet — {Path(path).name}")
            self._merged_sources = [path]
            if getattr(self, "_analysis_panel", None) is not None:
                # the evidence-heatmap export reads this path; it must follow the file now open, not the file the
                # Analysis view last loaded (set_db_path proper still runs when the view loads)
                self._analysis_panel._export_db_path = path
            self._act_save_merged.setEnabled(False)
            self._act_reload.setEnabled(True)
            self._act_save_proj.setEnabled(True)
            self._act_export_compressed.setEnabled(True)
            self._settings.setValue("mainWindow/lastDb", path)
            self._add_to_recent(path)
            self._sample_filter.set_samples(self._samples, self._sample_colors, db_path=path)
            effective = self._sample_filter.get_typed_colors()
            self._sample_colors = effective
            self._detail_panel.set_sample_colors(effective)
            self._populate_metadata_panel()
            # Populate software panel from meta table (versions_json key)
            try:
                _meta = self._db.meta()
                self._software_panel.load_from_meta(_meta)
            except Exception:
                pass
            # Populate pipeline parameters panel
            try:
                _pp_rows = self._db.con.execute(
                    "SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'"
                ).fetchall()
                self._params_panel.load_params({r[0]: r[1] for r in _pp_rows})
            except Exception:
                self._params_panel.load_params({})
            # RELIC spider run context (alignment mode, UDG, blank control,
            # library damage) -- built once per opened .fillet, shared by the
            # spider chart and the tree's mini glyphs.
            try:
                from ..authenticity_spokes import context_from_fillet_connection
                from . import tree_graphics as _tg
                _sctx = context_from_fillet_connection(self._db.con)
                self._detail_panel.set_spoke_context(_sctx)
                _tg.set_spoke_context(_sctx)
                self._auth_panel.set_spoke_context(_sctx)
                self._cov_panel.set_spoke_context(_sctx)
            except Exception:
                # Never keep the PREVIOUS file's run context (alignment mode, UDG,
                # blank, library tick): reset both holders to the legacy fallbacks.
                try:
                    from . import tree_graphics as _tg
                    self._detail_panel.set_spoke_context(None)
                    _tg.set_spoke_context(None)
                    self._auth_panel.set_spoke_context(None)
                    self._cov_panel.set_spoke_context(None)
                except Exception:
                    pass
            marks = self._load_review_marks()
            self._tree_widget.set_review_marks(marks)
            self._top_table.set_review_marks(marks)
            QApplication.processEvents()

            self._loading_update(98, 100)
            self._loading_lbl.setText("Building tree…")
            QApplication.processEvents()
            QApplication.setOverrideCursor(Qt.WaitCursor)
            try:
                self._refresh_views()
            finally:
                QApplication.restoreOverrideCursor()

            # Show tree
            QApplication.processEvents()
            self._welcome_loading_label.hide()
            self._welcome_hint.show()
            self._welcome_open_btn.show()
            self._switch_view("tree")
            QApplication.processEvents()  # flush layout so viewport has correct size

            # Auto-expand only for small single-sample datasets; large/multi-sample
            # files stay smart-collapsed for a fast initial load (Ctrl++ to expand).
            try:
                _n_taxa = self._db.con.execute("SELECT COUNT(*) FROM taxon").fetchone()[0]
            except Exception:
                _n_taxa = 0
            _render_cost = _n_taxa * max(len(self._samples), 1)
            _tree_collapsed = _render_cost > 500
            if not _tree_collapsed:
                self._loading_update(99, 100)
                self._loading_lbl.setText("Expanding tree…")
                QApplication.processEvents()
                self._tree_expand_all()
            else:
                # Fit the smart-collapsed tree to the viewport
                if hasattr(self._tree_widget, "_auto_compact_fit"):
                    self._tree_widget._auto_compact_fit()
                elif hasattr(self._tree_widget, "_fit_all"):
                    self._tree_widget._fit_all()

            self._loading_done()

            try:
                n_reads = self._db.total_reads()
            except Exception:
                n_reads = 0
            # Reuse _n_taxa from the expand decision above (avoids a second COUNT query).
            n_taxa = _n_taxa
            try:
                n_dark = self._db.con.execute("SELECT COUNT(*) FROM dark_taxon").fetchone()[0]
            except Exception:
                n_dark = 0
            _gui_log.info(
                "Database loaded: %s — %d sample(s), %d reads, %d taxa",
                Path(path).name, len(self._samples), n_reads, n_taxa,
            )
            self.log_window.log_db_opened(
                path, meta, self._samples, n_reads, n_taxa, n_dark,
            )
            _status_hint = "  ·  Ctrl++ to expand tree" if _tree_collapsed else ""
            self._status_label.setText(
                f"{Path(path).name}  ·  {len(self._samples)} sample(s)  ·  "
                f"{n_reads:,} total reads{_status_hint}"
            )
            self._aln_panel.clear()
            self._cov_panel.clear()
            self._dmg_panel.clear()
            self._tab_keys.clear()
            self._bottom_stopped.clear()
            self._bottom_declined.clear()
            self._dmg_panel.set_sample_colors(self._sample_colors)
            self._db_path = path
            try:
                self._cache_hint.set_file(path)
            except Exception:
                pass                            # a hint must never break a file open
            self._top_taxa_needs_load = True    # loaded lazily on first "Top Taxa" tab visit
            self._assembly_needs_load = True    # loaded lazily on first "Assembly" tab visit
            if hasattr(self, "_sim_summary_panel"):
                try:
                    self._sim_summary_panel.set_db_path(path)
                except Exception:
                    pass  # non-critical dock -- never block DB load on a summary refresh failure
            db_hash = _hash_path(path)
            self._db_hash = db_hash
            self._bookmarks_panel.set_db_hash(db_hash)
            self._detail_panel.set_db_hash(db_hash)
            if hasattr(self, "_sel_panel"):
                self._sel_panel.set_db_hash(db_hash)
            self._rebuild_saved_selections_menu()
            self._populate_comparison_combos()
            self._cmp_btn.setChecked(False)
            self._cmp_btn.setText("Compare")
            self._tree_widget.set_comparison_mode(False)
            self._bottom_bar.reset_for_new_db()
            self._inspect_dock.setVisible(True)
            _after(self, 200, lambda: None if self._bottom_bar.is_expanded() else self._on_inspector_collapse())
            # W39: the old "widen the detail dock to 340 px on first load" step is gone (the right dock started
            # too wide); defaults are now applied by apply_default_dock_widths() (see DOCK_LAYOUT_VERSION).
            tax_warn = self._db.taxonomy_age_warning()
            if tax_warn:
                QMessageBox.warning(self, "Taxonomy may be outdated", tax_warn)
        except Exception as e:
            self._welcome_loading_label.hide()
            self._welcome_hint.show()
            self._welcome_open_btn.show()
            self._loading_done(briefly=False)
            QMessageBox.critical(self, "Error opening database", str(e))
            self._status_label.setText("Error opening database")

    def _populate_metadata_panel(self) -> None:
        """Fill the Metadata tab: the user's own notes (QSettings) plus the launch-wizard sample-sheet values for the
        samples of the open file (fillet.sample_sheet: run folder copy of the sheet, else the file's sample_meta table)."""
        self._metadata_panel.populate(self._samples, self._db_hash)
        try:
            from ..sample_sheet import load_for_samples
            # _db_path is only set later in the open sequence; _merged_sources is set first (several files when merged)
            sources = list(getattr(self, "_merged_sources", None) or []) or [getattr(self, "_db_path", None)]
            info = None
            for src in sources:
                info = load_for_samples(src, self._samples)
                if info.has_data():
                    break
        except Exception:
            _gui_log.exception("sample sheet lookup failed")
            info = None
        self._metadata_panel.set_sheet(info)

    # ── User-assigned tier T6 (reversible override; see fillet.user_tier) ─────────────────────────────────
    def _user_tier_hash(self) -> str:
        """Store key of the open file's user T6 marks: the file's content identity (name + the build's ``created_at`` stamp, else
        resolved path + size), so a rerun that rewrites the same path starts clean and the same file opened through another
        mount path keeps its marks. Marks saved under the old path-string key are copied across once."""
        sources = getattr(self, "_merged_sources", None)
        if not sources:
            return ""
        import os
        src = sources[0]
        try:
            st = os.stat(src)
            stamp = (src, st.st_mtime_ns, st.st_size)
        except OSError:
            return _hash_path(src)                    # unreadable file: the legacy key keeps whatever was saved
        cache = getattr(self, "_user_tier_key_cache", None)
        if cache is None:
            cache = self._user_tier_key_cache = {}
        if stamp in cache:
            return cache[stamp]
        created = ""
        try:
            import sqlite3
            con = sqlite3.connect("file:%s?mode=ro" % src, uri=True)
            try:
                row = con.execute("SELECT value FROM meta WHERE key='created_at'").fetchone()
                created = str(row[0]) if row and row[0] else ""
            finally:
                con.close()
        except Exception:                             # noqa: BLE001 - no stamp: fall back to resolved path + size
            created = ""
        from .. import user_tier as _ut
        key = _ut.content_key(src, created, st.st_size)
        try:
            _ut.migrate_legacy(self._settings, key, _hash_path(src))
        except Exception:                             # noqa: BLE001
            pass
        cache[stamp] = key
        return key

    def _apply_user_tiers(self) -> int:
        """Make the in-memory tree carry this file's user T6 marks (loaded from the same store as the review marks).
        The computed tier columns in the .fillet are never touched; metrics keep ``authenticity_tier_computed``."""
        from .. import user_tier as _ut
        h = self._user_tier_hash()
        if getattr(self, "_user_tier_hash_loaded", None) != h:
            self._user_tiers = _ut.load_overrides(self._settings, h)
            self._user_tier_hash_loaded = h
        return _ut.apply_overrides(self._tree_data, getattr(self, "_user_tiers", set()))

    def _current_user_t6(self) -> List[str]:
        """The open file's user T6 marks (taxids), for exports that re-read the .fillet from disk."""
        from .. import user_tier as _ut
        h = self._user_tier_hash()
        if h and getattr(self, "_user_tier_hash_loaded", None) != h:
            self._user_tiers = _ut.load_overrides(self._settings, h)
            self._user_tier_hash_loaded = h
        return sorted(getattr(self, "_user_tiers", set()) or ()) if h else []

    def _on_user_tier_requested(self, taxid: str, mark: bool, descendants: bool) -> None:
        """Right-click 'Mark as T6 (user contaminant)' / 'Restore computed tier' (this node, or node + descendants as the
        tree is now).  Stored with the other user marks; nothing computed is overwritten."""
        from .. import user_tier as _ut
        node = self._node_map.get(str(taxid)) if self._node_map else None
        h = self._user_tier_hash()
        if node is None or not h:
            return
        taxids = _ut.subtree_taxids(node) if descendants else [str(taxid)]
        if getattr(self, "_user_tier_hash_loaded", None) != h:
            self._user_tiers = _ut.load_overrides(self._settings, h)
            self._user_tier_hash_loaded = h
        _ut.store_overrides(self._settings, h, taxids, mark)
        self._user_tiers = (set(self._user_tiers) | set(taxids)) if mark else (set(self._user_tiers) - set(taxids))
        _ut.apply_overrides(self._tree_data, self._user_tiers)
        self._after_user_tier_change()
        what = "marked as T6 (user-assigned)" if mark else "restored to the computed tier"
        self._status_label.setText(f"{len(taxids)} {'taxon' if len(taxids) == 1 else 'taxa'} {what}" + (" (this node and its descendants)" if descendants else ""))

    def _after_user_tier_change(self) -> None:
        """Refresh every view that shows a tier after the overrides changed (Krona is not touched)."""
        self._tree_widget.refresh_user_tiers()
        self._apply_tree_filters()
        if getattr(self, "_analysis_panel", None) is not None:
            self._analysis_panel.refresh_user_marks()                   # Community mode re-renders on a mark change
        self._top_table._render()
        self._update_legend_badge_counts()
        win = getattr(self, "_sim_explorer_window", None)
        if win is not None:
            try:
                win.set_user_t6(self._current_user_t6())            # an open FP Explorer follows the new marks
            except Exception:
                pass
        self._dirty_views = set(getattr(self, "_dirty_views", set())) | {"data", "analyze", "dark_taxa"}
        _idx_to_mode = {5: "data", 6: "analyze", 7: "dark_taxa"}
        _curr = _idx_to_mode.get(self._stack.currentIndex())
        # the user's ticked samples in the Analysis panel survive this refresh (also when it loads later, on first
        # visit; _refresh_views, i.e. a toolbar sample / filter change, clears the flag)
        self._keep_analysis_ticks = True
        if _curr is not None:
            self._load_view(_curr)
        sel = getattr(self._tree_widget, "_selected_taxid", None)
        if sel and sel in self._node_map:
            try:
                self._on_node_selected(self._node_map[sel])
            except Exception:
                pass

    def _refresh_views(self) -> None:
        if self._tree_data is None:
            return
        self._keep_analysis_ticks = False
        self._apply_user_tiers()
        rank = self._rank_combo.currentText()
        selected = self._sample_filter.selected_samples()
        support = self._support_key
        effective = self._sample_filter.get_typed_colors()
        self._sample_colors = effective
        self._detail_panel.set_sample_colors(effective)
        self._dmg_panel.set_sample_colors(effective)
        sample_types = {sid: self._sample_filter._get_type(sid) for sid in self._samples}
        self._legend_panel.update_legend(effective, sample_types)
        self._tree_widget.load_tree(
            self._tree_data, self._samples,
            selected_samples=selected,
            support_filter=support,
            sample_colors=effective,
        )
        # Re-apply color mode and clade/rank filters — load_tree resets the scene
        # but does not know about the toolbar combo state.
        self._update_simulation_color_mode_gate()
        self._update_simulation_explorer_state()
        self._tree_widget.set_color_by(self._color_by_combo.currentData())
        self._legend_panel.set_color_mode(self._color_by_combo.currentData())
        self._update_legend_badge_counts()
        self._apply_tree_filters()
        # Mark list/krona/data/analyze/dark_taxa dirty — built lazily when the
        # user first visits. For large multi-sample comparison files this
        # avoids 20–60 s of upfront work (dark_taxa joined this lazy-load
        # group 2026-07-24 when it moved off its own dock-visibility trigger).
        self._dirty_views = {"list", "krona", "data", "analyze", "dark_taxa"}
        # If a non-tree view is already on screen (e.g. filter changed while in list),
        # reload it immediately so the visible content stays in sync.
        _idx_to_mode = {0: "list", 2: "krona", 5: "data", 6: "analyze", 7: "dark_taxa"}
        _curr = _idx_to_mode.get(self._stack.currentIndex())
        if _curr in self._dirty_views:
            self._load_view(_curr)
        self._refresh_inspector_panels_if_visible()

    def _refresh_inspector_panels_if_visible(self) -> None:
        """2026-07 audit finding: neither damage_panel.py nor coverage_panel.py
        (nor alignment_panel.py) refreshed when the Samples-tab filter changed
        -- once loaded for a taxon, all 3 kept showing data computed under a
        STALE sample selection until the user re-clicked the taxon. Re-run the
        currently-inspected taxon's aln/cov/dmg loads with the latest
        selection, but only when the inspector dock is actually open --
        otherwise every filter tweak would eagerly load data nobody is
        looking at, or unexpectedly pop the dock open/resize it (unlike
        _on_inspector_load(), this never touches dock visibility/size)."""
        if not self._inspect_dock.isVisible() or self._db is None:
            return
        multi = self._tree_widget._multi_selected_taxids
        if len(multi) > 1 and self._overlay_groups:
            self._load_overlay_panels()
            return
        taxids, name = self._get_inspector_taxids()
        if not taxids:
            return
        selected = self._sample_filter.selected_samples()
        self._aln_panel.load_reads(taxids, name, self._db, selected)
        node_metrics = (self._last_selected_node or {}).get("metrics")
        self._cov_panel.load_coverage(taxids, name, self._db, selected, node_metrics)
        self._dmg_panel.load_damage(taxids, name, self._db, selected)

    def _load_view(self, mode: str) -> None:
        """Build one non-tree view on demand (lazy-load on first visit after a data change)."""
        if self._tree_data is None:
            return
        if mode not in getattr(self, "_dirty_views", set()):
            return
        rank = self._rank_combo.currentText()
        selected = self._sample_filter.selected_samples()
        support = self._support_key
        effective = self._sample_colors
        if mode == "list":
            self._top_table.load(self._tree_data, self._samples,
                                 rank_filter=rank, support_filter=support)
        elif mode == "krona":
            self._krona_panel.load_tree(self._tree_data, self._samples,
                                        selected_samples=selected, support_filter=support)
        elif mode == "data":
            # 2026-07-24: this view used to genuinely freeze the GUI thread
            # for several seconds on a real production file (root cause was
            # a Qt setData() misuse in TaxaDataTable._render(), now fixed --
            # see that method's comments). Still wrapped in the loading API
            # for consistency with every other panel and as a safety net
            # against a future file large enough to make this slow again.
            self._loading_start("Loading data table…")
            self._data_table.load(self._tree_data, self._samples)
            self._loading_done()
        elif mode == "dark_taxa":
            if self._db is not None:
                self._dark_taxid_panel.load_from_db_path(self._db.path)
        elif mode == "analyze":
            self._analysis_panel.set_db_path(self._db_path)
            self._analysis_panel.set_data(self._tree_data, self._samples, effective,
                                          active_samples=selected,
                                          keep_ticks=bool(getattr(self, "_keep_analysis_ticks", False)))
            self._keep_analysis_ticks = False
        self._dirty_views.discard(mode)

    def _switch_view(self, mode: str) -> None:
        _gui_log.info("Switching to view: %s", mode)
        idx = {"list": 0, "tree": 1, "krona": 2, "batch": 4, "data": 5, "analyze": 6,
               "dark_taxa": 7}.get(mode, 1)
        self._stack.setCurrentIndex(idx)
        for btn, m in [
            (self._btn_list,    "list"),
            (self._btn_tree,    "tree"),
            (self._btn_krona,   "krona"),
            (self._btn_data,    "data"),
            (self._btn_batch,   "batch"),
            (self._btn_analyze, "analyze"),
        ]:
            btn.setChecked(m == mode)
        # Sync view mode combo without re-triggering _switch_view
        if hasattr(self, "_view_mode_combo"):
            combo_idx = self._view_mode_combo.findData(mode)
            if combo_idx >= 0:
                self._view_mode_combo.blockSignals(True)
                self._view_mode_combo.setCurrentIndex(combo_idx)
                self._view_mode_combo.blockSignals(False)
        for act, m in [
            (self._act_list,         "list"),
            (self._act_tree,         "tree"),
            (self._act_krona,        "krona"),
            (self._act_data,         "data"),
            (self._act_analyze_view, "analyze"),
            (self._act_analyze,      "analyze"),
            (self._act_dark_taxa_view, "dark_taxa"),
        ]:
            act.setChecked(m == mode)
        # Lazy-load view on first visit if it was deferred during the last data load.
        if mode in getattr(self, "_dirty_views", set()):
            self._load_view(mode)
        # Re-sync the Analyze tab's taxa checklist from the tree's CURRENT
        # selection every time this view is entered -- not just on first/dirty
        # load, which previously left the checklist showing "nothing selected"
        # (or a stale prior selection) even when several taxa were checked in
        # the tree (2026-07-23).
        if mode == "analyze" and self._tree_data is not None:
            self._analysis_panel.set_selection(self._tree_widget.get_selected_taxids())

    def _apply_tree_filters(self) -> None:
        """Apply rank + clade filters together (rank first, then clade on top)."""
        if self._tree_data is None:
            return
        rank = self._rank_combo.currentText()
        clade_taxid = self._clade_combo.currentData()
        self._tree_widget.collapse_to_rank(rank)
        if clade_taxid is not None:
            self._tree_widget.collapse_to_clade(clade_taxid)

    def _on_rank_filter(self, rank: str) -> None:
        _gui_log.info("Rank filter → %s", rank)
        self._top_table.set_rank_filter(rank)
        self._apply_tree_filters()

    def _on_clade_filter(self, _index: int) -> None:
        clade_taxid = self._clade_combo.currentData()
        clade_name = self._clade_combo.currentText()
        _gui_log.info("Clade filter → %s (taxid=%s)", clade_name, clade_taxid)
        self._apply_tree_filters()

    def _on_node_selected(self, node: dict) -> None:
        # Re-entrancy guard: cross-widget sync (e.g. list→tree) can re-emit
        # node_selected; the second call is redundant and causes the "1 behind" glitch.
        if getattr(self, "_node_selection_active", False):
            return
        self._node_selection_active = True
        try:
            self._on_node_selected_impl(node)
        finally:
            self._node_selection_active = False

    def _on_node_selected_impl(self, node: dict) -> None:
        taxid = str(node.get("taxid", ""))
        m = node.get("metrics") or {}
        name = node.get("name") or taxid
        rank = node.get("rank") or "no rank"
        reads = int(m.get("hard_reads") or 0)
        _tier  = m.get("authenticity_tier")
        _badge = m.get("authenticity_badge") or ""
        _tier_str = f"  tier {_tier}{_TIER_GLYPHS.get(_tier, '') if _badge else ''}" if _tier is not None else ""
        _gui_log.info(
            "Selected: %s  (taxid=%s  rank=%s  reads=%s%s)",
            name, taxid, rank, f"{reads:,}", _tier_str,
        )

        # Fast path: update state + status bar immediately so UI feels responsive
        if self._db is not None:
            self._last_selected_taxid = taxid
            self._last_selected_name = name
            self._last_selected_node = node
        from ..authenticity_spokes import node_mean_damage_score   # W41b (B7): pooled, non-blank, hard-read-weighted
        dmg = node_mean_damage_score(m)
        tier = m.get("authenticity_tier")
        badge = m.get("authenticity_badge") or ""
        parts = [f"{name}  ·  {rank}  ·  {reads:,} reads"]
        if dmg > 0:
            parts.append(f"mean damage score {dmg * 100:.1f}%")
        if tier is not None:
            parts.append(f"tier {tier} {_TIER_GLYPHS.get(tier, '') if badge else ''}")
        self._status_label.setText("  ".join(parts))
        self._bottom_bar.set_selection(name, reads)

        cur = self._stack.currentIndex()
        if cur == 0:
            self._tree_widget.select_taxid_silent(taxid)

        # Defer heavy updates to after the event loop returns so the tree selection
        # ring paints before we block the GUI thread on HTML/SQL work.
        def _slow_updates() -> None:
            lineage = self._lineage_map.get(taxid, [])
            selected_samples = self._sample_filter.selected_samples()
            deconv = self._load_deconvolution(taxid, selected_samples)
            node["deconvolution"] = deconv
            self._detail_panel.show_node(node, lineage=lineage)
            if cur == 1:
                self._sync_list_to_taxid(taxid)
            self._sync_data_table_to_taxid(taxid)
            if taxid:
                self._lookup_panel.set_taxon(taxid, name)
            self._analysis_panel.set_selection([taxid] if taxid else [])
            if self._db is not None and hasattr(self, "_auth_panel"):
                self._auth_panel.load_node(node)
            if hasattr(self, "_aln_panel"):
                self._aln_panel.set_taxon_metrics(m)

        _after(self, 0, _slow_updates)

    def _on_selection_cleared(self) -> None:
        """Handle click-on-empty-space deselection from the tree widget."""
        self._detail_panel.clear()
        _path = getattr(self, "_db_load_path", None)
        self._status_label.setText(
            f"Database: {Path(_path).name}" if _path else "No selection"
        )
        self._bottom_bar.set_selection("", 0)

    def _load_deconvolution(
        self, taxid: str, sample_ids: Optional[List[str]]
    ) -> Optional[List[dict]]:
        """Query deconvolution results for taxid from the loaded DB, if available.

        sample_ids is None -> no filter active (query all samples); [] -> the
        user explicitly selected zero samples (return nothing, no query
        needed); a populated list -> filter to those sample_ids. A bare
        truthy check here previously collapsed None and [] into the same
        "query all samples" behavior -- the same bug class already fixed at
        every other selected_samples() consumer in this file.
        """
        if self._db is None or not taxid:
            return None
        if sample_ids is not None and not sample_ids:
            return None
        try:
            conn = self._db.con  # direct sqlite3 connection on ViewerDB
            cur = conn.cursor()
            # Check whether the deconvolution table exists
            cur.execute(
                "SELECT name FROM sqlite_master WHERE type='table' AND name='deconvolution'"
            )
            if cur.fetchone() is None:
                return None
            if sample_ids is not None:
                placeholders = ",".join("?" * len(sample_ids))
                cur.execute(
                    f"SELECT species_name, proportion_mean, proportion_ci_low, "
                    f"proportion_ci_high, bayes_factor "
                    f"FROM deconvolution "
                    f"WHERE clade_taxid=? AND sample_id IN ({placeholders}) "
                    f"ORDER BY proportion_mean DESC",
                    [taxid] + list(sample_ids),
                )
            else:
                cur.execute(
                    "SELECT species_name, proportion_mean, proportion_ci_low, "
                    "proportion_ci_high, bayes_factor "
                    "FROM deconvolution "
                    "WHERE clade_taxid=? "
                    "ORDER BY proportion_mean DESC",
                    (taxid,),
                )
            rows = cur.fetchall()
            if not rows:
                return None
            return [
                {
                    "name": r[0],
                    "proportion": float(r[1] or 0),
                    "ci_low": float(r[2] or 0),
                    "ci_high": float(r[3] or 0),
                    "bayes_factor": float(r[4] or 0),
                }
                for r in rows
            ]
        except Exception:
            return None

    # ── Multi-database merge ────────────────────────────────────────────────────

    def _merge_db_path(self, path: str) -> bool:
        """Internal: merge a single db path into the current view. Returns True on success."""
        try:
            import tempfile
            import os
            from ..viewer_sqlite import ViewerDB, merge_viewer_dbs
            new_meta = ViewerDB(path).meta()
            new_samples: List[str] = json.loads(new_meta.get("samples", "[]"))
            overlap = [s for s in new_samples if s in self._samples]
            # skip duplicates silently when called non-interactively
            with tempfile.NamedTemporaryFile(suffix=".viewer.sqlite", delete=False) as tf:
                tmp_path = tf.name
            merge_viewer_dbs(self._merged_sources + [path], tmp_path)
            merged_db = ViewerDB(tmp_path)
            merged_meta = merged_db.meta()
            self._db = merged_db
            self._samples = json.loads(merged_meta.get("samples", "[]"))
            self._sample_colors = {
                sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)]
                for i, sid in enumerate(self._samples)
            }
            payload = merged_db.payload()
            self._tree_data = payload.get("tree")
            self._lineage_map = {}
            self._node_map = {}
            if self._tree_data:
                self._build_lineage_map(self._tree_data, [])
            self._sync_sel_panel_node_map()
            self._merged_sources.append(path)
            self._act_save_merged.setEnabled(True)
            self._sample_filter.set_samples(
                self._samples, self._sample_colors, db_path=self._merged_sources[0]
            )
            effective = self._sample_filter.get_typed_colors()
            self._sample_colors = effective
            self._detail_panel.set_sample_colors(effective)
            self._populate_metadata_panel()
            self._top_taxa_panel.load_tree(self._tree_data, self._samples)
            self._top_taxa_panel.set_db_path(self._merged_sources[0])
            self._assembly_needs_load = True    # merged DB — reload assembly on next tab visit
            self._populate_comparison_combos()
            os.unlink(tmp_path)
            return True
        except Exception as exc:
            QMessageBox.critical(self, "Error merging database", str(exc))
            return False

    def open_additional_db(self) -> None:
        """Merge another .fillet into the current in-memory view."""
        if self._db is None:
            QMessageBox.information(
                self, "No database open",
                "Open a primary database first, then use 'Add samples' to merge more.",
            )
            return
        start = self._settings.value("mainWindow/lastOpenDir", "")
        path, _ = QFileDialog.getOpenFileName(
            self, "Add samples from database", str(start),
            "Fillet viewer (*.fillet *.fltcomp *.fltmerge *.viewer.sqlite *.sqlite);;All files (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastOpenDir", str(Path(path).parent))
        if path in self._merged_sources:
            QMessageBox.information(self, "Already loaded",
                                    f"'{Path(path).name}' is already part of this view.")
            return
        try:
            from ..viewer_sqlite import ViewerDB
            new_db = ViewerDB(path)
            new_meta = new_db.meta()
            new_db.con.close()
            new_samples: List[str] = json.loads(new_meta.get("samples", "[]"))
            overlap = [s for s in new_samples if s in self._samples]
            if overlap:
                reply = QMessageBox.question(
                    self, "Duplicate sample IDs",
                    f"These sample IDs already exist in the current view:\n"
                    f"{', '.join(overlap)}\n\n"
                    f"The existing data will be kept and the duplicate(s) skipped.\n"
                    f"Continue?",
                    QMessageBox.Yes | QMessageBox.No,
                )
                if reply != QMessageBox.Yes:
                    return

            import tempfile
            with tempfile.NamedTemporaryFile(suffix=".viewer.sqlite", delete=False) as tf:
                tmp_path = tf.name

            self._loading_start(f"Merging {Path(path).name[:20]}…")
            self._status_label.setText(f"Merging {Path(path).name}…")

            self._merge_worker = _MergeWorker(list(self._merged_sources), path, tmp_path)
            self._merge_new_path = path
            self._merge_worker.done.connect(self._on_additional_db_merged)
            self._merge_worker.error.connect(self._on_merge_error)
            self._merge_worker.start()

        except Exception as exc:
            self._loading_done(briefly=False)
            QMessageBox.critical(self, "Error merging database", str(exc))
            self._status_label.setText("Error merging database")

    def _on_additional_db_merged(self, merged_db, merged_meta, payload, tmp_path: str) -> None:
        import os
        path = self._merge_new_path
        self._db = merged_db
        self._samples = json.loads(merged_meta.get("samples", "[]"))
        self._sample_colors = {
            sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)]
            for i, sid in enumerate(self._samples)
        }
        self._tree_data = payload.get("tree")
        self._lineage_map = {}
        self._node_map = {}
        if self._tree_data:
            self._build_lineage_map(self._tree_data, [])
        self._sync_sel_panel_node_map()

        self._merged_sources.append(path)
        self._act_save_merged.setEnabled(True)

        self._sample_filter.set_samples(
            self._samples, self._sample_colors,
            db_path=self._merged_sources[0],
        )
        effective = self._sample_filter.get_typed_colors()
        self._sample_colors = effective
        self._detail_panel.set_sample_colors(effective)
        self._populate_metadata_panel()
        self._refresh_views()
        if self._stack.currentIndex() == 3:
            self._switch_view("tree")

        src_names = " + ".join(Path(p).name for p in self._merged_sources)
        try:
            n_reads = self._db.total_reads()
        except Exception:
            n_reads = 0
        self.setWindowTitle(f"Fillet — {src_names}")
        self._status_label.setText(
            f"{len(self._merged_sources)} databases merged  ·  "
            f"{len(self._samples)} sample(s)  ·  {n_reads:,} total reads"
        )
        try:
            os.unlink(tmp_path)
        except OSError:
            pass
        self._loading_done()

    def _on_merge_error(self, msg: str) -> None:
        self._loading_done(briefly=False)
        QMessageBox.critical(self, "Error merging database", msg)
        self._status_label.setText("Error merging database")

    def save_merged_db(self) -> None:
        """Save the current merged in-memory view as a new .fillet database on disk."""
        if self._db is None or len(self._merged_sources) < 2:
            QMessageBox.information(self, "Nothing to save",
                                    "Load multiple databases first to create a combined view.")
            return
        start = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save combined database", str(start),
            "Fillet viewer (*.fillet *.fltcomp);;All files (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        try:
            self._loading_start(f"Saving {Path(path).name[:20]}…")
            QApplication.processEvents()
            from ..viewer_sqlite import merge_viewer_dbs
            result = merge_viewer_dbs(self._merged_sources, path)
            skipped = result.get("conflicts", [])
            self._loading_done()
            msg = f"Combined database saved to:\n{path}\n\n{len(result['samples'])} samples included."
            if skipped:
                msg += f"\n\n{len(skipped)} duplicate sample(s) were skipped: {', '.join(skipped)}"
            QMessageBox.information(self, "Saved", msg)
            self._add_to_recent(path)
        except Exception as exc:
            self._loading_done(briefly=False)
            QMessageBox.critical(self, "Error saving database", str(exc))

    # ── Merge & Reclassify ────────────────────────────────────────────────────

    def _open_merge_dialog(self) -> None:
        if self._db is None:
            QMessageBox.information(self, "No database open", "Open a database first.")
            return
        from .merge_dialog import MergeSamplesDialog
        dlg = MergeSamplesDialog(self._db, parent=self)
        dlg.merge_done.connect(self._on_merge_done)
        dlg.exec()

    def _on_merge_done(self, out_path: str) -> None:
        """Open merged output in the viewer after a successful reclassification."""
        if Path(out_path).exists():
            self.open_db(out_path)

    # ── Reload ─────────────────────────────────────────────────────────────────

    def _reload_current_db(self) -> None:
        """Reload all merged sources from disk (useful after re-running classify)."""
        if not self._merged_sources:
            return
        sources = list(self._merged_sources)
        self.open_db(sources[0])
        for extra in sources[1:]:
            if Path(extra).exists():
                self._merge_db_path(extra)
        if len(sources) > 1:
            self._refresh_views()
            if self._stack.currentIndex() == 3:
                self._switch_view("tree")

    # ── Project file (save / load) ─────────────────────────────────────────────

    def save_project(self) -> None:
        """Save current workspace to a JSON project file.

        Captures: database sources, sample ordering, sample types/groups,
        review marks, per-taxon notes, and bookmarks.
        """
        if not self._merged_sources:
            QMessageBox.information(self, "No database", "Open a database first.")
            return
        start = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Fillet project", str(start),
            "Fillet project (*.fillet_project.json);;JSON (*.json);;All (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        db_hash = _hash_path(self._merged_sources[0])
        sample_types = {
            sid: self._sample_filter._get_type(sid)
            for sid in self._samples
            if self._sample_filter._get_type(sid) != "unset"
        }
        # Read review marks from QSettings
        self._settings.beginGroup(f"reviewMarks/{db_hash}")
        review_marks = {k: self._settings.value(k, "") for k in self._settings.childKeys()}
        self._settings.endGroup()
        # Read per-taxon notes from QSettings
        self._settings.beginGroup(f"taxonNotes/{db_hash}")
        notes = {k: self._settings.value(k, "") for k in self._settings.childKeys()}
        self._settings.endGroup()
        # Read bookmarks from QSettings
        raw_bk = self._settings.value(f"bookmarks/{db_hash}", "[]")
        try:
            bookmarks = json.loads(raw_bk)
        except Exception:
            bookmarks = []
        from .. import user_tier as _user_tier
        project = {
            "version": 2,
            "sources": self._merged_sources,
            "sample_order": list(self._samples),
            "sample_types": sample_types,
            "sample_groups": dict(self._sample_filter._groups),
            "review_marks": {k: v for k, v in review_marks.items() if v},
            "taxon_notes": {k: v for k, v in notes.items() if v},
            "bookmarks": bookmarks,
            "user_tier_t6": self._current_user_t6(),
        }
        Path(path).write_text(json.dumps(project, indent=2, ensure_ascii=False), encoding="utf-8")
        self._add_to_recent(path)
        QMessageBox.information(self, "Project saved", f"Project saved to:\n{path}")

    def open_project(self) -> None:
        """Load a .fillet_project.json workspace file."""
        start = self._settings.value("mainWindow/lastOpenDir", "")
        path, _ = QFileDialog.getOpenFileName(
            self, "Open Fillet project", str(start),
            "Fillet project (*.fillet_project.json *.json);;All (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastOpenDir", str(Path(path).parent))
        try:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
            sources: List[str] = data.get("sources", [])
            if not sources:
                QMessageBox.warning(self, "Empty project", "No database sources found.")
                return
            missing = [s for s in sources if not Path(s).exists()]
            if missing:
                reply = QMessageBox.question(
                    self, "Missing files",
                    "These files could not be found:\n" + "\n".join(missing)
                    + "\n\nContinue with the available files?",
                    QMessageBox.Yes | QMessageBox.No,
                )
                if reply != QMessageBox.Yes:
                    return
                sources = [s for s in sources if Path(s).exists()]
            if not sources:
                return
            self.open_db(sources[0])
            for extra in sources[1:]:
                self._merge_db_path(extra)
            db_hash = _hash_path(sources[0])
            # Restore sample ordering (v2+)
            saved_order = data.get("sample_order") or []
            if saved_order:
                ordered = [s for s in saved_order if s in self._samples]
                remaining = [s for s in self._samples if s not in ordered]
                self._samples = ordered + remaining
                self._sample_filter._samples = list(self._samples)
                self._sample_filter._rebuild_sample_rows()
            # Restore sample types
            for sid, type_key in (data.get("sample_types") or {}).items():
                if sid in self._sample_filter._checks:
                    self._sample_filter._set_type(sid, type_key)
            # Restore groups
            groups = data.get("sample_groups") or {}
            if groups:
                self._sample_filter._groups = groups
                self._sample_filter._save_groups()
                self._sample_filter._rebuild_group_row()
            # Restore review marks (v2+)
            saved_marks = data.get("review_marks") or {}
            if saved_marks:
                for taxid, mark in saved_marks.items():
                    self._settings.setValue(f"reviewMarks/{db_hash}/{taxid}", mark)
                self._tree_widget.set_review_marks(saved_marks)
                self._top_table.set_review_marks(saved_marks)
            # Restore the user-assigned T6 tiers (applied by _refresh_views below)
            if "user_tier_t6" in data:                  # the session's set REPLACES the stored one (older sessions lack the key)
                from .. import user_tier as _ut
                _saved_t6 = {str(t) for t in (data.get("user_tier_t6") or [])}
                _h6 = self._user_tier_hash()
                _ut.store_overrides(self._settings, _h6, _ut.load_overrides(self._settings, _h6) - _saved_t6, False)
                _ut.store_overrides(self._settings, _h6, _saved_t6, True)
                self._user_tier_hash_loaded = None      # reload from the store on the next refresh
            # Restore per-taxon notes (v2+)
            for taxid, note in (data.get("taxon_notes") or {}).items():
                self._settings.setValue(f"taxonNotes/{db_hash}/{taxid}", note)
            # Restore bookmarks (v2+)
            bookmarks = data.get("bookmarks") or []
            if bookmarks:
                self._settings.setValue(f"bookmarks/{db_hash}", json.dumps(bookmarks))
                self._bookmarks_panel.set_db_hash(db_hash)
            effective = self._sample_filter.get_typed_colors()
            self._sample_colors = effective
            self._detail_panel.set_sample_colors(effective)
            sample_types = {sid: self._sample_filter._get_type(sid) for sid in self._samples}
            self._legend_panel.update_legend(effective, sample_types)
            self._refresh_views()
            if self._stack.currentIndex() == 3:
                self._switch_view("tree")
            if len(sources) > 1:
                self._act_save_merged.setEnabled(True)
        except Exception as exc:
            QMessageBox.critical(self, "Error opening project", str(exc))

    # ── Keyboard shortcuts dialog ───────────────────────────────────────────────

    def _show_shortcuts(self) -> None:
        from qtpy.QtWidgets import (
            QDialog, QVBoxLayout, QDialogButtonBox,
            QTableWidget, QTableWidgetItem, QHeaderView,
        )
        dlg = QDialog(self)
        dlg.setWindowTitle("Keyboard Shortcuts")
        dlg.setMinimumWidth(500)
        dlg.setMinimumHeight(420)
        lay = QVBoxLayout(dlg)

        rows = [
            ("", "File"),
            ("Ctrl+O",              "Load sample(s)"),
            ("Ctrl+Shift+O",        "Add samples from database"),
            ("F5",                  "Reload current database"),
            ("Ctrl+Shift+P",        "Open project"),
            ("Ctrl+R",              "Classify…"),
            ("Ctrl+E",              "Extract reads for selected taxon"),
            ("Ctrl+,",              "Open Settings dialog"),
            ("", "Views"),
            ("Toolbar: List",       "Filtered top-taxa table (sortable, rank-filtered)"),
            ("Toolbar: Tree",       "Interactive taxonomy tree (cladogram / dendrogram)"),
            ("Toolbar: Data",       "Full metrics spreadsheet — all taxa, all columns"),
            ("Toolbar: Batch",      "Live batch progress monitor"),
            ("View → Damage pattern","Show / hide damage frequency dock"),
            ("", "Search & navigation"),
            ("Ctrl+F",              "Focus search box"),
            ("Enter  (in search)", "Switch to list and select first result"),
            ("J",                   "Select next taxon"),
            ("K",                   "Select previous taxon"),
            ("", "Tree view"),
            ("Ctrl++  /  Ctrl+=",   "Expand all nodes"),
            ("Ctrl+-",              "Collapse all nodes"),
            ("Home",                "Fit tree to window"),
            ("Ctrl+Shift+R",        "Redraw tree"),
            ("Ctrl+Scroll",         "Zoom"),
            ("Middle-drag",         "Pan"),
            ("Double-click node",   "Toggle collapse"),
            ("Right-click node",    "Show in List view / mark / extract / NCBI / re-run"),
            ("", "Toolbar options"),
            ("Node scale combo",    "Switch tree node sizing: √ Sqrt / Lin / Log"),
            ("Layout combo",        "Switch tree layout: Cladogram / Dendrogram (right-aligned leaves)"),
            ("Norm combo",          "Switch read count display: Raw reads / RPM / Rel. abund."),
            ("? Tips button",       "Toggle hover explanations in the detail panel"),
            ("Settings button",     "Open Settings dialog (defaults, paths, display)"),
            ("PNG/SVG (toolbar)",   "Export tree view as PNG or SVG"),
            ("PNG/SVG (Damage)",    "Export damage plot as PNG or SVG"),
        ]

        tbl = QTableWidget(len(rows), 2)
        tbl.setHorizontalHeaderLabels(["Shortcut", "Action"])
        tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        tbl.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        tbl.verticalHeader().setVisible(False)
        tbl.setAlternatingRowColors(True)
        tbl.setEditTriggers(QTableWidget.NoEditTriggers)
        tbl.setSelectionMode(QTableWidget.NoSelection)

        for i, (shortcut, action) in enumerate(rows):
            if not shortcut and action:
                # section header row
                hdr = QTableWidgetItem(action)
                hdr.setFont(QFont("Segoe UI", 9, QFont.Bold))
                hdr.setForeground(QBrush(C_BLUE))
                tbl.setItem(i, 0, hdr)
                tbl.setItem(i, 1, QTableWidgetItem(""))
                tbl.setRowHeight(i, 22)
            else:
                tbl.setItem(i, 0, QTableWidgetItem(shortcut))
                tbl.setItem(i, 1, QTableWidgetItem(action))

        lay.addWidget(tbl)
        btns = QDialogButtonBox(QDialogButtonBox.Close)
        btns.rejected.connect(dlg.accept)
        lay.addWidget(btns)
        dlg.exec()

    # ── Lineage map ────────────────────────────────────────────────────────────

    def _build_lineage_map(self, node: dict, path: List[dict]) -> None:
        taxid = str(node.get("taxid", ""))
        self._lineage_map[taxid] = list(path)
        self._node_map[taxid] = node
        child_path = path + [node]
        for child in (node.get("children") or []):
            self._build_lineage_map(child, child_path)

    def _sync_sel_panel_node_map(self) -> None:
        if hasattr(self, "_sel_panel"):
            self._sel_panel.set_node_map(self._node_map)

    # ── Sample type color cascade ───────────────────────────────────────────────

    def _on_sample_types_changed(self) -> None:
        effective = self._sample_filter.get_typed_colors()
        self._sample_colors = effective
        self._detail_panel.set_sample_colors(effective)
        self._dmg_panel.set_sample_colors(effective)
        sample_types = {sid: self._sample_filter._get_type(sid) for sid in self._samples}
        self._legend_panel.update_legend(effective, sample_types)
        if self._tree_data is not None:
            selected = self._sample_filter.selected_samples()
            support = self._support_key
            self._tree_widget.load_tree(
                self._tree_data, self._samples,
                selected_samples=selected,
                support_filter=support,
                sample_colors=effective,
            )
            self._tree_widget.set_color_by(self._color_by_combo.currentData())
            self._update_legend_badge_counts()
            self._apply_tree_filters()

    def _update_legend_badge_counts(self) -> None:
        """Give the Legend the per-file badge/tier counts (only entries present in the file are listed by default)."""
        try:
            lp = getattr(self, "_legend_panel", None)
            if lp is None:
                return
            lp.set_badge_counts(self._tree_widget.badge_state_counts() if self._tree_data is not None else None)
        except Exception:
            _gui_log.exception("legend badge counts failed")
        self._refresh_node_size_legend()            # the node-size key follows the loaded file's read counts

    # ── Legend: node-size key + scale slider + scaling mode (settings tree/node_size/scale, tree/node_size/mode) ──
    def _init_node_size_legend(self) -> None:
        lp, tw = self._legend_panel, self._tree_widget
        self._size_legend_timer = QTimer(self)
        self._size_legend_timer.setSingleShot(True)
        self._size_legend_timer.setInterval(120)
        self._size_legend_timer.timeout.connect(self._refresh_node_size_legend)
        lp.size_scale_changed.connect(self._on_legend_node_scale)
        lp.size_mode_changed.connect(self._on_legend_node_mode)
        tw.node_size_changed.connect(self._on_tree_node_size_changed)
        tw.zoom_changed.connect(self._size_legend_timer.start)
        tw.node_range_changed.connect(self._size_legend_timer.start)

    def _on_legend_node_scale(self, factor: float) -> None:
        self._tree_widget.set_node_size_scale(factor)

    def _on_legend_node_mode(self, mode: str) -> None:
        idx = self._scale_combo.findData(mode)      # the Display panel's "Node scale" combo stays in step
        if idx >= 0 and idx != self._scale_combo.currentIndex():
            self._scale_combo.setCurrentIndex(idx)
        self._tree_widget.set_scale_mode(mode)

    def _on_tree_node_size_changed(self) -> None:
        tw = self._tree_widget
        try:
            self._settings.setValue("tree/node_size/scale", float(tw.node_size_scale()))
            self._settings.setValue("tree/node_size/mode", str(tw.scale_mode()))
        except Exception:
            _gui_log.exception("saving node-size settings failed")
        idx = self._scale_combo.findData(tw.scale_mode())
        if idx >= 0 and idx != self._scale_combo.currentIndex():
            self._scale_combo.blockSignals(True)
            self._scale_combo.setCurrentIndex(idx)
            self._scale_combo.blockSignals(False)
        self._refresh_node_size_legend()

    def _refresh_node_size_legend(self) -> None:
        lp, tw = getattr(self, "_legend_panel", None), getattr(self, "_tree_widget", None)
        if lp is None or tw is None:
            return
        try:
            lp.set_node_size_controls(tw.node_size_scale(), tw.scale_mode())
            lp.set_node_size_samples(tw.node_size_legend_samples() if self._tree_data is not None else [],
                                     tw.view_zoom())
        except Exception:
            _gui_log.exception("node-size legend failed")

    def _load_node_size_settings(self) -> None:
        """Restore tree/node_size/{scale,mode}; unset or garbled values keep today's sizes (scale 1.0, the Display
        panel's own Node scale mode, 'sqrt' by default)."""
        from .tree_graphics import clamp_node_size_scale, clean_node_size_mode, NODE_SIZE_MODES
        s = self._settings
        try:
            scale = clamp_node_size_scale(s.value("tree/node_size/scale", 1.0))
        except Exception:
            scale = 1.0
        raw = str(s.value("tree/node_size/mode", "") or "").strip().lower()
        mode = raw if raw in dict(NODE_SIZE_MODES) else str(self._scale_combo.currentData() or "sqrt")
        mode = clean_node_size_mode(mode)
        idx = self._scale_combo.findData(mode)
        if idx >= 0:
            self._scale_combo.blockSignals(True)
            self._scale_combo.setCurrentIndex(idx)
            self._scale_combo.blockSignals(False)
        self._tree_widget.set_scale_mode(mode)
        self._tree_widget.set_node_size_scale(scale)
        self._refresh_node_size_legend()

    # ── Tree image export ───────────────────────────────────────────────────────

    def _export_tree_png(self) -> None:
        if self._tree_data is None:
            QMessageBox.information(self, "No data", "Open a database first.")
            return
        start = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export tree as PNG or SVG", str(start),
            "PNG image (*.png);;SVG vector (*.svg);;All (*)"
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        scene = self._tree_widget.scene()
        if scene is None or scene.sceneRect().isEmpty():
            QMessageBox.warning(self, "Empty tree", "Switch to the tree view first.")
            return
        rect = scene.sceneRect()
        try:
            # White page by default (export theme setting); the live palette is restored afterwards.
            export_scene_themed(lambda: self._tree_widget.scene(), path,
                                refresh=self._tree_widget.refresh_theme)
            _gui_log.info("Export: tree image  →  %s", path)
            QMessageBox.information(self, "Exported", f"Tree image saved to:\n{path}")
        except Exception as exc:
            _gui_log.error("Tree export failed: %s", exc)
            QMessageBox.warning(self, "Export error", str(exc))

    # ── Drag-and-drop ──────────────────────────────────────────────────────────

    # Every real database extension this app actually opens (see the
    # QFileDialog filter strings used elsewhere in this class: "Fillet viewer
    # (*.fillet *.fltcomp *.fltmerge *.viewer.sqlite *.sqlite)"). Drag-and-drop
    # previously only recognised bare ".sqlite", rejecting the project's own
    # real .fillet/.fltcomp/.fltmerge files -- while the welcome page's own
    # text explicitly says "Drop a .fillet file here".
    _DRAG_DROP_DB_EXTENSIONS = (".fillet", ".fltcomp", ".fltmerge", ".viewer.sqlite", ".sqlite")

    def dragEnterEvent(self, event) -> None:
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                p = url.toLocalFile().lower()
                if p.endswith(self._DRAG_DROP_DB_EXTENSIONS) or p.endswith(".fillet_project.json"):
                    event.acceptProposedAction()
                    return

    def dropEvent(self, event) -> None:
        for url in event.mimeData().urls():
            path = url.toLocalFile()
            if not Path(path).exists():
                continue
            pl = path.lower()
            if pl.endswith(".fillet_project.json") or (pl.endswith(".json") and "project" in pl):
                self.open_project_path(path)
                break
            if pl.endswith(self._DRAG_DROP_DB_EXTENSIONS):
                self.open_db(path)
                break

    def open_project_path(self, path: str) -> None:
        """Open a project file by path (called from drag-drop or recent)."""
        try:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
            sources: List[str] = [s for s in (data.get("sources") or []) if Path(s).exists()]
            if not sources:
                QMessageBox.warning(self, "Project", "No accessible source databases found.")
                return
            self.open_db(sources[0])
            for extra in sources[1:]:
                self._merge_db_path(extra)
            for sid, tk in (data.get("sample_types") or {}).items():
                if sid in self._sample_filter._checks:
                    self._sample_filter._set_type(sid, tk)
            groups = data.get("sample_groups") or {}
            if groups:
                self._sample_filter._groups = groups
                self._sample_filter._save_groups()
                self._sample_filter._rebuild_group_row()
            self._refresh_views()
            if self._stack.currentIndex() == 3:
                self._switch_view("tree")
        except Exception as exc:
            QMessageBox.critical(self, "Error opening project", str(exc))

    # ── Recent files ───────────────────────────────────────────────────────────

    def _recent_files(self) -> List[str]:
        raw = self._settings.value("mainWindow/recentDbs", None)
        if raw:
            try:
                return json.loads(raw)
            except Exception:
                pass
        return []

    def _add_to_recent(self, path: str) -> None:
        recent = self._recent_files()
        if path in recent:
            recent.remove(path)
        recent.insert(0, path)
        self._settings.setValue("mainWindow/recentDbs", json.dumps(recent[:10]))
        self._update_recent_menu()

    def _update_recent_menu(self) -> None:
        self._recent_menu.clear()
        recent = self._recent_files()
        if not recent:
            act = self._recent_menu.addAction("(none)")
            act.setEnabled(False)
        else:
            for p in recent:
                act = QAction(Path(p).name, self)
                act.setToolTip(p)
                act.triggered.connect(lambda _c, fp=p: self._open_recent_db(fp))
                self._recent_menu.addAction(act)
            self._recent_menu.addSeparator()
            act_clear = QAction("Clear recent", self)
            act_clear.triggered.connect(self._clear_recent)
            self._recent_menu.addAction(act_clear)

    def _open_recent_db(self, path: str) -> None:
        if Path(path).exists():
            self.open_db(path)
        else:
            QMessageBox.warning(self, "File not found", f"Could not find:\n{path}")
            recent = self._recent_files()
            if path in recent:
                recent.remove(path)
                self._settings.setValue("mainWindow/recentDbs", json.dumps(recent))
                self._update_recent_menu()

    def _clear_recent(self) -> None:
        self._settings.remove("mainWindow/recentDbs")
        self._update_recent_menu()

    # ── Min-reads filter ───────────────────────────────────────────────────────

    def _on_min_reads_changed(self, value: int) -> None:
        self._top_table.set_min_reads(value)
        self._data_table.set_min_reads(value)

    def _on_min_damage_changed(self, value: float) -> None:
        self._top_table.set_min_damage(value)

    def _on_scale_mode_changed(self, _index: int = 0) -> None:
        mode = self._scale_combo.currentData()
        self._tree_widget.set_scale_mode(mode)

    def _on_layout_mode_changed(self, _index: int = 0) -> None:
        mode = self._layout_combo.currentData()
        self._tree_widget.set_layout_mode(mode)

    def _on_node_display_changed(self, _index: int = 0) -> None:
        mode = self._node_display_combo.currentData()
        self._tree_widget.set_node_display_mode(mode)

    def _on_norm_changed(self, _index: int = 0) -> None:
        norm = self._norm_combo.currentData()
        self._top_table.set_norm_mode(norm)

    def _update_simulation_color_mode_gate(self) -> None:
        """Disable the "Simulation truth" colour-by entry when the loaded file
        has no --simulation ground-truth data, so an all-grey tree (no node
        ever gets a simulation_category) isn't mistaken for a rendering bug
        (2026-07-23 finding: nothing previously told the user ground truth was
        never loaded/joined for this file)."""
        combo = getattr(self, "_color_by_combo", None)
        if combo is None:
            return
        has_sim = bool(self._db is not None and self._db.has_simulation_data())
        for key in ("simulation", "simulation_flat"):
            idx = combo.findData(key)
            if idx < 0:
                continue
            model = combo.model()
            item = model.item(idx) if hasattr(model, "item") else None
            if item is not None:
                item.setEnabled(has_sim)
            combo.setItemData(
                idx,
                (SIM_TIP_PIE if key == "simulation" else SIM_TIP_FLAT) if has_sim else
                "No simulation ground-truth data in this file — grading requires "
                "a --simulation run or `fillet score-simulation`.",
                Qt.ToolTipRole,
            )
        _apply_colour_mode_fallback(self, combo)
        if hasattr(getattr(self, "_legend_panel", None), "set_colour_modes") and hasattr(self, "_legend_colour_items"):
            self._legend_panel.set_colour_modes(self._legend_colour_items())   # keep the Legend selector's enabled state in step
            self._legend_panel.set_color_mode(combo.currentData())
        # Legacy-basis notice in the legend: simulation data present but no
        # called-here tallies derivable (older file without per-read grading).
        legend = getattr(self, "_legend_panel", None)
        if legend is not None and hasattr(legend, "set_simulation_legacy_basis"):
            called_ok = True
            if has_sim:
                try:
                    called_ok = bool(self._db.simulation_called_available())
                except Exception:
                    called_ok = True
            legend.set_simulation_legacy_basis(has_sim and not called_ok)

    def _update_simulation_explorer_state(self) -> None:
        """Enable/disable the "Simulation Explorer…" menu action to match
        whether the loaded file actually has --simulation ground-truth data,
        and refresh the Explorer window's data if it's already open (e.g.
        after opening a different file while the Explorer stayed open)."""
        has_sim = bool(self._db is not None and self._db.has_simulation_data())
        act = getattr(self, "_act_sim_explorer", None)
        if act is not None:
            act.setEnabled(has_sim)
        win = getattr(self, "_sim_explorer_window", None)
        if win is not None and win.isVisible():
            if has_sim:
                win.set_user_t6(self._current_user_t6())
                win.set_db(self._db, self._db_path)
            else:
                win.hide()

    def _open_simulation_explorer(self) -> None:
        """Open (or bring to front) the Simulation Explorer window (Item 7
        Stage A). Created lazily on first use, like other secondary windows
        in this app (_TerminalLogWindow), and kept alive/hidden rather than
        destroyed so re-opening doesn't lose any per-session state."""
        if self._db is None or not self._db.has_simulation_data():
            return
        win = getattr(self, "_sim_explorer_window", None)
        if win is None:
            from .simulation_explorer import SimulationExplorerWindow
            win = SimulationExplorerWindow(self)
            win.taxon_selected.connect(self._show_taxid_in_tree)
            self._sim_explorer_window = win
        win.set_user_t6(self._current_user_t6())
        win.set_db(self._db, self._db_path)
        win.show()
        win.raise_()
        win.activateWindow()

    def _legend_colour_items(self) -> list:
        """[(label, key, enabled, tooltip)] copied from the Display dialog's Color by options (single source of truth)."""
        combo = self._color_by_combo
        model = combo.model()
        out = []
        for i in range(combo.count()):
            it = model.item(i) if hasattr(model, "item") else None
            out.append((combo.itemText(i), combo.itemData(i), it.isEnabled() if it is not None else True,
                        combo.itemData(i, Qt.ToolTipRole) or ""))
        return out

    def _init_legend_colour_by(self) -> None:
        """Wire the Legend's "Colour tree by" selector to the Display dialog's Color by combo (both directions)."""
        self._legend_panel.set_colour_modes(self._legend_colour_items())
        self._legend_panel.set_color_mode(self._color_by_combo.currentData())
        self._legend_panel.colour_mode_requested.connect(self._on_legend_colour_requested)

    def _on_legend_colour_requested(self, key: str) -> None:
        idx = self._color_by_combo.findData(key)
        if idx >= 0 and idx != self._color_by_combo.currentIndex():
            self._color_by_combo.setCurrentIndex(idx)    # fires _on_color_by_changed, which updates tree + legend

    def _on_color_by_changed(self, _index: int = 0) -> None:
        mode = self._color_by_combo.currentData()
        if not getattr(self, "_color_fallback_applying", False):
            self._color_fallback_from = None     # a manual choice supersedes any remembered preference
        self._tree_widget.set_color_by(mode)
        self._legend_panel.set_color_mode(mode)

    def _on_branch_style_changed(self, checked: bool = False) -> None:
        style = "rounded" if checked else "square"
        self._tree_widget.set_branch_style(style)
        if hasattr(self, '_act_branch_style'):
            self._act_branch_style.setChecked(checked)

    def _on_label_mode_changed(self, _index: int = 0) -> None:
        mode = self._label_mode_combo.currentData()
        self._tree_widget.set_label_mode(mode)

    def _on_count_display_changed(self, mode: str) -> None:
        self._tree_widget.set_count_display(mode)

    def _on_label_visibility_changed(self, mode: str = "direct_major") -> None:
        self._tree_widget.set_label_visibility(mode)

    def _on_badge_settings_changed(self) -> None:
        """Display > Node badges changed: push the four settings to the tree and persist them."""
        fams, size, detail, intensity = self._display_opts_panel.badge_state()
        tw = self._tree_widget
        tw.set_badge_families(fams)
        tw.set_badge_size(size)
        tw.set_badge_detail(detail)
        tw.set_badge_intensity(intensity)
        self._save_badge_settings()

    def _save_badge_settings(self) -> None:
        from .. import badges as _bd
        fams, size, detail, intensity = self._display_opts_panel.badge_state()
        s = self._settings
        s.setValue("tree/badges/families", _bd.families_to_setting(fams))
        s.setValue("tree/badges/size", int(size))
        s.setValue("tree/badges/detail", detail)
        s.setValue("tree/badges/intensity", int(intensity))

    def _load_badge_settings(self) -> None:
        """Read tree/badges/* (missing or garbled values fall back to the defaults: all families, 12 px, Auto, 100%)."""
        from .. import badges as _bd
        s = self._settings
        fams = _bd.families_from_setting(s.value("tree/badges/families", None))
        size = _bd.clamp_size(s.value("tree/badges/size", _bd.DEFAULT_SIZE))
        detail = _bd.clean_detail(s.value("tree/badges/detail", _bd.DEFAULT_DETAIL))
        intensity = _bd.clamp_intensity(s.value("tree/badges/intensity", _bd.DEFAULT_INTENSITY))
        self._display_opts_panel.set_badge_state(fams, size, detail, intensity)
        if hasattr(self, "_tree_widget"):
            tw = self._tree_widget
            tw.set_badge_families(fams)
            tw.set_badge_size(size)
            tw.set_badge_detail(detail)
            tw.set_badge_intensity(intensity)

    def _on_cumulative_counts_changed(self, checked: bool) -> None:
        """Backward-compat shim; prefer _on_count_display_changed."""
        self._on_count_display_changed("cumulative" if checked else "direct")

    # ── Filter presets ─────────────────────────────────────────────────────────

    # ── Comparison mode ────────────────────────────────────────────────────────

    def _on_comparison_changed(self, _index: int = 0) -> None:
        """Re-apply comparison if the button is already active."""
        if self._cmp_btn.isChecked():
            self._apply_comparison()

    def _on_comparison_toggled(self, checked: bool) -> None:
        if checked:
            self._apply_comparison()
        else:
            self._tree_widget.set_comparison_mode(False)
            self._cmp_btn.setText("Compare")
            self._status_label.setText("Comparison mode off")
            _gui_log.info("Comparison mode: OFF")

    def _apply_comparison(self) -> None:
        a = self._cmp_a_combo.currentText()
        b = self._cmp_b_combo.currentText()
        if not a or not b or a == b:
            self._cmp_btn.setChecked(False)
            QMessageBox.information(self, "Compare", "Select two different samples to compare.")
            return
        _gui_log.info("Comparison mode: ON  —  %s vs %s", a, b)
        self._tree_widget.set_comparison_mode(True, a, b)
        self._cmp_btn.setText("Exit compare")
        self._status_label.setText(
            f"Comparison: {a} (blue) vs {b} (orange)  —  click 'Exit compare' to return"
        )

    def _populate_comparison_combos(self) -> None:
        """Rebuild the A/B sample combos from the current sample list."""
        a_cur = self._cmp_a_combo.currentText()
        b_cur = self._cmp_b_combo.currentText()
        self._cmp_a_combo.blockSignals(True)
        self._cmp_b_combo.blockSignals(True)
        self._cmp_a_combo.clear()
        self._cmp_b_combo.clear()
        for sid in self._samples:
            self._cmp_a_combo.addItem(sid)
            self._cmp_b_combo.addItem(sid)
        # Restore previous selections if still valid
        if a_cur and self._cmp_a_combo.findText(a_cur) >= 0:
            self._cmp_a_combo.setCurrentText(a_cur)
        if b_cur and self._cmp_b_combo.findText(b_cur) >= 0:
            self._cmp_b_combo.setCurrentText(b_cur)
        elif len(self._samples) >= 2:
            self._cmp_b_combo.setCurrentIndex(1)
        self._cmp_a_combo.blockSignals(False)
        self._cmp_b_combo.blockSignals(False)

    # Preset keys.  The tier presets come from evidence_filter.EVIDENCE_PRESETS (t1, t1_t2, t1_t3, t1_t3_reads10, reads10,
    # reads100); the old "Well-supported" / "authenticated" preset no longer exists.
    _PRESET_KEYS = {
        "damaged": "_preset_damaged",
        "flagged": "_preset_flagged",
        "reset": "_preset_reset",
    }

    def apply_preset(self, key: str) -> bool:
        """Apply a filter preset by key (tier presets, damaged, flagged, reset); False when the key is unknown."""
        from .evidence_filter import preset_spec
        k = str(key or "").strip().lower().replace("-", "_")
        if preset_spec(k) is not None:
            self._preset_evidence(k)
            return True
        meth = self._PRESET_KEYS.get(k)
        if meth is None:
            return False
        getattr(self, meth)()
        return True

    def _preset_evidence(self, key: str) -> None:
        """Tier preset: minimum evidence tier T<n> (+ optional minimum direct reads) from the six-tier scheme.  Other filters
        (support level, Min reads, Min damage) are cleared so the preset means exactly what its name says."""
        from .evidence_filter import preset_label, preset_spec
        spec = preset_spec(key)
        if spec is None:
            return
        self._set_support_key("all")
        self._min_reads_spin.setValue(0)
        self._min_damage_spin.setValue(0.0)
        self._set_evidence_filter(max_tier=spec[0], min_reads=spec[1], basis="direct")
        self._status_label.setText("Preset: " + preset_label(key))

    def _preset_damaged(self) -> None:
        """Show only taxa with mean damage ≥0.10."""
        self._min_damage_spin.setValue(0.10)
        self._min_reads_spin.setValue(0)
        self._set_support_key("all")
        self._set_evidence_filter(max_tier=6, min_reads=0)
        self._status_label.setText("Preset: Damaged (damage≥0.10)")

    def _preset_flagged(self) -> None:
        """Show only taxa that have at least one quality flag."""
        self._set_evidence_filter(max_tier=6, min_reads=0)
        self._set_support_key("flagged")
        self._min_reads_spin.setValue(0)
        self._min_damage_spin.setValue(0.0)
        self._status_label.setText("Preset: Flagged taxa only")

    def _preset_reset(self) -> None:
        """Reset all filters to show-all defaults."""
        self._rank_combo.setCurrentText("family")
        self._set_support_key("all")
        self._set_evidence_filter(max_tier=6, min_reads=0)
        self._min_reads_spin.setValue(0)
        self._min_damage_spin.setValue(0.0)
        self._search_box.clear()
        self._status_label.setText("Filters reset")

    # ── Review marks ──────────────────────────────────────────────────────────

    def _review_mark_settings_key(self, taxid: str) -> str:
        db_hash = _hash_path(self._merged_sources[0] if self._merged_sources else "")
        return f"reviewMarks/{db_hash}/{taxid}"

    def _load_review_marks(self) -> Dict[str, str]:
        if not self._merged_sources:
            return {}
        db_hash = _hash_path(self._merged_sources[0])
        self._settings.beginGroup(f"reviewMarks/{db_hash}")
        keys = self._settings.childKeys()
        marks = {k: self._settings.value(k, "") for k in keys if self._settings.value(k, "")}
        self._settings.endGroup()
        return marks

    def _on_mark_changed(self, taxid: str, mark: str) -> None:
        key = self._review_mark_settings_key(taxid)
        if mark:
            self._settings.setValue(key, mark)
        else:
            self._settings.remove(key)
        # Sync top taxa table to reflect the new mark
        self._top_table.set_review_marks(self._tree_widget._review_marks)
        self._update_legend_badge_counts()      # the Legend's "Your review" counts follow the marks

    # ── Analysis panel helpers ─────────────────────────────────────────────────

    def _goto_chart(self, chart_name: str) -> None:
        """Switch to Analyze view and select the named chart."""
        self._switch_view("analyze")
        self._analysis_panel.select_chart(chart_name)

    def _goto_evidence_heatmap(self) -> None:
        """Analysis > Quick chart > Evidence heatmap."""
        self._switch_view("analyze")
        self._analysis_panel.show_evidence_heatmap()

    def _export_evidence_heatmap_files(self) -> None:
        """Analysis > Export evidence heatmap files...: PDF + SVG + PNG + TSV of the open file."""
        import os
        from qtpy.QtWidgets import QFileDialog, QMessageBox
        if not getattr(self, "_db_path", None):
            QMessageBox.information(self, "Evidence heatmap", "Open a .fillet file first.")
            return
        start = os.path.splitext(self._db_path)[0] + "_evidence_heatmap"
        path, _flt = QFileDialog.getSaveFileName(self, "Save evidence heatmap (PDF, SVG, PNG and TSV are written)",
                                                 start, "Figure (*.pdf)")
        if not path:
            return
        if getattr(self, "_evidence_export_busy", False):
            self.statusBar().showMessage("An evidence heatmap export is already running.", 5000)
            return
        self._evidence_export_busy = True
        self._act_evidence_heatmap_files.setEnabled(False)
        self.statusBar().showMessage("Writing the evidence heatmap (reading the read table; large files take a while)...")

        def done(paths, error) -> None:
            self._evidence_export_busy = False
            self._act_evidence_heatmap_files.setEnabled(True)
            if error:   # plain message, never a traceback dialog
                self.statusBar().clearMessage()
                QMessageBox.warning(self, "Evidence heatmap", f"Could not write the heatmap: {error}")
                return
            self.statusBar().showMessage(
                "Evidence heatmap written: " + ", ".join(os.path.basename(p) for p in paths.values()), 8000)

        try:
            self._analysis_panel.export_evidence_heatmap_async(path, done, user_t6=self._current_user_t6())
        except Exception as exc:
            done(None, str(exc))

    def _copy_chart_to_clipboard(self) -> None:
        """Copy the current analysis chart image to the clipboard."""
        self._analysis_panel.copy_to_clipboard()

    def _export_all_charts(self) -> None:
        """Export all chart types as PNG files to a user-chosen folder."""
        folder = QFileDialog.getExistingDirectory(
            self, "Choose folder for chart export", "",
        )
        if folder:
            _gui_log.info("Exporting all charts to: %s", folder)
            failures = self._analysis_panel.export_all_charts(folder) or []
            if failures:
                lines = "\n".join(f"  {n}: {e}" for n, e in failures[:15])
                more = f"\n  ... and {len(failures) - 15} more" if len(failures) > 15 else ""
                QMessageBox.warning(
                    self, "Export finished with errors",
                    f"{len(failures)} chart(s) could not be exported to:\n{folder}\n\n{lines}{more}\n\n"
                    "Details are in the log.",
                )
            else:
                QMessageBox.information(
                    self, "Export complete",
                    f"All charts exported to:\n{folder}",
                )

    # ── Multi-selection and subtree focus ──────────────────────────────────────

    def _on_multi_selection_changed(self, taxids: list) -> None:
        n = len(taxids)
        if n > 1:
            self._status_label.setText(
                f"{n} taxa selected — Ctrl+click to add/remove; right-click for subtree focus"
            )
            _gui_log.info("Multi-selection: %d taxa", n)
            nodes = [self._node_map[str(t)] for t in taxids if str(t) in self._node_map]
            if nodes:
                self._detail_panel.show_multi_nodes(nodes)
            # Build overlay groups, preserving existing colors where possible
            new_groups = []
            for nd in nodes:
                tid = str(nd.get("taxid", ""))
                if tid not in self._overlay_colors:
                    idx = len(self._overlay_colors) % len(OVERLAY_PALETTE)
                    self._overlay_colors[tid] = OVERLAY_PALETTE[idx]
                new_groups.append((tid, nd.get("name") or tid, self._overlay_colors[tid]))
            self._overlay_groups = new_groups
            if hasattr(self, "_bottom_bar"):
                self._bottom_bar.set_overlay_nodes(new_groups)
        elif n == 1:
            self._status_label.setText("1 taxon selected — Ctrl+click to add more")
            self._overlay_groups = []
            if hasattr(self, "_bottom_bar"):
                self._bottom_bar.set_overlay_nodes([])
        elif hasattr(self, "_bottom_bar"):
            # W60: selection cleared -> the overlay chips and groups must not linger (status text is left as-is)
            self._overlay_groups = []
            self._bottom_bar.set_overlay_nodes([])
        if hasattr(self, "_bottom_refresh_timer"):
            self._bottom_refresh_timer.start()      # W60: refresh the visible bottom tab for the new selection
        str_ids = [str(t) for t in taxids]
        self._analysis_panel.set_selection(str_ids)
        self._highlight_taxids_in_list(str_ids)
        self._highlight_taxids_in_data(str_ids)
        if hasattr(self, "_sel_panel"):
            self._sel_panel.update_selection(str_ids)

    def _on_subtree_focus_changed(self, active: bool) -> None:
        self._focus_label.setVisible(active)
        self._btn_clear_focus.setVisible(active)
        if active:
            self._status_label.setText("Subtree view active — right-click or click 'Full tree' to return")

    def _clear_tree_focus(self) -> None:
        self._tree_widget.clear_focus()

    # ── List / data table sync ─────────────────────────────────────────────────

    def _show_taxid_in_list(self, taxid: str) -> None:
        """Switch to list view and scroll to taxid (called from tree context menu)."""
        self._switch_view("list")
        self._sync_list_to_taxid(taxid)

    def _sync_list_to_taxid(self, taxid: str) -> None:
        """If taxid is visible in the top-taxa list, scroll to it without re-firing selection."""
        for row in range(self._top_table.rowCount()):
            item = self._top_table.item(row, 0)
            if item is None:
                continue
            n = item.data(Qt.UserRole)
            if n and str(n.get("taxid", "")) == taxid:
                self._top_table.blockSignals(True)
                self._top_table.selectRow(row)
                self._top_table.scrollToItem(item)
                self._top_table.blockSignals(False)
                break

    def _sync_data_table_to_taxid(self, taxid: str) -> None:
        """Scroll the data table to taxid (if visible) without triggering selection."""
        tbl = self._data_table._table
        for row in range(tbl.rowCount()):
            item = tbl.item(row, 0)
            if item is None:
                continue
            n = item.data(Qt.UserRole + 1)
            if n and str(n.get("taxid", "")) == taxid:
                tbl.blockSignals(True)
                tbl.selectRow(row)
                tbl.scrollToItem(item)
                tbl.blockSignals(False)
                break

    def _highlight_taxids_in_list(self, taxids: List[str]) -> None:
        """Select rows in the top-taxa list that match any of *taxids*."""
        tid_set = set(taxids)
        tbl = self._top_table
        tbl.blockSignals(True)
        tbl.clearSelection()
        for row in range(tbl.rowCount()):
            item = tbl.item(row, 0)
            if item is None:
                continue
            n = item.data(Qt.UserRole)
            if n and str(n.get("taxid", "")) in tid_set:
                tbl.selectRow(row)
        tbl.blockSignals(False)

    def _highlight_taxids_in_data(self, taxids: List[str]) -> None:
        """Select rows in the data table that match any of *taxids*."""
        tid_set = set(taxids)
        tbl = self._data_table._table
        tbl.blockSignals(True)
        tbl.clearSelection()
        for row in range(tbl.rowCount()):
            item = tbl.item(row, 0)
            if item is None:
                continue
            n = item.data(Qt.UserRole + 1)
            if n and str(n.get("taxid", "")) in tid_set:
                tbl.selectRow(row)
        tbl.blockSignals(False)

    def _export_selection_tsv(self) -> None:
        """Export current multi-selection as a TSV of taxid + name."""
        taxids = self._tree_widget.get_selected_taxids()
        if not taxids:
            QMessageBox.information(self, "No selection",
                                    "No taxa selected. Ctrl+click nodes in the tree first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export selection as TSV", "selection.tsv",
            "Tab-separated (*.tsv);;All files (*)"
        )
        if not path:
            return
        # Build taxid → name map from tree
        taxid_names: Dict[str, str] = {}
        def _walk(node: dict) -> None:
            tid = str(node.get("taxid", ""))
            if tid:
                taxid_names[tid] = node.get("name") or tid
            for c in node.get("children") or []:
                _walk(c)
        if self._tree_data:
            _walk(self._tree_data)
        try:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("taxid\tname\n")
                for tid in taxids:
                    fh.write(f"{tid}\t{taxid_names.get(tid, '')}\n")
            _gui_log.info("Export: selection TSV  —  %d taxa  →  %s", len(taxids), path)
            QMessageBox.information(self, "Exported",
                                    f"Selection ({len(taxids)} taxa) saved to:\n{path}")
        except OSError as e:
            _gui_log.error("Export failed: %s", e)
            QMessageBox.warning(self, "Export failed", str(e))

    # ── Selection menu / panel action methods ──────────────────────────────────

    def _on_sel_panel_save(self, name: str, taxids: list) -> None:
        """Called by SelectionPanel.save_requested signal."""
        if not name or not taxids:
            return
        db_hash = getattr(self, "_db_hash", "global")
        key = f"selections/{db_hash}/{name}"
        self._settings.setValue(key, list(taxids))
        _gui_log.info("Selection saved from panel: '%s' (%d taxa)", name, len(taxids))
        self._rebuild_saved_selections_menu()
        if hasattr(self, "_sel_panel"):
            self._sel_panel._refresh_saved_list()

    def _sel_all_nodes(self) -> None:
        self._tree_widget.set_multi_selection(list(self._node_map.keys()))

    def _sel_clear(self) -> None:
        # W60: Esc first cancels a running bottom-panel load; only otherwise does it clear the selection
        if self._bottom_load_active():
            self._cancel_bottom_loads()
            return
        self._tree_widget._clear_multi_selection()

    def _sel_invert(self) -> None:
        current = set(self._tree_widget.get_selected_taxids() or [])
        inverted = [tid for tid in self._node_map if str(tid) not in current]
        self._tree_widget.set_multi_selection([str(t) for t in inverted])

    def _sel_leaves(self) -> None:
        ids = [tid for tid, nd in self._node_map.items()
               if not (nd.get("children") or [])]
        self._tree_widget.set_multi_selection(ids)

    def _sel_direct_reads(self) -> None:
        ids = []
        for tid, nd in self._node_map.items():
            m = nd.get("metrics") or {}
            direct = int(m.get("direct_hard_reads") or 0)
            # Leaf inference: if DB predates direct_hard_reads field, leaf reads = direct reads
            if direct == 0 and not (nd.get("children") or []):
                direct = int(m.get("hard_reads") or 0)
            if direct > 0:
                ids.append(tid)
        self._tree_widget.set_multi_selection(ids)

    def _sel_clade_reads(self) -> None:
        ids = [tid for tid, nd in self._node_map.items()
               if int((nd.get("metrics") or {}).get("hard_reads") or 0) > 0]
        self._tree_widget.set_multi_selection(ids)

    def _sel_by_rank(self, rank: str) -> None:
        ids = [tid for tid, nd in self._node_map.items()
               if (nd.get("rank") or "").lower() == rank]
        self._tree_widget.set_multi_selection(ids)

    def _sel_top_n(self, n: int) -> None:
        nodes = list(self._node_map.items())
        nodes.sort(key=lambda kv: int((kv[1].get("metrics") or {}).get("hard_reads") or 0),
                   reverse=True)
        self._tree_widget.set_multi_selection([tid for tid, _ in nodes[:n]])

    def _sel_by_reads_threshold(self) -> None:
        threshold, ok = QInputDialog.getInt(
            self, "Select by reads", "Minimum clade reads:", value=100, min=0, max=10_000_000
        )
        if not ok:
            return
        ids = [tid for tid, nd in self._node_map.items()
               if int((nd.get("metrics") or {}).get("hard_reads") or 0) >= threshold]
        self._tree_widget.set_multi_selection(ids)

    def _sel_by_posterior(self) -> None:
        threshold, ok = QInputDialog.getDouble(
            self, "Select by posterior", "Minimum posterior probability:", value=0.80,
            min=0.0, max=1.0, decimals=2
        )
        if not ok:
            return
        ids = []
        for tid, nd in self._node_map.items():
            m = nd.get("metrics") or {}
            post = m.get("mean_posterior") or m.get("posterior_probability")
            if post is not None and float(post) >= threshold:
                ids.append(tid)
        self._tree_widget.set_multi_selection(ids)

    def _sel_evidence(self, key: str) -> None:
        """Select taxa that pass a tier preset (effective tier, so your own T6 marks count as T6; direct reads for the
        read-count part).  A taxon with no tier is not selected by a tier preset."""
        from .evidence_filter import node_passes_evidence, preset_label, preset_spec
        spec = preset_spec(key)
        if spec is None:
            return
        ids = []
        for tid, nd in self._node_map.items():
            if nd.get("is_virtual_node"):
                continue
            m = nd.get("metrics") or {}
            tier = m.get("authenticity_tier")
            if spec[0] < 6 and tier is None:
                continue
            direct = int(m.get("direct_hard_reads") or 0)
            cum = int(m.get("hard_reads") or 0)
            if cum > 0 and node_passes_evidence(tier, direct if (direct or nd.get("children")) else cum, cum, spec[0], spec[1], "direct"):
                ids.append(tid)
        self._tree_widget.set_multi_selection(ids)
        self._status_label.setText(f"Selected {len(ids)} taxa: {preset_label(key)}")

    def _sel_damaged(self) -> None:
        ids = []
        for tid, nd in self._node_map.items():
            dmg = float((nd.get("metrics") or {}).get("mean_damage_score") or 0)
            if dmg > 0.02:
                ids.append(tid)
        self._tree_widget.set_multi_selection(ids)

    def _sel_subtree_of_primary(self) -> None:
        primary = getattr(self._tree_widget, "_selected_taxid", None)
        if not primary or primary not in self._node_map:
            return
        result = []
        def _walk(nd):
            result.append(str(nd.get("taxid", "")))
            for ch in (nd.get("children") or []):
                _walk(ch)
        _walk(self._node_map[primary])
        self._tree_widget.set_multi_selection(result)

    def _sel_ancestors_of_primary(self) -> None:
        primary = getattr(self._tree_widget, "_selected_taxid", None)
        if not primary:
            return
        lineage = self._lineage_map.get(str(primary)) or []
        ids = [str(nd.get("taxid", "")) for nd in lineage if nd.get("taxid")]
        ids.append(str(primary))
        self._tree_widget.set_multi_selection(ids)

    def _sel_siblings_of_primary(self) -> None:
        primary = getattr(self._tree_widget, "_selected_taxid", None)
        if not primary:
            return
        lineage = self._lineage_map.get(str(primary)) or []
        if not lineage:
            return
        parent = lineage[-1]
        siblings = [str(ch.get("taxid", "")) for ch in (parent.get("children") or [])
                    if str(ch.get("taxid", "")) != str(primary)]
        self._tree_widget.set_multi_selection(siblings)

    def _save_named_selection(self) -> None:
        """Prompt for a name and save the current selection to QSettings."""
        taxids = self._tree_widget.get_selected_taxids()
        if not taxids:
            QMessageBox.information(self, "No selection",
                                    "No taxa selected. Ctrl+click nodes in the tree first.")
            return
        name, ok = QInputDialog.getText(
            self, "Save selection", "Selection name:",
            text=f"Selection {len(taxids)} taxa"
        )
        if not ok or not name.strip():
            return
        name = name.strip()
        db_hash = getattr(self, '_db_hash', 'global')
        key = f"selections/{db_hash}/{name}"
        self._settings.setValue(key, list(taxids))
        _gui_log.info("Selection saved: '%s'  (%d taxa)", name, len(taxids))
        # Refresh saved-selections menu
        self._rebuild_saved_selections_menu()
        QMessageBox.information(self, "Saved",
                                f"Selection '{name}' ({len(taxids)} taxa) saved.")

    def _rebuild_saved_selections_menu(self) -> None:
        """Rebuild the Saved Selections submenus from QSettings."""
        db_hash = getattr(self, '_db_hash', 'global')
        prefix = f"selections/{db_hash}/"
        keys = [k for k in self._settings.allKeys() if k.startswith(prefix)]

        def _populate_menu(menu) -> None:
            menu.clear()
            for key in keys:
                sel_name = key[len(prefix):]
                act = QAction(sel_name, self)
                act.triggered.connect(
                    lambda _c=False, k=key: self._load_named_selection(k)
                )
                menu.addAction(act)
            if keys:
                menu.addSeparator()
                act_clear = QAction("Clear all saved selections…", self)
                act_clear.triggered.connect(self._clear_all_saved_selections)
                menu.addAction(act_clear)

        if hasattr(self, '_saved_sel_menu'):
            _populate_menu(self._saved_sel_menu)
        if hasattr(self, '_sel_load_sub'):
            _populate_menu(self._sel_load_sub)
        if hasattr(self, '_sel_panel'):
            self._sel_panel._refresh_saved_list()

    def _load_named_selection(self, settings_key: str) -> None:
        """Restore a previously saved selection in the tree."""
        taxids = self._settings.value(settings_key, [])
        if not taxids:
            return
        # Select each taxid in tree (switch to tree view first)
        self._switch_view("tree")
        self._tree_widget._clear_multi_selection(emit=False)
        for tid in taxids:
            node = self._tree_widget._node_items.get(str(tid))
            if node:
                self._tree_widget._multi_selected_taxids.add(str(tid))
                node.set_multi_selected(True)
        all_sel = set(self._tree_widget._multi_selected_taxids)
        self._tree_widget.multi_selection_changed.emit(list(all_sel))

    def _clear_all_saved_selections(self) -> None:
        """Remove all saved selections from QSettings for this DB."""
        db_hash = getattr(self, '_db_hash', 'global')
        prefix = f"selections/{db_hash}/"
        for key in [k for k in self._settings.allKeys() if k.startswith(prefix)]:
            self._settings.remove(key)
        self._rebuild_saved_selections_menu()

    # ── Persistent toolbar settings ────────────────────────────────────────────

    def _restore_toolbar_settings(self) -> None:
        """Restore toolbar state from previous session."""
        s = self._settings
        # Apply theme and tree orientation
        apply_theme(s.value("display/theme", DEFAULT_THEME))
        ltr = s.value("display/ltrLayout", True, type=bool)
        if hasattr(self, "_tree_widget"):
            self._tree_widget.set_ltr_layout(ltr)
            self._tree_widget.refresh_theme()
        self._emit_theme_changed()
        rank = s.value("defaults/rankFilter", s.value("toolbar/rankFilter", "family"))
        if self._rank_combo.findText(rank) >= 0:
            self._rank_combo.blockSignals(True)
            self._rank_combo.setCurrentText(rank)
            self._rank_combo.blockSignals(False)
        # Evidence filter (replaces the old Min. support combo; its saved toolbar/supportFilter value is ignored).
        # Applied to the views later, when a file is loaded (the tree and list read self._evidence_state).
        from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads
        self._evidence_state = (clean_max_tier(s.value("filter/evidenceMaxTier", 6)),
                                clean_min_reads(s.value("filter/minReads", 0)),
                                clean_basis(s.value("filter/minReadsBasis", "direct")))
        self._tier_strip.set_max_tier(self._evidence_state[0])
        self._evidence_window.set_state(*self._evidence_state)
        self._set_evidence_filter(persist=False)
        # Scale/layout/node/norm/color/label/count: find by data value, fallback to index 0
        for combo, key, default in [
            (self._scale_combo,        "defaults/scaleMode",    "sqrt"),
            (self._layout_combo,       "defaults/layoutMode",   "cladogram"),
            (self._node_display_combo, "defaults/nodeDisplay",  "pie"),
            (self._norm_combo,         "defaults/normMode",     "reads"),
            (self._color_by_combo,     "defaults/colorBy",      "tier"),
            (self._label_mode_combo,   "defaults/labelMode",    "name_reads"),
            (self._count_combo,        "tree/count_display",    "cumulative"),
            (self._label_filter_combo, "tree/label_visibility", "direct_major"),
        ]:
            val = s.value(key, default)
            idx2 = combo.findData(val)
            if idx2 >= 0:
                combo.blockSignals(True)
                combo.setCurrentIndex(idx2)
                combo.blockSignals(False)
        if hasattr(self, "_legend_panel"):
            self._legend_panel.set_color_mode(self._color_by_combo.currentData())   # Legend selector shows the restored mode
        self._min_reads_spin.blockSignals(True)
        self._min_reads_spin.setValue(s.value("defaults/minReads", 0, type=int))
        self._min_reads_spin.blockSignals(False)
        self._min_damage_spin.blockSignals(True)
        self._min_damage_spin.setValue(s.value("defaults/minDamage", 0.0, type=float))
        self._min_damage_spin.blockSignals(False)
        tips = s.value("defaults/tipsEnabled", True, type=bool)
        self._tips_btn.setChecked(tips)
        self._detail_panel.set_tips_enabled(tips)
        # Sync theme toolbar combo with saved theme
        saved_theme = s.value("display/theme", DEFAULT_THEME)
        idx_t = self._theme_tb_combo.findData(saved_theme)
        if idx_t >= 0:
            self._theme_tb_combo.blockSignals(True)
            self._theme_tb_combo.setCurrentIndex(idx_t)
            self._theme_tb_combo.blockSignals(False)
        # Sync display panel's rounded-branches checkbox
        branch_rounded = s.value("display/branchStyle", "square") == "rounded"
        self._display_opts_panel._branches_check.blockSignals(True)
        self._display_opts_panel._branches_check.setChecked(branch_rounded)
        self._display_opts_panel._branches_check.blockSignals(False)
        # Apply count display + label visibility to tree widget (signals were blocked above)
        if hasattr(self, "_tree_widget"):
            self._tree_widget.set_count_display(
                s.value("tree/count_display", "cumulative")
            )
            self._tree_widget.set_label_visibility(
                s.value("tree/label_visibility", "direct_major")
            )
        self._load_badge_settings()
        self._load_node_size_settings()
        self._color_fallback_from = None
        if getattr(self, "_db", None) is not None:
            # A file is open: re-check the restored mode against its data (grey-tree guard).
            self._update_simulation_color_mode_gate()

    def _save_toolbar_settings(self) -> None:
        """Persist current toolbar state so it survives across sessions."""
        s = self._settings
        s.setValue("toolbar/rankFilter", self._rank_combo.currentText())
        # Also update defaults/* keys so Settings dialog stays in sync
        s.setValue("defaults/rankFilter", self._rank_combo.currentText())
        s.setValue("defaults/scaleMode", self._scale_combo.currentData())
        s.setValue("defaults/layoutMode", self._layout_combo.currentData())
        s.setValue("defaults/nodeDisplay", self._node_display_combo.currentData())
        s.setValue("defaults/normMode", self._norm_combo.currentData())
        # While the open file lacks data for the saved mode (temporary tier fallback), keep the saved preference.
        pref = getattr(self, "_color_fallback_from", None)
        s.setValue("defaults/colorBy", pref if pref else self._color_by_combo.currentData())
        s.setValue("defaults/labelMode", self._label_mode_combo.currentData())
        s.setValue("tree/count_display", self._count_combo.currentData())
        s.setValue("tree/label_visibility", self._label_filter_combo.currentData())
        s.setValue("defaults/minReads", self._min_reads_spin.value())
        s.setValue("defaults/minDamage", self._min_damage_spin.value())
        s.setValue("defaults/tipsEnabled", self._tips_btn.isChecked())
        s.setValue("display/branchStyle", "rounded" if self._act_branch_style.isChecked() else "square")
        self._save_badge_settings()

    # ── Settings dialog ────────────────────────────────────────────────────────

    def _post_init_log(self, session_log_path: str) -> None:
        """Show startup banner in terminal window. Call once from app.py after window.show()."""
        from qtpy.QtWidgets import QApplication as _QApp
        version = _QApp.applicationVersion()
        self.log_window.show_startup_banner(version, session_log_path)

    def _append_log_line(self, msg: str) -> None:
        self.log_window.append(msg)
        self._act_log_dock.setChecked(self.log_window.isVisible())

    def _show_settings(self) -> None:
        dlg = SettingsDialog(self, self._settings)
        if dlg.exec() == QDialog.Accepted:
            theme_name = self._settings.value("display/theme", DEFAULT_THEME)
            apply_theme(theme_name)
            tree_style = self._settings.value("display/treeStyle", "Auto (match theme)")
            apply_tree_style(tree_style, theme_name)
            ltr = self._settings.value("display/ltrLayout", True, type=bool)
            self._tree_widget.set_ltr_layout(ltr)
            self._tree_widget.refresh_theme()
            self._restore_toolbar_settings()
            self._emit_theme_changed()

    # ── Batch output panel ─────────────────────────────────────────────────────

    def _open_batch_output(self) -> None:
        start = self._settings.value("mainWindow/lastBatchDir", "")
        chosen = QFileDialog.getExistingDirectory(
            self, "Open batch output directory", str(start)
        )
        if chosen:
            self._settings.setValue("mainWindow/lastBatchDir", chosen)
            self._batch_panel.set_batch_dir(chosen)
            self._switch_view("batch")

    # ── Analysis dialogs ───────────────────────────────────────────────────────

    def run_analysis_dialog(self) -> None:
        from .run_dialog import RunAnalysisDialog
        dlg = RunAnalysisDialog(self)
        dlg.exec()

    def open_launch_wizard(self, profile_path: Optional[str] = None):
        """Open the launch wizard (one window; an open one is raised). Returns the window, or None when it cannot start."""
        wizard = getattr(self, "_launch_wizard", None)
        if wizard is None or not wizard.isVisible():
            if wizard is not None:
                wizard.deleteLater()        # a closed wizard is dropped, so instances do not accumulate
                self._launch_wizard = None
            try:
                from .launch_wizard.window import FilletLaunchWizard
                wizard = FilletLaunchWizard(parent=self)
            except Exception as exc:    # noqa: BLE001 - a wizard problem must not break the main window
                QMessageBox.warning(self, "Launch wizard", "The launch wizard could not be opened:\n%s" % exc)
                return None
            wizard.setWindowModality(Qt.WindowModality.NonModal)
            wizard.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, False)
            wizard.open_results_handler = self.open_db
            self._launch_wizard = wizard
            wizard.show()
            if profile_path:
                wizard.open_profile(profile_path)
        elif profile_path:
            wizard.open_profile(profile_path)
        wizard.raise_()
        wizard.activateWindow()
        return wizard

    def open_run_profile(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open run profile", "", "Run profiles (*.toml);;All files (*)")
        if path:
            self.open_launch_wizard(path)

    def reclassify_subtree_dialog(self, taxids: List[str], taxon_name: str) -> None:
        # ReclassifySubtreeDialog has never worked (confirmed via the codebase
        # audit, 2026-07-10): it never uses the taxids/subtree it's given, and
        # builds a `fillet classify` command missing that subcommand's own
        # required --input/taxonomy arguments. Properly fixing it needs
        # read-extraction logic that doesn't exist anywhere in this dialog --
        # a real feature build, not a patch (see
        # project_experimental_or_dormant_features.md item 4). Disabled with a
        # clear message rather than left silently broken and reachable.
        QMessageBox.information(
            self, "Not yet implemented",
            "Re-classifying a subtree is not yet implemented.",
        )

    def _open_deconvolve_dialog(self) -> None:
        """Open the after-action deconvolution dialog."""
        # Infer sample_dir from the currently-loaded SQLite path
        sqlite_path = ""
        sample_dir = ""
        if self._db is not None:
            try:
                sqlite_path = str(self._db.path)
                # The .fillet lives in Libraries/, but its sibling
                # taxon_summary.tsv/read_assignments.tsv (what --sample-dir
                # actually needs) live in Analyses/<sample>/ -- a SIBLING of
                # Libraries/, not the same directory. Fall back to the old
                # (pre-migration / bare `fillet classify`) flat layout, where
                # they sit right next to the .fillet, if that's what's there.
                _lib_dir = Path(sqlite_path).parent
                _stem = Path(sqlite_path).stem
                _analyses_dir = _lib_dir.parent / "Analyses" / _stem
                sample_dir = str(_analyses_dir) if _analyses_dir.is_dir() else str(_lib_dir)
            except AttributeError:
                pass

        # Build clade list from currently-loaded taxa with child_distribution data
        # Walk the tree widget's layout nodes to find LCA-collapsed clades
        clades = []
        try:
            from .tree_graphics import _LayoutNode

            def _walk(node: "_LayoutNode") -> None:
                if not node.is_virtual_node:
                    m = node.data.get("metrics") or {}
                    frac = float(m.get("top_child_fraction") or 0)
                    child_name = str(m.get("top_child_name") or "")
                    cumul = node.reads
                    direct = int(m.get("direct_hard_reads") or 0)
                    lca_collapsed = cumul > 0 and direct < cumul * 0.5
                    if frac >= 0.15 and child_name and lca_collapsed:
                        clades.append((node.taxid, node.name, frac))
                for c in node.children:
                    _walk(c)

            if hasattr(self._tree_widget, "_root") and self._tree_widget._root:
                _walk(self._tree_widget._root)
        except Exception:
            pass
        clades.sort(key=lambda x: -x[2])
        clades = clades[:30]  # cap at 30 for UI readability

        dlg = DeconvolveDialog(self, sample_dir=sample_dir, sqlite_path=sqlite_path,
                               clades=clades)
        dlg.finished_ok.connect(self._on_deconvolve_finished)
        dlg.exec()

    def _on_deconvolve_finished(self, sqlite_path: str) -> None:
        """Reload the current database after successful deconvolution."""
        if sqlite_path and Path(sqlite_path).exists():
            from qtpy.QtWidgets import QMessageBox
            reply = QMessageBox.question(
                self, "Deconvolution complete",
                "Deconvolution finished. Reload the database to show updated results?",
                QMessageBox.Yes | QMessageBox.No,
            )
            if reply == QMessageBox.Yes:
                self.open_db(sqlite_path)

    def extract_reads(self) -> None:
        if self._db is None:
            QMessageBox.information(self, "No database", "Open a database first.")
            return
        taxids = self._tree_widget.get_selected_taxids()
        if not taxids:
            QMessageBox.information(self, "No selection", "Select a taxon in the tree first.")
            return
        self.extract_reads_for_taxids(taxids)

    def extract_reads_for_taxids(self, taxids: List[str]) -> None:
        """Extract reads for a list of taxids and save to file (called from tree context menu)."""
        if self._db is None:
            QMessageBox.information(self, "No database", "Open a database first.")
            return
        if not taxids:
            return
        start_dir = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Save extracted reads", str(start_dir),
            "FASTA (*.fasta *.fa);;TSV (*.tsv);;All (*)",
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        fmt = "tsv" if path.lower().endswith(".tsv") else "fasta"
        _, content = self._db.extract(taxids, fmt=fmt, limit=1_000_000)
        Path(path).write_text(content, encoding="utf-8")
        QMessageBox.information(self, "Exported", f"Reads written to:\n{path}")

    def _export_compressed_db(self) -> None:
        """File → Export compressed archive… — compress current .fillet to zip/zst."""
        if not self._db_path:
            QMessageBox.information(self, "No database", "Open a .fillet database first.")
            return
        from pathlib import Path as _Path
        import os
        try:
            from fillet.compress import compress, detect_format as _df
            _zst_ok = False
            try:
                import zstandard  # noqa: F401
                _zst_ok = True
            except ImportError:
                pass
        except ImportError as e:
            QMessageBox.critical(self, "Compress unavailable", str(e))
            return

        if _zst_ok:
            filters = "Zstandard (*.fillet.zst);;Zip archive (*.fillet.zip);;All files (*)"
        else:
            filters = "Zip archive (*.fillet.zip);;All files (*)"

        default_name = _Path(self._db_path).stem + (".fillet.zst" if _zst_ok else ".fillet.zip")
        save_dir = self._settings.value("mainWindow/lastSaveDir", str(_Path(self._db_path).parent))
        path, _ = QFileDialog.getSaveFileName(self, "Export compressed archive",
                                               str(_Path(save_dir) / default_name), filters)
        if not path:
            return

        fmt = "zst" if path.endswith(".zst") else "zip"
        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            out = compress(self._db_path, output_path=path, fmt=fmt)
            orig_mb = os.path.getsize(self._db_path) / 1_048_576
            comp_mb = os.path.getsize(out) / 1_048_576
            ratio = orig_mb / comp_mb if comp_mb else 0
        except Exception as exc:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Export failed", str(exc))
            return
        finally:
            QApplication.restoreOverrideCursor()

        QMessageBox.information(
            self, "Exported",
            f"Compressed archive saved to:\n{out}\n\n"
            f"{orig_mb:.1f} MB → {comp_mb:.1f} MB  ({ratio:.1f}× compression)"
        )
        self._settings.setValue("mainWindow/lastSaveDir", str(_Path(path).parent))

    def _open_compressed_db(self) -> None:
        """File → Open compressed database… — decompress and load a .fillet.zip/.fillet.zst."""
        try:
            from fillet.compress import decompress, detect_format
        except ImportError as e:
            QMessageBox.critical(self, "Decompress unavailable", str(e))
            return

        path, _ = QFileDialog.getOpenFileName(
            self, "Open compressed database", "",
            "Compressed Fillet (*.fillet.zip *.fillet.zst);;All files (*)"
        )
        if not path:
            return

        try:
            fmt = detect_format(path)
            if fmt not in ("zip", "zst"):
                QMessageBox.warning(self, "Unknown format",
                                    f"Cannot decompress: unrecognised format for {path}")
                return
        except Exception as exc:
            QMessageBox.warning(self, "Format error", str(exc))
            return

        import tempfile
        tmp_dir = tempfile.mkdtemp(prefix="fillet_decomp_")
        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            out_path = decompress(path, output_dir=tmp_dir)
        except Exception as exc:
            QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, "Decompress failed", str(exc))
            return
        finally:
            QApplication.restoreOverrideCursor()

        self.open_db(out_path)

    def export_csv(self) -> None:
        if self._tree_data is None:
            QMessageBox.information(self, "No data", "Open a database first.")
            return
        start_dir = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(self, "Export top taxa", str(start_dir), "CSV (*.csv);;All (*)")
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        rank = self._rank_combo.currentText()
        min_rank_idx = _rank_idx(rank)
        nodes: List[dict] = []
        _collect_nodes(self._tree_data, nodes)
        # Virtual/pseudo-taxon nodes (__unclassified__ etc.) have no real
        # taxid and aren't a real taxonomic rank -- excluded here, matching
        # TaxaDataTable's own virtual-node filtering.
        rows = [
            n for n in nodes
            if not n.get("is_virtual_node")
            and int((n.get("metrics") or {}).get("hard_reads") or 0) > 0
            and (rank == "all" or _rank_idx(n.get("rank") or "") >= min_rank_idx)
        ]
        rows.sort(key=lambda n: float((n.get("metrics") or {}).get("weighted_reads") or 0), reverse=True)
        import csv
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["taxid", "name", "rank", "hard_reads", "weighted_reads",
                         "mean_posterior", "blank_fraction", "mean_damage_score", "flags",
                         "RELIC C", "RELIC A", "A basis", "RELIC C·A", "Eco context",
                         "evidence_tier_effective", "evidence_tier_computed", "tier_user_set"])
            from ..authenticity_spokes import spoke_panel as _spoke_panel
            _sctx = getattr(self, "_spoke_ctx", None)
            for n in rows:
                m = n.get("metrics") or {}
                try:        # same computation as the chart (display only); appended at the END
                    _pn = _spoke_panel(m, _sctx)
                    _ca = [("" if _pn.ca.C != _pn.ca.C else f"{_pn.ca.C:.3f}"),
                           ("" if _pn.ca.A != _pn.ca.A else f"{_pn.ca.A:.3f}"),
                           _pn.ca.basis,
                           ("" if _pn.ca.ca != _pn.ca.ca else f"{_pn.ca.ca:.3f}"),
                           _pn.eco_text]
                except Exception:
                    _ca = ["", "", "", "", ""]
                from .. import user_tier as _ut
                _eff, _comp, _usr = _ut.tier_info(m)
                _ca += [("" if _eff is None else _eff), ("" if _comp is None else _comp), "yes" if _usr else ""]
                w.writerow([
                    n.get("taxid"), n.get("name"), n.get("rank"),
                    int(m.get("hard_reads") or 0),
                    f"{float(m.get('weighted_reads') or 0):.4f}",
                    f"{float(m.get('mean_posterior') or 0):.4f}",
                    f"{float(m.get('blank_fraction') or 0):.4f}",
                    f"{float(m.get('mean_damage_score') or 0):.4f}",
                    ";".join(n.get("flags") or []),
                ] + _ca)
        QMessageBox.information(self, "Exported", f"CSV written to:\n{path}")

    def export_biom(self) -> None:
        """Export taxa table as BIOM v1.0 JSON (compatible with QIIME2, phyloseq, etc.)."""
        if self._tree_data is None:
            QMessageBox.information(self, "No data", "Open a database first.")
            return
        start_dir = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export BIOM", str(start_dir), "BIOM JSON (*.biom *.json);;All (*)"
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        import time
        nodes: List[dict] = []
        _collect_nodes(self._tree_data, nodes)
        # Virtual/pseudo-taxon nodes (__unclassified__ etc.) have no
        # per-sample by_sample breakdown, so they always contributed a
        # phantom all-zero-data observation row (a real "taxon" in the BIOM
        # table's own metadata with zero actual matrix entries) -- excluded
        # here, matching TaxaDataTable's own virtual-node filtering.
        #
        # direct_hard_reads (reads assigned ONLY to this node, not rolled up
        # from descendants), not hard_reads (cumulative -- relic_lca.py
        # rolls every read's count up to EVERY ancestor of its assigned
        # taxid): BIOM is a strict external format (QIIME2/phyloseq) whose
        # own matrix-sum-equals-total-reads invariant real consumers rely
        # on -- using the cumulative field here counted one read once per
        # taxonomic rank in its lineage (confirmed: 900 exported "reads" for
        # 300 real reads measured), inflating totals and double-counting a
        # read's contribution at every ancestor level simultaneously.
        rows = [
            n for n in nodes
            if not n.get("is_virtual_node")
            and int((n.get("metrics") or {}).get("direct_hard_reads") or 0) > 0
        ]
        rows.sort(key=lambda n: float((n.get("metrics") or {}).get("direct_hard_reads") or 0), reverse=True)
        samples = self._samples or []
        obs_ids = [str(n.get("taxid") or n.get("name") or i) for i, n in enumerate(rows)]
        obs_meta = [
            {"taxonomy": [n.get("rank") or "no rank", n.get("name") or "?"],
             "name": n.get("name") or "?"}
            for n in rows
        ]
        data = []
        for r_idx, n in enumerate(rows):
            by_sample = (n.get("metrics") or {}).get("by_sample") or {}
            for s_idx, sid in enumerate(samples):
                val = int((by_sample.get(sid) or {}).get("direct_hard_reads") or 0)
                if val > 0:
                    data.append([r_idx, s_idx, val])
        biom = {
            "id": str(Path(path).stem),
            "format": "Biological Observation Matrix 1.0.0",
            "format_url": "http://biom-format.org",
            "type": "OTU table",
            "generated_by": "Fillet",
            "date": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "rows": [{"id": obs_ids[i], "metadata": obs_meta[i]} for i in range(len(rows))],
            "columns": [{"id": sid, "metadata": None} for sid in samples],
            "matrix_type": "sparse",
            "matrix_element_type": "int",
            "shape": [len(rows), len(samples)],
            "data": data,
        }
        Path(path).write_text(json.dumps(biom, indent=2), encoding="utf-8")
        QMessageBox.information(self, "Exported", f"BIOM written to:\n{path}")

    def export_html_report(self) -> None:
        """Generate a self-contained HTML summary report."""
        from .tree_graphics import _AUTH_TIER_COLORS
        if self._tree_data is None:
            QMessageBox.information(self, "No data", "Open a database first.")
            return
        start_dir = self._settings.value("mainWindow/lastSaveDir", "")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export HTML report", str(start_dir), "HTML (*.html);;All (*)"
        )
        if not path:
            return
        self._settings.setValue("mainWindow/lastSaveDir", str(Path(path).parent))
        nodes: List[dict] = []
        _collect_nodes(self._tree_data, nodes)
        # Virtual/pseudo-taxon nodes (__unclassified__ etc.) have no real
        # taxid and no NCBI entry -- excluded here, matching TaxaDataTable's
        # own virtual-node filtering.
        rows = [n for n in nodes if not n.get("is_virtual_node")
                and int((n.get("metrics") or {}).get("hard_reads") or 0) > 0]
        rows.sort(key=lambda n: float((n.get("metrics") or {}).get("hard_reads") or 0), reverse=True)
        samples = self._samples or []
        total_reads = int((self._tree_data.get("metrics") or {}).get("hard_reads") or 0)
        n_taxa = len(rows)
        import time
        date_str = time.strftime("%Y-%m-%d %H:%M")
        db_name = Path(self._merged_sources[0]).name if self._merged_sources else "Unknown"

        # Export theme: white page / dark ink by default; 'dark' keeps the navy look.
        from ..export_theme import get_export_theme, html_css, ensure_contrast
        import matplotlib.colors as _mc
        _theme = get_export_theme()
        _css = html_css(_theme)
        _bg_rgb = _mc.to_rgb(_css["bg"])

        def _legible(hex_colour: str) -> str:
            """Tier/flag colour at >= 4.5:1 against the report background (hue kept).  The dark option keeps
            the canonical palette untouched (it was designed for that background)."""
            if _theme == "dark":
                return hex_colour
            return _mc.to_hex(ensure_contrast(_mc.to_rgb(hex_colour), _bg_rgb, 4.5))

        def _row_html(n: dict) -> str:
            m = n.get("metrics") or {}
            reads = int(m.get("hard_reads") or 0)
            wt = float(m.get("weighted_reads") or 0)
            from ..authenticity_spokes import node_mean_damage_score   # W41b (B7): pooled, non-blank, hard-read-weighted
            dmg = node_mean_damage_score(m)
            badge = m.get("authenticity_badge") or ""
            tier = m.get("authenticity_tier")
            flags = "; ".join(n.get("flags") or [])
            pct = f"{reads / total_reads * 100:.2f}%" if total_reads > 0 else ""
            # Previously a hand-written 3-way ternary that only distinguished
            # tier 1 (green) and tier 2 (blue), lumping every other real tier
            # (0/3/4/5) into the same gold used for tier 3 -- so a Tier 0
            # ("Rejected") taxon rendered in the SAME colour as a genuinely
            # confident Tier 3/4 one, instead of the canonical red everywhere
            # else in the app uses for Tier 0. Use the real canonical palette
            # directly so this can't drift out of sync again.
            if tier in _AUTH_TIER_COLORS:
                from ..tier_symbols import svg_symbol as _tier_svg   # painted symbol (black outline + tier fill)
                from .. import user_tier as _ut
                _utxt = f" ({_ut.user_tier_text(m)})" if _ut.is_user_set(m) else ""
                tier_td = f'<td style="color:{_legible(_AUTH_TIER_COLORS[tier].name())};">{_tier_svg(tier, 14)} T{tier}{_utxt}</td>'
            else:
                tier_td = "<td></td>"
            flag_td = f'<td style="color:{_legible("#e08028")};">{flags}</td>' if flags else "<td></td>"
            return (f"<tr><td>{n.get('name')}</td><td>{n.get('rank')}</td>"
                    f"<td>{reads:,}</td><td>{pct}</td><td>{wt:.1f}</td>"
                    f"<td>{dmg:.3f}</td>{tier_td}{flag_td}</tr>")

        table_rows = "\n".join(_row_html(n) for n in rows[:200])
        html = f"""<!DOCTYPE html>
<html lang="en">
<head><meta charset="UTF-8"><title>Fillet Report — {db_name}</title>
<style>
body{{background:{_css['bg']};color:{_css['fg']};font-family:Consolas,monospace;font-size:11px;margin:20px}}
h1{{color:{_legible('#3498e0')};font-size:18px}}h2{{color:{_css['dim']};font-size:13px;border-bottom:1px solid {_css['border']}}}
table{{border-collapse:collapse;width:100%}}
th{{background:{_css['panel']};color:{_css['dim']};text-align:left;padding:4px 8px;position:sticky;top:0}}
td{{padding:3px 8px;border-bottom:1px solid {_css['border']}}}
tr:hover{{background:{_css['panel']}}}
.meta{{color:{_css['dim']};font-size:10px;margin-bottom:16px}}
</style></head>
<body>
<h1>Fillet Classification Report</h1>
<div class="meta">
  Database: {db_name} &nbsp;|&nbsp;
  Generated: {date_str} &nbsp;|&nbsp;
  Samples: {len(samples)} &nbsp;|&nbsp;
  Total reads: {total_reads:,} &nbsp;|&nbsp;
  Classified taxa: {n_taxa}
</div>
<h2>Top taxa (by hard reads)</h2>
<table>
<tr><th>Taxon</th><th>Rank</th><th>Reads</th><th>%</th><th>Weighted</th>
<th>Damage</th><th>Auth</th><th>Flags</th></tr>
{table_rows}
</table>
</body></html>"""
        Path(path).write_text(html, encoding="utf-8")
        QMessageBox.information(self, "Exported", f"HTML report written to:\n{path}")

    def _show_bug_report(self) -> None:
        """Collect system info + log tail and export a bug report file."""
        import datetime as _dt
        import platform
        import sys
        from fillet import __version__ as _fv
        from qtpy.QtWidgets import (
            QDialog, QVBoxLayout, QHBoxLayout, QLabel, QDialogButtonBox, QPushButton, QFileDialog,
        )

        dlg = QDialog(self)
        dlg.setWindowTitle("Report a Bug")
        dlg.setMinimumWidth(660)
        dlg.setMinimumHeight(560)
        lay = QVBoxLayout(dlg)
        lay.setSpacing(10)
        lay.setContentsMargins(16, 16, 16, 12)

        lay.addWidget(QLabel(
            "<b>Describe what happened</b> "
            "<span style='color:#7890a0;'>(optional — leave blank for a log-only report)</span>"
        ))

        desc_edit = QPlainTextEdit()
        desc_edit.setPlaceholderText(
            "Steps to reproduce:\n1. \n2. \n\nExpected: \nActual: "
        )
        desc_edit.setFixedHeight(140)
        lay.addWidget(desc_edit)

        # System info preview
        _log_path_str = ""
        try:
            _log_dir = Path.home() / ".fillet" / "logs"
            _logs = sorted(_log_dir.glob("fillet_*.log"), key=lambda p: p.stat().st_mtime)
            if _logs:
                _log_path_str = str(_logs[-1])
        except Exception:
            pass

        _crash_path_str = ""
        try:
            _crash_dir = Path.home() / ".fillet" / "crashes"
            _crashes = sorted(_crash_dir.glob("crash_*.txt"), key=lambda p: p.stat().st_mtime)
            if _crashes:
                _crash_path_str = str(_crashes[-1])
        except Exception:
            pass

        sysinfo_lines = [
            f"Fillet: {_fv}",
            f"Python: {sys.version.split()[0]}",
            f"Platform: {platform.platform()}",
            f"Session log: {_log_path_str or '(not found)'}",
            f"Last crash: {_crash_path_str or '(none)'}",
        ]
        _db = getattr(self, '_db', None)
        if _db and getattr(_db, 'path', None):
            sysinfo_lines.append(f"Open file: {_db.path}")
        sysinfo_text = "\n".join(sysinfo_lines)

        lay.addWidget(QLabel("<b>System information (auto-collected)</b>"))
        sys_lbl = QPlainTextEdit()
        sys_lbl.setReadOnly(True)
        sys_lbl.setPlainText(sysinfo_text)
        sys_lbl.setFixedHeight(100)
        lay.addWidget(sys_lbl)

        # Log tail — last N lines from session log
        _log_hdr = QHBoxLayout()
        _log_hdr.addWidget(QLabel(
            "<b>Recent session log</b> "
            "<span style='color:#7890a0;'>(last 150 lines)</span>"
        ))
        _log_hdr.addStretch()
        if _log_path_str:
            btn_open_log = QPushButton("Open Full Log…")
            btn_open_log.setFixedHeight(22)
            def _open_log_file(p=_log_path_str):
                import subprocess as _sp
                try:
                    _sp.Popen(["xdg-open", p])
                except Exception:
                    pass
            btn_open_log.clicked.connect(_open_log_file)
            _log_hdr.addWidget(btn_open_log)
        lay.addLayout(_log_hdr)
        log_edit = QPlainTextEdit()
        log_edit.setReadOnly(True)
        log_edit.setMinimumHeight(180)
        try:
            if _log_path_str:
                with open(_log_path_str, encoding="utf-8", errors="replace") as _lf:
                    lines = _lf.readlines()
                log_edit.setPlainText("".join(lines[-150:]))
        except Exception as e:
            log_edit.setPlainText(f"(could not read log: {e})")
        lay.addWidget(log_edit, 1)

        btns = QDialogButtonBox(QDialogButtonBox.Cancel)
        export_btn = QPushButton("Save Report…")
        export_btn.setDefault(True)
        btns.addButton(export_btn, QDialogButtonBox.AcceptRole)
        btns.rejected.connect(dlg.reject)

        def _do_export():
            ts = _dt.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
            default_name = f"fillet_bugreport_{ts}.txt"
            save_path, _ = QFileDialog.getSaveFileName(
                dlg, "Save Bug Report", str(Path.home() / default_name),
                "Text files (*.txt)"
            )
            if not save_path:
                return
            try:
                with open(save_path, "w", encoding="utf-8") as fh:
                    fh.write(f"=== Fillet Bug Report {ts} ===\n\n")
                    fh.write("--- User description ---\n")
                    fh.write(desc_edit.toPlainText().strip() or "(none provided)")
                    fh.write("\n\n--- System information ---\n")
                    fh.write(sysinfo_text)
                    fh.write("\n\n--- Session log tail ---\n")
                    fh.write(log_edit.toPlainText())
                    if _crash_path_str:
                        fh.write("\n\n--- Last crash report ---\n")
                        try:
                            fh.write(Path(_crash_path_str).read_text(encoding="utf-8",
                                                                      errors="replace"))
                        except Exception as e:
                            fh.write(f"(could not read crash file: {e})")
                dlg.accept()
                from qtpy.QtWidgets import QMessageBox
                QMessageBox.information(
                    self, "Bug Report Saved",
                    f"Report saved to:\n{save_path}\n\n"
                    "Please attach this file when reporting issues at:\n"
                    "https://github.com/EvoGenomicsLab/TackleBox/issues"
                )
            except Exception as e:
                from qtpy.QtWidgets import QMessageBox
                QMessageBox.warning(dlg, "Save Failed", f"Could not save report:\n{e}")

        export_btn.clicked.connect(_do_export)
        lay.addWidget(btns)
        dlg.exec()

    def _show_about(self) -> None:
        from qtpy.QtWidgets import QDialog, QVBoxLayout, QDialogButtonBox
        dlg = QDialog(self)
        dlg.setWindowTitle("About Fillet")
        dlg.setMinimumWidth(560)
        lay = QVBoxLayout(dlg)
        lay.setSpacing(14)
        lay.setContentsMargins(20, 20, 20, 16)

        logo_path = Path(__file__).parent / "resources" / "fillet_app_splash-vertical_simple-web.png.png"
        if not logo_path.exists():
            logo_path = Path(__file__).parent / "resources" / "banner.png"
        if logo_path.exists():
            raw_pm = QPixmap(str(logo_path))
            if not raw_pm.isNull():
                logo_pm = raw_pm.scaledToHeight(260, Qt.SmoothTransformation)
                img_lbl = QLabel()
                img_lbl.setPixmap(logo_pm)
                img_lbl.setAlignment(Qt.AlignCenter)
                lay.addWidget(img_lbl)

        txt = QLabel(
            "<p style='text-align:center; font-size:11pt;'>"
            "<b>Fillet</b> — aDNA Metagenomic Classifier &amp; Browser<br>"
            "<span style='font-size:9pt; color:#7890a0;'>"
            "Part of the <b>TackleBox</b> suite &mdash; free &amp; open source.<br>"
            "A smarter, aDNA-native alternative to MEGAN7 with full CLI parity."
            "</span></p>"
        )
        txt.setWordWrap(True)
        txt.setAlignment(Qt.AlignCenter)
        lay.addWidget(txt)

        btns = QDialogButtonBox(QDialogButtonBox.Ok)
        btns.accepted.connect(dlg.accept)
        lay.addWidget(btns)
        dlg.exec()

    # W39: default side-dock widths. DOCK_LAYOUT_VERSION is stored in QSettings; when it differs from the stored
    # value (first run, or after this change shipped) the compact default widths are applied ONCE on top of any
    # restored state, then the version is recorded so later user resizes (saved by closeEvent) are respected.
    # 1.1.1 (v3): both side docks default to the SAME width (~19.5% of the window, 300-420 px: 370 px on a 1910 px window) so
    # the tree is the dominant part; the bump re-applies the defaults ONCE over any saved (e.g. wide-right) layout.
    # v4 (1.1.1): v3 was stamped by a build whose Assembly tab (sizeHint 720 px) opened the right dock wide, and the
    # wide width was then saved by closeEvent -- so v3 conf files carry a wide right dock; v4 resets it once.
    DOCK_LAYOUT_VERSION = 4
    DOCK_LAYOUT_KEY = "mainWindow/dockLayoutVersion"
    RIGHT_DOCK_FRAC, RIGHT_DOCK_MIN, RIGHT_DOCK_MAX = 0.195, 300, 420
    LEFT_DOCK_FRAC, LEFT_DOCK_MIN, LEFT_DOCK_MAX = 0.195, 300, 420

    def showEvent(self, e) -> None:
        super().showEvent(e)
        # The window may still change size right after its first show (maximised by the window manager): when the default
        # widths were just applied (first run / layout version bump), apply them again once the final size is known.
        if getattr(self, "_dock_defaults_pending", False):
            self._dock_defaults_pending = False
            _after(self, 0, self.apply_default_dock_widths)
            _after(self, 500, self.apply_default_dock_widths)
            # the window manager may maximise / resize us for a moment after the first show: keep re-applying the
            # defaults on resizes during this settle window only (a later user drag is never touched)
            import time as _t
            self._dock_settle_until = _t.monotonic() + 1.5

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        until = getattr(self, "_dock_settle_until", 0.0)
        if until:
            import time as _t
            if _t.monotonic() < until:
                _after(self, 0, self.apply_default_dock_widths)
            else:
                self._dock_settle_until = 0.0

    def default_dock_widths(self, window_width: Optional[int] = None) -> tuple:
        """(left, right) default side-dock widths in px for a window of the given width."""
        w = int(window_width if window_width else self.width())
        left = max(self.LEFT_DOCK_MIN, min(self.LEFT_DOCK_MAX, int(round(w * self.LEFT_DOCK_FRAC))))
        right = max(self.RIGHT_DOCK_MIN, min(self.RIGHT_DOCK_MAX, int(round(w * self.RIGHT_DOCK_FRAC))))
        return left, right

    def apply_default_dock_widths(self) -> None:
        """Set the left (Samples/Legend/...) and right (Taxon details) docks to their compact default widths."""
        left, right = self.default_dock_widths()
        docks, sizes = [], []
        if self._sample_dock.isVisible() or not self._sample_dock.isFloating():
            docks.append(self._sample_dock); sizes.append(left)
        docks.append(self._detail_dock); sizes.append(right)
        try:
            self.resizeDocks(docks, sizes, Qt.Horizontal)
        except Exception:
            pass

    def reset_dock_layout(self) -> None:
        """View > Reset side-dock widths: re-apply the default widths (left = right, ~19.5% of the window) now."""
        self.apply_default_dock_widths()
        _after(self, 0, self.apply_default_dock_widths)

    def _restore_geometry(self) -> None:
        geom = self._settings.value("mainWindow/geometry")
        state = self._settings.value("mainWindow/state")
        self._geometry_restored = False
        if geom:
            try:
                self._geometry_restored = bool(self.restoreGeometry(geom))
            except Exception:
                self._geometry_restored = False
        try:        # centre on the screen being loaded onto; a restored window moves only when entirely off every screen
            from .placement import place_on_first_show
            place_on_first_show(self, self._geometry_restored)
        except Exception:
            pass
        if state:
            # version=3 matches two-toolbar no-break layout; older states are ignored
            self.restoreState(state, 3)
        try:
            _lv = int(self._settings.value(self.DOCK_LAYOUT_KEY, 0) or 0)
        except (TypeError, ValueError):
            _lv = 0
        if _lv != self.DOCK_LAYOUT_VERSION or not state:
            self._settings.setValue(self.DOCK_LAYOUT_KEY, self.DOCK_LAYOUT_VERSION)
            self._dock_defaults_pending = True
            self.apply_default_dock_widths()
            _after(self, 0, self.apply_default_dock_widths)
        # Taxon Details always starts open regardless of how the last session left
        # it — restoreState can silently hide it, and it's important enough that
        # a stale "closed" preference shouldn't persist across launches.
        self._detail_dock.setVisible(True)
        self._act_detail_dock.setChecked(True)
        # The Inspector dock must never end up floating — restoreState() restores
        # a dock's floating flag/geometry straight from the saved byte stream,
        # bypassing the DockWidgetFloatable feature check above. A state saved
        # before floating was disabled (or a second monitor that's since been
        # disconnected) could otherwise leave it detached and effectively lost.
        if self._inspect_dock.isFloating():
            self._inspect_dock.setFloating(False)
            self.addDockWidget(Qt.BottomDockWidgetArea, self._inspect_dock)
        # W33: a saved dock height must not outlive the content state (the bar always starts collapsed, so a
        # restored tall dock would show a blank area under the header): start minimised, restore on expand.
        try:
            self._on_inspector_collapse()
        except Exception:
            pass

    def closeEvent(self, event) -> None:
        # An open launch wizard is asked first (its own unsaved-changes and stop-the-run questions); if it refuses, stay open.
        wizard = getattr(self, "_launch_wizard", None)
        try:
            if wizard is not None and wizard.isVisible():
                wizard.reject()
                if wizard.isVisible():
                    event.ignore()
                    return
        except RuntimeError:        # the wizard was already deleted
            pass
        self._settings.setValue("mainWindow/geometry", self.saveGeometry())
        self._settings.setValue("mainWindow/state", self.saveState(3))
        self._save_toolbar_settings()
        self.log_window.force_close()
        # No timer may fire (and queue work for a half-destroyed window) between here and the end-of-session teardown
        # (teardown.shutdown_gui, called by app.main() once the event loop returns).
        try:
            for _t in self.findChildren(QTimer):
                _t.stop()
        except RuntimeError:
            pass
        # ViewerDB.close() removes its zip-extracted temp file (see its own
        # docstring); ViewerDB.__del__ falls back to the same close(), but a
        # QMainWindow holding a ViewerDB via Qt-parented signal connections is
        # exactly the kind of reference cycle CPython's GC doesn't promptly
        # collect, so every zip-container .fillet ever opened was leaking its
        # full extracted temp DB permanently rather than being cleaned up here.
        # An unhandled exception inside a Qt event-handler callback aborts the
        # whole process rather than raising normally, so guard defensively
        # (self._db is occasionally a lightweight stand-in elsewhere, not
        # always a real ViewerDB).
        if self._db is not None and hasattr(self._db, "close"):
            try:
                self._db.close()
            except Exception:
                pass
        super().closeEvent(event)
