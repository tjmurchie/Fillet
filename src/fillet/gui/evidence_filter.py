"""Display filter by evidence tier and read count (the toolbar's "Min. evidence tier" control and its settings window).

Pure rule (no Qt): :func:`node_passes_evidence`.  Widgets: :class:`EvidenceTierStrip` (the six tier symbols as a
minimum-tier chooser) and :class:`EvidenceFilterWindow` (strip + minimum read count + count basis + reset + help).

Semantics
---------
* ``max_tier`` is the weakest tier still shown: 6 (default) shows every tier; 3 means "minimum evidence tier T3", which hides
  T4, T5 and T6.  Flagged taxa are tier 6 (tier 0 in files made by older versions is treated as 6).  A taxon with no tier
  (old files) is never hidden by the tier rule.
* ``min_reads`` counts DIRECT reads (reads assigned to the taxon itself) by default, or cumulative reads (the taxon plus
  everything below it) when ``basis == "cumulative"``.
* The filter hides taxa from views only; nothing is reclassified.  In the tree a hidden taxon that still has a shown
  descendant stays as a connecting ancestor; the Unclassified branch is never hidden.
"""
from __future__ import annotations

from typing import Optional

from qtpy.QtCore import QPointF, QRectF, QSize, Qt, Signal
from qtpy.QtGui import QColor, QFont, QPainter, QPen
from qtpy.QtWidgets import (
    QComboBox, QDialog, QHBoxLayout, QLabel, QPushButton, QSpinBox, QVBoxLayout, QWidget,
)

from .. import tier_symbols as _ts

TIERS = (1, 2, 3, 4, 5, 6)
BASES = (("direct", "direct reads"), ("cumulative", "cumulative reads"))

_TIER_NAMES = {1: "Very high confidence", 2: "High confidence", 3: "Supported", 4: "Tentative", 5: "Weak support",
               6: "Flagged (Blank-associated)"}


def clean_max_tier(value) -> int:
    """Clamp to 1..6; anything unreadable means 6 (show all tiers)."""
    try:
        v = int(value)
    except (TypeError, ValueError):
        return 6
    return max(1, min(6, v))


def clean_min_reads(value) -> int:
    try:
        return max(0, int(value))
    except (TypeError, ValueError):
        return 0


def clean_basis(value) -> str:
    return "cumulative" if str(value) == "cumulative" else "direct"


def is_active(max_tier: int, min_reads: int) -> bool:
    return clean_max_tier(max_tier) < 6 or clean_min_reads(min_reads) > 0


def node_passes_evidence(tier: Optional[int], direct_reads: int, cumulative_reads: int, max_tier: int = 6,
                         min_reads: int = 0, basis: str = "direct") -> bool:
    """True when a taxon is shown under the filter (see the module docstring for the rules)."""
    mt = clean_max_tier(max_tier)
    if tier is not None and mt < 6:
        t = 6 if int(tier) == 0 else int(tier)
        if t > mt:
            return False
    mr = clean_min_reads(min_reads)
    if mr > 0:
        n = cumulative_reads if clean_basis(basis) == "cumulative" else direct_reads
        if int(n or 0) < mr:
            return False
    return True


#: ONE naming scheme for every tier-based preset (toolbar Presets menu, Select menu, Filter window, Manual).
#: (key, max_tier, min_reads).  Labels are built by :func:`preset_label` from the tier symbols and names, never typed twice.
EVIDENCE_PRESETS = (
    ("t1", 1, 0),
    ("t1_t2", 2, 0),
    ("t1_t3", 3, 0),
    ("t1_t3_reads10", 3, 10),
    ("reads10", 6, 10),
    ("reads100", 6, 100),
)
_PRESET_BY_KEY = {k: (mt, mr) for k, mt, mr in EVIDENCE_PRESETS}


def tier_text(tier: int) -> str:
    """'<symbol> T3' (the same symbol the tree and legend draw)."""
    from ..authenticity_spokes import TIER_GLYPHS
    t = clean_max_tier(tier)
    return f"{TIER_GLYPHS.get(t, '')} T{t}".strip()


def preset_spec(key: str):
    """(max_tier, min_reads) of a preset key, or None."""
    return _PRESET_BY_KEY.get(str(key or "").strip().lower())


def preset_label(key: str) -> str:
    """Menu text of a preset, e.g. "⬢ T1 only (very high confidence)", "⬢ T1 to ■ T3 (supported or better), at least 10 reads",
    "Any tier, at least 100 reads"."""
    mt, mr = _PRESET_BY_KEY[key]
    if mt >= 6:
        return f"Any tier, at least {mr} reads"
    if mt == 1:
        text = f"{tier_text(1)} only ({_TIER_NAMES[1].lower()})"
    else:
        text = f"{tier_text(1)} to {tier_text(mt)} ({_TIER_NAMES[mt].lower()} or better)"
    return text + (f", at least {mr} reads" if mr > 0 else "")


def preset_tooltip(key: str, selecting: bool = False) -> str:
    """Short tooltip (<= 200 characters)."""
    mt, mr = _PRESET_BY_KEY[key]
    parts = []
    if mt < 6:
        parts.append(f"evidence tier T1 to T{mt}")
    if mr > 0:
        parts.append(f"at least {mr} direct reads")
    what = " and ".join(parts)
    if selecting:
        return f"Select the taxa with {what}. Uses each taxon's effective tier (your T6 marks included)."
    return f"Show only taxa with {what}; hides the rest from the views. Resets other filters. Not a verdict."


def summary_text(max_tier: int, min_reads: int, basis: str) -> str:
    """Short plain-language description of the active filter (status bar / tooltips)."""
    parts = []
    mt = clean_max_tier(max_tier)
    if mt < 6:
        parts.append(f"tier T1 to T{mt} only (T{mt + 1} to T6 hidden)")
    mr = clean_min_reads(min_reads)
    if mr > 0:
        parts.append(f"at least {mr} {dict(BASES)[clean_basis(basis)]}")
    return "; ".join(parts) if parts else "all tiers, any read count"


class EvidenceTierStrip(QWidget):
    """The six tier symbols in a row; click one to set the minimum evidence tier (T1 to that tier stay shown).

    Hidden tiers are drawn faded; the chosen minimum tier is underlined.  Clicking T6 shows everything (the default)."""

    max_tier_changed = Signal(int)

    def __init__(self, cell: int = 22, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self._cell = int(cell)
        self._max_tier = 6
        self.setFixedSize(self._cell * len(TIERS) + 2, self._cell + 4)
        self.setMouseTracking(True)
        self.setCursor(Qt.PointingHandCursor)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAccessibleName("Minimum evidence tier")
        self.setToolTip("Minimum evidence tier: click a symbol to hide the tiers below it.\nT6 (default) shows every tier.")

    def sizeHint(self) -> QSize:
        return self.size()

    def max_tier(self) -> int:
        return self._max_tier

    def set_max_tier(self, tier: int, emit: bool = False) -> None:
        tier = clean_max_tier(tier)
        if tier != self._max_tier:
            self._max_tier = tier
            self.update()
            if emit:
                self.max_tier_changed.emit(tier)

    def tier_at(self, x: float) -> Optional[int]:
        i = int(x // self._cell)
        return TIERS[i] if 0 <= i < len(TIERS) else None

    def cell_centre(self, tier: int) -> QPointF:
        return QPointF((TIERS.index(tier) + 0.5) * self._cell + 1, self._cell / 2.0 + 1)

    def mousePressEvent(self, e) -> None:
        t = self.tier_at(e.position().x() if hasattr(e, "position") else e.x())
        if t is not None:
            self.set_max_tier(t, emit=True)
        super().mousePressEvent(e)

    def keyPressEvent(self, e) -> None:
        if e.key() in (Qt.Key_Left, Qt.Key_Minus):
            self.set_max_tier(self._max_tier - 1, emit=True)
        elif e.key() in (Qt.Key_Right, Qt.Key_Plus):
            self.set_max_tier(self._max_tier + 1, emit=True)
        else:
            super().keyPressEvent(e)

    def tier_tip(self, x: float) -> str:
        t = self.tier_at(x)
        if t is None:
            return ""
        tail = ("shows every tier (default)" if t == 6 else f"hides T{t + 1} to T6")
        return f"Minimum tier T{t}: {_TIER_NAMES[t]}.\nClick to set; {tail}."

    def fillet_tooltip_at(self, pos) -> str:
        """Per-symbol text for the application-wide tooltip manager (which would otherwise show the static multi-line tip)."""
        return self.tier_tip(pos.x()) or self.toolTip()

    def event(self, e):
        from qtpy.QtCore import QEvent
        from qtpy.QtWidgets import QToolTip
        if e.type() == QEvent.ToolTip:
            tip = self.tier_tip(e.pos().x())
            if tip:
                QToolTip.showText(e.globalPos(), tip, self)
            return True
        return super().event(e)

    def paintEvent(self, _e) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing, True)
        size = self._cell * 0.62
        for t in TIERS:
            c = self.cell_centre(t)
            p.setOpacity(1.0 if t <= self._max_tier else 0.28)
            _ts.paint_tier_symbol(p, c.x(), c.y(), size, t)
            if t == self._max_tier:
                p.setOpacity(1.0)
                pen = QPen(QColor(self.palette().highlight().color()), 2.0)
                p.setPen(pen)
                y = self._cell + 2
                p.drawLine(QPointF(c.x() - size / 2, y), QPointF(c.x() + size / 2, y))
        p.end()


class EvidenceFilterWindow(QDialog):
    """Small tool window: minimum evidence tier + minimum read count (direct or cumulative).  Edits apply at once."""

    changed = Signal(int, int, str)     # max_tier, min_reads, basis

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setWindowTitle("Display filter: evidence tier and reads")
        self.setWindowFlag(Qt.Tool, True)
        self.setModal(False)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(6)

        head = QHBoxLayout()
        h = QLabel("Show only taxa that pass both")
        h.setFont(QFont(h.font().family(), -1, QFont.Bold))
        head.addWidget(h)
        head.addStretch(1)
        try:
            from .explainer_widgets import ExplainerButton
            head.addWidget(ExplainerButton("toolbar.evidence_filter"))
        except Exception:                                  # pragma: no cover - help button is optional chrome
            pass
        lay.addLayout(head)

        self.preset_combo = QComboBox()
        self.preset_combo.addItem("Quick settings…", "")
        for _key, _mt, _mr in EVIDENCE_PRESETS:
            self.preset_combo.addItem(preset_label(_key), _key)
            self.preset_combo.setItemData(self.preset_combo.count() - 1, preset_tooltip(_key), Qt.ToolTipRole)
        self.preset_combo.setToolTip("Quick settings: the same tier and read-count presets as the Presets menu.")
        lay.addWidget(self.preset_combo)

        lay.addWidget(QLabel("(a) Minimum evidence tier"))
        self.strip = EvidenceTierStrip(cell=30)
        lay.addWidget(self.strip)
        self.tier_label = QLabel("")
        self.tier_label.setWordWrap(True)
        self.tier_label.setStyleSheet("color: gray; font-size: 8pt;")
        lay.addWidget(self.tier_label)

        lay.addWidget(QLabel("(b) Minimum read count"))
        row = QHBoxLayout()
        self.reads_spin = QSpinBox()
        self.reads_spin.setRange(0, 1_000_000)
        self.reads_spin.setToolTip("Hide taxa with fewer reads than this. 0 = no read-count limit.")
        row.addWidget(self.reads_spin)
        self.basis_combo = QComboBox()
        for key, label in BASES:
            self.basis_combo.addItem(label, key)
        self.basis_combo.setToolTip(
            "Direct reads: reads assigned to the taxon itself.\n"
            "Cumulative reads: the taxon plus everything below it."
        )
        row.addWidget(self.basis_combo)
        row.addStretch(1)
        lay.addLayout(row)
        self.reads_label = QLabel("")
        self.reads_label.setWordWrap(True)
        self.reads_label.setStyleSheet("color: gray; font-size: 8pt;")
        lay.addWidget(self.reads_label)

        foot = QHBoxLayout()
        self.reset_btn = QPushButton("Show everything")
        self.reset_btn.setToolTip("Reset: all tiers, no read-count limit.")
        foot.addWidget(self.reset_btn)
        foot.addStretch(1)
        lay.addLayout(foot)
        note = QLabel("Hidden taxa are only hidden from view; a hidden taxon with a shown descendant stays as a "
                      "connecting ancestor in the tree.")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray; font-size: 8pt;")
        lay.addWidget(note)
        self.setMinimumWidth(300)

        self.strip.max_tier_changed.connect(lambda _t: self._emit())
        self.reads_spin.valueChanged.connect(lambda _v: self._emit())
        self.basis_combo.currentIndexChanged.connect(lambda _i: self._emit())
        self.reset_btn.clicked.connect(self._reset)
        self.preset_combo.activated.connect(self._apply_preset_index)
        self._refresh_labels()

    def _apply_preset_index(self, index: int) -> None:
        spec = preset_spec(self.preset_combo.itemData(index) or "")
        if spec is not None:
            self.set_state(spec[0], spec[1], "direct")
            self._emit()
        self.preset_combo.setCurrentIndex(0)

    def state(self):
        return self.strip.max_tier(), self.reads_spin.value(), str(self.basis_combo.currentData())

    def set_state(self, max_tier: int, min_reads: int, basis: str) -> None:
        """Set the controls without emitting."""
        for w in (self.reads_spin, self.basis_combo):
            w.blockSignals(True)
        self.strip.set_max_tier(max_tier)
        self.reads_spin.setValue(clean_min_reads(min_reads))
        self.basis_combo.setCurrentIndex(max(0, self.basis_combo.findData(clean_basis(basis))))
        for w in (self.reads_spin, self.basis_combo):
            w.blockSignals(False)
        self._refresh_labels()

    def _refresh_labels(self) -> None:
        mt, mr, basis = self.state()
        self.tier_label.setText("All tiers shown (default)." if mt >= 6 else
                                f"Showing T1 to T{mt} ({_TIER_NAMES[mt].lower()} or better); T{mt + 1} to T6 are hidden. "
                                "Tiers you set yourself (T6) count as T6.")
        self.reads_label.setText("No read-count limit." if mr <= 0 else
                                 f"Hiding taxa with fewer than {mr} {dict(BASES)[basis]}.")

    def _emit(self) -> None:
        self._refresh_labels()
        self.changed.emit(*self.state())

    def _reset(self) -> None:
        self.set_state(6, 0, self.basis_combo.currentData() or "direct")
        self._emit()

    def show_near(self, btn) -> None:
        from qtpy.QtCore import QPoint
        self.move(btn.mapToGlobal(QPoint(0, btn.height())))
        self.show()
        self.raise_()
        self.activateWindow()
