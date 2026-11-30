"""Small shared control for the bottom-panel tabs that cap how many reads they fetch (W56).

``LoadLimitBar`` shows the current cap, lets the user pick a larger cap or "all reads of this node", shows a busy
bar + Cancel while a (re)load is running and asks before pulling a very large node.  The panels own the loading;
this widget only emits ``limitRequested(limit_or_None)`` and ``cancelRequested()``.

Memory/UI bounds: "all" is capped at ``ALL_HARD_CEILING`` reads (the label says so when the node is bigger), and the
read tables render at most ``TABLE_RENDER_MAX`` rows in time-sliced chunks, so the UI stays responsive.
"""
from __future__ import annotations

from typing import Callable, Optional, Sequence

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import (QComboBox, QHBoxLayout, QLabel, QMessageBox, QProgressBar, QPushButton, QWidget)

LARGE_NODE_READS = 20_000        # "Load entire node" asks first above this many reads
ALL_HARD_CEILING = 200_000       # never hold more than this many reads in memory for one node
TABLE_RENDER_MAX = 10_000        # rows actually put in a table widget


def _fmt_cap(c: Optional[int]) -> str:
    return "All reads of this node" if c is None else f"{c:,} reads"


def confirm_large_node(parent, n_reads: int, what: str = "reads") -> bool:
    """Warn before loading a very large node.  Monkeypatched in tests."""
    capped = n_reads > ALL_HARD_CEILING
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Warning)
    box.setWindowTitle("Load entire node")
    box.setText(f"This node has about {n_reads:,} {what}.")
    box.setInformativeText(
        "Loading them all can take a while and use a lot of memory. You can cancel while it loads."
        + (f" To stay responsive at most {ALL_HARD_CEILING:,} will be loaded." if capped else ""))
    go = box.addButton("Load", QMessageBox.AcceptRole)
    box.addButton("Cancel", QMessageBox.RejectRole)
    box.setDefaultButton(box.buttons()[-1])
    box.exec()
    return box.clickedButton() is go


class LoadLimitBar(QWidget):
    limitRequested = Signal(object)     # int cap, or None for "all reads of the node"
    cancelRequested = Signal()

    def __init__(self, caps: Sequence[int] = (500, 5000, 50000), default: Optional[int] = None, parent=None,
                 noun: str = "reads"):
        super().__init__(parent)
        self.noun = noun
        self.caps = tuple(caps)
        self.default = default if default is not None else self.caps[0]
        self.node_reads: Optional[int] = None
        self.count_provider: Optional[Callable[[], Optional[int]]] = None
        self.confirm: Callable = confirm_large_node
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self.label = QLabel("Cap:", self)
        lay.addWidget(self.label)
        self.combo = QComboBox(self)
        for c in self.caps:
            self.combo.addItem(_fmt_cap(c), c)
        self.combo.addItem(_fmt_cap(None), None)
        self.combo.setToolTip(f"How many {noun} this tab loads for the selected node (the highest-posterior ones first).")
        self.set_limit(self.default, emit=False)
        self.combo.activated.connect(self._combo_activated)
        lay.addWidget(self.combo)
        self.all_btn = QPushButton("Load entire node", self)
        self.all_btn.setToolTip(f"Reload this tab with ALL {noun} of the selected node (asks first for very large nodes; "
                                f"never more than {ALL_HARD_CEILING:,} are held in memory).")
        self.all_btn.clicked.connect(lambda _=False: self.request(None))
        lay.addWidget(self.all_btn)
        self.busy = QProgressBar(self)
        self.busy.setRange(0, 0)
        self.busy.setMaximumWidth(90)
        self.busy.setTextVisible(False)
        self.busy.setVisible(False)
        lay.addWidget(self.busy)
        self.cancel_btn = QPushButton("Cancel", self)
        self.cancel_btn.setVisible(False)
        self.cancel_btn.clicked.connect(lambda _=False: self.cancelRequested.emit())
        lay.addWidget(self.cancel_btn)

    # -- state ------------------------------------------------------------------------------------
    def limit(self) -> Optional[int]:
        return self.combo.currentData()

    def set_limit(self, cap: Optional[int], emit: bool = False) -> None:
        i = self.combo.findData(cap)
        if i < 0:
            self.combo.insertItem(self.combo.count() - 1, _fmt_cap(cap), cap)
            i = self.combo.findData(cap)
        self.combo.blockSignals(True)
        self.combo.setCurrentIndex(i)
        self.combo.blockSignals(False)
        if emit:
            self.limitRequested.emit(cap)

    def set_node_reads(self, n: Optional[int]) -> None:
        self.node_reads = n
        self.all_btn.setText("Load entire node" if not n else f"Load entire node ({n:,})")

    def set_busy(self, busy: bool) -> None:
        # W60: loading feedback lives in the main window's status-bar progress bar (with its own cancel button / Esc);
        # the in-panel busy animation + Cancel were removed.  ``show_inline_busy`` re-enables them for standalone use.
        inline = bool(getattr(self, "show_inline_busy", False))
        self.busy.setVisible(bool(busy) and inline)
        self.cancel_btn.setVisible(bool(busy) and inline)
        self.combo.setEnabled(not busy)
        self.all_btn.setEnabled(not busy)

    # -- requests ---------------------------------------------------------------------------------
    def _combo_activated(self, _i: int) -> None:
        self.request(self.combo.currentData())

    def request(self, cap: Optional[int]) -> bool:
        """Ask for a (re)load with *cap* (None = whole node).  Returns False if the user declined."""
        n = self.node_reads
        if cap is None and n is None and self.count_provider is not None:
            try:
                n = self.count_provider()          # index-only COUNT; ~1 s worst case on a 10 GB file
            except Exception:
                n = None
            if n is not None:
                self.set_node_reads(n)
        if cap is None and n and n > LARGE_NODE_READS:
            if not self.confirm(self, n, self.noun):
                self.set_limit(self.default if self.limit() is None else self.limit())
                return False
        self.set_limit(cap)
        self.limitRequested.emit(cap)
        return True


def effective_limit(cap: Optional[int]) -> int:
    """SQL LIMIT to use for a cap: ``None`` (entire node) becomes the memory ceiling."""
    return ALL_HARD_CEILING if cap is None else int(cap)
