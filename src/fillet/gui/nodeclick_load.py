"""Node-click loading policy for the bottom inspector panels (Alignment / Coverage / Damage / Authentication).

Display-only helpers; nothing here changes what a panel computes.

* ``MODES``: ``always`` (default; clicking a node loads the visible tab as before), ``ask`` (a small inline bar asks first
  when a DIFFERENT node is clicked) and ``manual`` (nothing loads on a node click; use the "Load for this node" button).
* The mode, the last answer given to the ask bar and the large-load threshold live in QSettings
  (``bottomPanels/loadMode``, ``bottomPanels/lastAskChoice``, ``bottomPanels/largeReadThreshold``).
* ``NodeClickAskBar``: the non-modal inline question ("Load coverage for <node> (N reads)?").
* ``LoadStateStrip``: one row above the tabs with the tab's state ("not loaded for <node>"), a "Load for this node" button,
  a Stop/Start button and the mode selector.
"""
from __future__ import annotations

from typing import Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QComboBox, QFrame, QHBoxLayout, QLabel, QPushButton, QWidget

ALWAYS, ASK, MANUAL = "always", "ask", "manual"
MODES = (ALWAYS, ASK, MANUAL)
MODE_LABELS = {ALWAYS: "Always", ASK: "Ask", MANUAL: "Manual"}
DEFAULT_MODE = ALWAYS
DEFAULT_LARGE_READS = 20_000     # nodes above this many reads ask first (Ask mode) before the panels load

KEY_MODE = "bottomPanels/loadMode"
KEY_LAST_CHOICE = "bottomPanels/lastAskChoice"
KEY_LARGE = "bottomPanels/largeReadThreshold"


def normalise_mode(value) -> str:
    v = str(value or "").strip().lower()
    return v if v in MODES else DEFAULT_MODE


def read_mode(settings) -> str:
    try:
        return normalise_mode(settings.value(KEY_MODE, DEFAULT_MODE))
    except Exception:
        return DEFAULT_MODE


def write_mode(settings, mode: str) -> None:
    try:
        settings.setValue(KEY_MODE, normalise_mode(mode))
    except Exception:
        pass


def read_large_threshold(settings) -> int:
    try:
        n = int(settings.value(KEY_LARGE, DEFAULT_LARGE_READS))
    except Exception:
        return DEFAULT_LARGE_READS
    return n if n > 0 else DEFAULT_LARGE_READS


_BTN_SS = ("QPushButton { background: #1c3050; color: #90caf9; border: 1px solid #3498e0; border-radius: 3px; "
           "font-size: 8pt; padding: 2px 8px; }"
           "QPushButton:hover { background: #224060; }"
           "QPushButton:disabled { color: #3a5060; border-color: #2a4060; background: #131a28; }")


def _btn(text: str, tip: str, parent=None) -> QPushButton:
    b = QPushButton(text, parent)
    b.setToolTip(tip)
    b.setFixedHeight(22)
    b.setStyleSheet(_BTN_SS)
    return b


class NodeClickAskBar(QFrame):
    """Inline (non-modal) question shown above the bottom tabs.  Normal form: [Load] [Not now] [Always] [Manual].
    Large-load form (node above the threshold): [Load] [Load capped] [Cancel]."""

    loadClicked = Signal()
    notNowClicked = Signal()
    alwaysClicked = Signal()
    manualClicked = Signal()
    cappedClicked = Signal()
    cancelClicked = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("nodeclick_ask_bar")
        self.setStyleSheet("QFrame#nodeclick_ask_bar { background: #3a2f12; border-top: 1px solid #c8a010; "
                           "border-bottom: 1px solid #c8a010; } QLabel { color: #f3e3b0; font-size: 9pt; "
                           "background: transparent; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 3, 8, 3)
        lay.setSpacing(6)
        self.label = QLabel("", self)
        self.label.setWordWrap(False)
        lay.addWidget(self.label, 1)
        self.load_btn = _btn("Load", "Load this tab for the clicked node now.", self)
        self.not_now_btn = _btn("Not now", "Leave the panels as they are. Use 'Load for this node' any time.", self)
        self.always_btn = _btn("Always", "Always load the panels when a node is clicked (no more questions).", self)
        self.manual_btn = _btn("Manual", "Never load on a node click; use the 'Load for this node' button.", self)
        self.capped_btn = _btn("Load capped", "Load only the highest-posterior reads (the tab's current Cap).", self)
        self.cancel_btn = _btn("Cancel", "Do not load this node's reads.", self)
        for b in (self.load_btn, self.capped_btn, self.not_now_btn, self.always_btn, self.manual_btn, self.cancel_btn):
            lay.addWidget(b)
        self.load_btn.clicked.connect(lambda _=False: self.loadClicked.emit())
        self.not_now_btn.clicked.connect(lambda _=False: self.notNowClicked.emit())
        self.always_btn.clicked.connect(lambda _=False: self.alwaysClicked.emit())
        self.manual_btn.clicked.connect(lambda _=False: self.manualClicked.emit())
        self.capped_btn.clicked.connect(lambda _=False: self.cappedClicked.emit())
        self.cancel_btn.clicked.connect(lambda _=False: self.cancelClicked.emit())
        self.large = False
        self.set_large(False)
        self.hide()

    def set_large(self, large: bool) -> None:
        self.large = bool(large)
        for b in (self.not_now_btn, self.always_btn, self.manual_btn):
            b.setVisible(not large)
        for b in (self.capped_btn, self.cancel_btn):
            b.setVisible(large)

    def show_prompt(self, text: str, large: bool = False) -> None:
        self.set_large(large)
        self.label.setText(text)
        self.show()


class LoadStateStrip(QFrame):
    """State row: '<Tab>: not loaded for <node>' + [Load for this node] + [Stop/Start] + 'On node click' mode selector."""

    loadRequested = Signal()
    stopRequested = Signal()
    startRequested = Signal()
    modeChanged = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("nodeclick_state_strip")
        self.setStyleSheet("QFrame#nodeclick_state_strip { background: #101722; border-top: 1px solid #2c3a4a; } "
                           "QLabel { font-size: 9pt; color: #c8d6e5; background: transparent; } "
                           "QComboBox { font-size: 9pt; min-height: 20px; max-height: 22px; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 2, 8, 2)
        lay.setSpacing(6)
        self.state_lbl = QLabel("", self)
        self.state_lbl.setToolTip("Whether this tab currently shows the selected node.")
        lay.addWidget(self.state_lbl, 1)
        self.load_btn = _btn("Load for this node", "Load this tab for the selected node now (uses the tab's Cap).", self)
        self.load_btn.clicked.connect(lambda _=False: self.loadRequested.emit())
        lay.addWidget(self.load_btn)
        self.stop_btn = _btn("Stop", "Cancel the load in progress (Esc does the same). The tab stays empty until you "
                                     "press Start or Load.", self)
        self.stop_btn.clicked.connect(self._on_stop_start)
        lay.addWidget(self.stop_btn)
        self._stopped = False
        self._loading = False
        lay.addWidget(QLabel("On node click:", self))
        self.mode_combo = QComboBox(self)
        for m in MODES:
            self.mode_combo.addItem(MODE_LABELS[m], m)
        self.mode_combo.setToolTip("Always: load the visible tab when you click a node.\n"
                                   "Ask: ask first when a different node is clicked.\n"
                                   "Manual: never load on a click; use 'Load for this node'.")
        self.mode_combo.activated.connect(lambda _i: self.modeChanged.emit(self.mode()))
        lay.addWidget(self.mode_combo)

    def mode(self) -> str:
        return normalise_mode(self.mode_combo.currentData())

    def set_mode(self, mode: str) -> None:
        i = self.mode_combo.findData(normalise_mode(mode))
        self.mode_combo.blockSignals(True)
        self.mode_combo.setCurrentIndex(max(0, i))
        self.mode_combo.blockSignals(False)

    def _on_stop_start(self) -> None:
        if self._loading:
            self.stopRequested.emit()
        else:
            self.startRequested.emit()

    def set_state(self, text: str, *, loading: bool = False, loaded: bool = False, stopped: bool = False,
                  loadable: bool = True) -> None:
        """loading -> [Stop]; stopped -> [Start]; loaded -> neither; otherwise [Load for this node]."""
        self._loading, self._stopped = bool(loading), bool(stopped)
        self.state_lbl.setText(text)
        colour = "#7bd88f" if loaded else ("#f3c969" if (loading or stopped) else "#9fb3c8")
        self.state_lbl.setStyleSheet(f"color: {colour}; font-size: 9pt; background: transparent;")
        self.stop_btn.setText("Stop" if loading else "Start")
        self.stop_btn.setVisible(bool(loading or stopped))
        self.load_btn.setVisible(bool(loadable) and not loaded and not loading and not stopped)
        self.load_btn.setEnabled(bool(loadable))
