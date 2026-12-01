"""Thread setting editor shared by the Compute page and the Advanced page.

Three choices (automatic, a percentage of the CPUs, an exact number) and a live line that describes this computer.
The editor works with an *intent* (``"auto"``, ``"NN%"`` or a whole number); the number of threads is resolved by the
computer that runs the job, so the host line is only a guide. Logic lives in :mod:`fillet.wizard.computemodel`.
"""
from __future__ import annotations

from typing import Any, Callable, Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QButtonGroup, QHBoxLayout, QLabel, QRadioButton, QSpinBox, QVBoxLayout, QWidget

from fillet.wizard import computemodel as cm

from ..style import SPACE_L, SPACE_S

MAX_EXACT = 4096


class _Spin(QSpinBox):
    """A spin box that ignores the mouse wheel unless it has the focus (the page scrolls with the wheel)."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def wheelEvent(self, event: Any) -> None:  # noqa: N802
        if self.hasFocus():
            super().wheelEvent(event)
        else:
            event.ignore()


class ThreadsEditor(QWidget):
    """Radio choices for the thread intent plus a live host line and warnings."""

    intent_changed = Signal(object)

    def __init__(self, host_fn: Optional[Callable[[], cm.HostInfo]] = None, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._host_fn = host_fn or cm.host_info
        self._loading = False
        self._intent: Any = "auto"
        self.setAccessibleName("Threads")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(SPACE_S)

        self.group = QButtonGroup(self)
        self.radio_auto = QRadioButton("Automatic (recommended)")
        self.radio_percent = QRadioButton("Percentage")
        self.radio_exact = QRadioButton("Exactly")
        for rb in (self.radio_auto, self.radio_percent, self.radio_exact):
            self.group.addButton(rb)
        self.radio_auto.setToolTip("The launch script works out the number of threads on the computer where the job runs")
        self.percent = _Spin()
        self.percent.setRange(1, 100)
        self.percent.setValue(cm.DEFAULT_PERCENT)
        self.percent.setSuffix(" %")
        self.percent.setAccessibleName("Thread percentage")
        self.exact = _Spin()
        self.exact.setRange(1, MAX_EXACT)
        self.exact.setValue(max(1, cm.host_info().cpus // 2))
        self.exact.setSuffix(" threads")
        self.exact.setAccessibleName("Exact thread count")

        lay.addWidget(self.radio_auto)
        self.auto_note = QLabel("80% of the CPUs of the computer that runs the job (never fewer than four threads).")
        self.auto_note.setWordWrap(True)
        self.auto_note.setProperty("role", "dim")
        self.auto_note.setContentsMargins(SPACE_L, 0, 0, 0)
        lay.addWidget(self.auto_note)
        for rb, spin, tail in ((self.radio_percent, self.percent, "of the CPUs (never fewer than four threads)"),
                               (self.radio_exact, self.exact, "")):
            row = QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(SPACE_S)
            row.addWidget(rb)
            row.addWidget(spin)
            if tail:
                note = QLabel(tail)
                note.setProperty("role", "dim")
                note.setWordWrap(True)
                row.addWidget(note, 1)
            row.addStretch(1)
            lay.addLayout(row)

        self.host_label = QLabel("")
        self.host_label.setWordWrap(True)
        self.host_label.setTextFormat(Qt.TextFormat.PlainText)
        self.host_label.setProperty("role", "dim")
        self.host_label.setAccessibleName("This computer")
        self.advice_label = QLabel("")
        self.advice_label.setWordWrap(True)
        self.advice_label.setTextFormat(Qt.TextFormat.PlainText)
        self.advice_label.setProperty("role", "warn")
        self.advice_label.setVisible(False)
        self.advice_label.setAccessibleName("Thread warning")
        lay.addWidget(self.host_label)
        lay.addWidget(self.advice_label)

        self.radio_auto.setChecked(True)
        for rb in (self.radio_auto, self.radio_percent, self.radio_exact):
            rb.toggled.connect(lambda _checked: self._on_edit())
        self.percent.valueChanged.connect(lambda _v: self._on_edit())
        self.exact.valueChanged.connect(lambda _v: self._on_edit())
        self._sync_enabled()
        self.refresh_host()

    # ------------------------------------------------------------------ value

    def intent(self) -> Any:
        """The intent the controls currently describe."""
        if self.radio_percent.isChecked():
            return cm.make_intent(cm.KIND_PERCENT, self.percent.value())
        if self.radio_exact.isChecked():
            return cm.make_intent(cm.KIND_EXACT, exact=self.exact.value())
        return "auto"

    def set_intent(self, intent: Any, *, emit: bool = False) -> None:
        """Show *intent* without telling anyone (unless *emit*)."""
        kind = cm.kind_of(intent)
        self._loading = True
        try:
            if kind == cm.KIND_PERCENT:
                self.percent.setValue(cm.percent_of(intent))
                self.radio_percent.setChecked(True)
            elif kind == cm.KIND_EXACT:
                self.exact.setValue(min(MAX_EXACT, cm.exact_of(intent, self.exact.value())))
                self.radio_exact.setChecked(True)
            else:
                self.radio_auto.setChecked(True)
            self._sync_enabled()
        finally:
            self._loading = False
        self._intent = self.intent()
        self.refresh_host()
        if emit:
            self.intent_changed.emit(self._intent)

    # ------------------------------------------------------------------ host line

    def refresh_host(self) -> None:
        """Re-read the CPU count, load and free RAM of this computer and update the line and the warnings."""
        info = self._host_fn()
        intent = self.intent()
        self.host_label.setText(cm.host_line(info, intent))
        notes = cm.advice(intent, info)
        self.advice_label.setText("; ".join(notes))
        self.advice_label.setVisible(bool(notes))

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        from .scroll_page import widget_in_transit
        if widget_in_transit(self):
            return
        self.refresh_host()

    # ------------------------------------------------------------------ editing

    def _sync_enabled(self) -> None:
        self.percent.setEnabled(self.radio_percent.isChecked())
        self.exact.setEnabled(self.radio_exact.isChecked())

    def _on_edit(self) -> None:
        if self._loading:
            return
        self._sync_enabled()
        intent = self.intent()
        self.refresh_host()
        if intent != self._intent:
            self._intent = intent
            self.intent_changed.emit(intent)
