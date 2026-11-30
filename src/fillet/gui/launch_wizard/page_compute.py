"""Compute page (design 6.9): where the results go, how many threads to use, and how the run behaves.

Output folder and logs, the report switches, read ledger and benchmark, the thread setting (automatic, a percentage or an
exact number, with a live line about this computer), parallel chunks, EM passes, the sequence cap, and run behaviour.
Every option is a :class:`~.widgets.setting_row.SettingRow`; the thread editor is the same widget the Advanced page
uses. Folder facts (empty, resumable, not writable) are computed on a worker (:func:`fillet.wizard.computemodel.outdir_facts`).
"""
from __future__ import annotations

from typing import Any, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import QGroupBox, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from fillet.wizard import computemodel as cm
from fillet.wizard import optionrows as rows
from fillet.wizard.emit import DETACHED_METHODS, launch_method

from .style import SPACE_M, SPACE_S, set_property
from .widgets.row_page import RowPageBase
from .widgets.section import CollapsibleSection
from .workers import TaskRunner

OUTPUT_ROWS = ("outdir", "log-file", "viewer", "sqlite-viewer", "supplementary-report", "damage-plots", "merge",
               "comparison-name", "read-ledger", "benchmark")
THREAD_ROWS = ("threads",)
PASS_ROWS = ("parallel-chunks", "em-iterations", "max-seqs-per-taxon", "chunk-size", "chunk-timeout")
BEHAVIOUR_ROWS = ("resume", "stop-on-error", "yes")
SIMULATION_ROWS = ("simulation", "simulation-nt-index", "simulation-ground-truth-manifest", "simulation-metadata",
                   "simulation-min-resolution-fraction")
YES_NOTE = ("A job launched in a background session cannot answer a confirmation prompt, so the skip-confirmation switch "
            "is added to the command automatically for those launch methods.")


class ComputePage(RowPageBase):
    PAGE_KEY = "compute"
    TITLE = "Compute"
    SUBTITLE = "How many threads to use and where the results go."
    STAGE = None
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._built_for: Optional[str] = None
        self._tasks = TaskRunner(self)
        self.simulation_section: Optional[CollapsibleSection] = None
        lay = self.content_layout()

        self.output_block, self.output_layout = self._block("Output folder, logs and reports")
        self.outdir_note = QLabel("")
        self.outdir_note.setWordWrap(True)
        self.outdir_note.setTextFormat(Qt.TextFormat.PlainText)
        self.outdir_note.setAccessibleName("Output folder note")
        self.outdir_note.setVisible(False)
        self.log_button = QPushButton("")
        self.log_button.setFlat(True)
        self.log_button.setAutoDefault(False)
        self.log_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.log_button.clicked.connect(lambda _checked=False: self.suggest_log_file())
        self.thread_block, self.thread_layout = self._block("Threads")
        self.pass_block, self.pass_layout = self._block("Parallel chunks and passes")
        self.lastm_label = QLabel("")
        self.lastm_label.setProperty("role", "dim")
        self.lastm_label.setWordWrap(True)
        self.lastm_label.setTextFormat(Qt.TextFormat.PlainText)
        self.lastm_label.setAccessibleName("LAST seed matches")
        self.lastm_button = QPushButton("Open Advanced ->")
        self.lastm_button.setFlat(True)
        self.lastm_button.setAutoDefault(False)
        self.lastm_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.lastm_button.clicked.connect(lambda _checked=False: self.jump_to_page("advanced"))
        self.lastm_holder = QWidget()
        lastm_line = QHBoxLayout(self.lastm_holder)
        lastm_line.setContentsMargins(0, SPACE_S, 0, 0)
        lastm_line.setSpacing(SPACE_M)
        lastm_line.addWidget(self.lastm_label, 1)
        lastm_line.addWidget(self.lastm_button)
        self.behaviour_block, self.behaviour_layout = self._block("Run behaviour")
        self.yes_note = QLabel("")
        self.yes_note.setProperty("role", "dim")
        self.yes_note.setWordWrap(True)
        self.yes_note.setTextFormat(Qt.TextFormat.PlainText)
        self.yes_note.setAccessibleName("Skip confirmation note")
        self.sim_holder = QVBoxLayout()
        for block in (self.output_block, self.thread_block, self.pass_block, self.behaviour_block):
            lay.addWidget(block)
        lay.addLayout(self.sim_holder)
        self.add_stretch()

    def _block(self, title: str):
        box = QGroupBox(title)
        layout = QVBoxLayout(box)
        layout.setSpacing(0)
        return box, layout

    # ================================================================== build

    def _clear(self, layout: QVBoxLayout) -> None:
        while layout.count():
            item = layout.takeAt(0)
            widget = item.widget()
            if widget is None:
                continue
            widget.setParent(None)
            if widget not in (self.outdir_note, self.log_button, self.lastm_holder, self.yes_note):
                widget.deleteLater()

    def _add_rows(self, layout: QVBoxLayout, ids: Any) -> None:
        for rid in ids:
            rec = self._state.catalogue.find(rid)
            if rec is not None:
                row = self.make_row(rec)
                row.setVisible(rec.applies_to(self._state.workflow))
                layout.addWidget(row)

    def _build_rows(self, state: Any) -> None:
        for layout in (self.output_layout, self.thread_layout, self.pass_layout, self.behaviour_layout, self.sim_holder):
            self._clear(layout)
        self._row_map.clear()
        self._fields.clear()
        self.simulation_section = None
        self._built_for = state.workflow
        self._defaults = state.defaults()
        self._add_rows(self.output_layout, OUTPUT_ROWS[:1])
        self.output_layout.addWidget(self.outdir_note)             # directly under the Output folder row it describes
        self._add_rows(self.output_layout, OUTPUT_ROWS[1:2])
        self.output_layout.addWidget(self.log_button, 0, Qt.AlignmentFlag.AlignLeft)
        self._add_rows(self.output_layout, OUTPUT_ROWS[2:])
        self._add_rows(self.thread_layout, THREAD_ROWS)
        self._add_rows(self.pass_layout, PASS_ROWS)
        self.pass_layout.addWidget(self.lastm_holder)
        self._add_rows(self.behaviour_layout, BEHAVIOUR_ROWS)
        self.behaviour_layout.addWidget(self.yes_note)
        records = [r for r in (state.catalogue.find(i) for i in SIMULATION_ROWS) if r is not None]
        if records:
            self.simulation_section = CollapsibleSection("compute-simulation", "Simulation grading (benchmark runs only)",
                                                         records, self.make_row)
            self.sim_holder.addWidget(self.simulation_section)

    # ================================================================== page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        if self._built_for != state.workflow:
            self._build_rows(state)
        else:
            self.refresh_rows()
        self._update_static_lines()
        self.check_outdir()

    def get_state(self, state: Any) -> None:
        self._state = state

    def report_received(self, report: Any) -> None:
        self._update_static_lines()

    # ================================================================== lines under the rows

    def _update_static_lines(self) -> None:
        state = self._state
        if state is None:
            return
        last_m = state.catalogue.find("last-m")
        if last_m is not None and last_m.applies_to(state.workflow):
            self.lastm_label.setText("%s: %s (set on the Advanced page)" % (
                last_m.label or "LAST seed matches", rows.format_value(last_m, rows.get_value(state, last_m))))
            self.lastm_holder.setVisible(True)
        else:
            self.lastm_holder.setVisible(False)
        forced = launch_method(state) in DETACHED_METHODS
        self.yes_note.setText(YES_NOTE if forced else "")
        self.yes_note.setVisible(forced)
        self.log_button.setText("Put the log in the output folder (fillet_%s.log)" % state.workflow)
        self.log_button.setToolTip("Write the log inside the output folder")
        self.log_button.setVisible(state.catalogue.find("log-file") is not None)

    def suggest_log_file(self) -> None:
        """Set the log file to ``{outdir}/fillet_<workflow>.log`` (the command builder expands the folder)."""
        state = self._state
        row = self._row_map.get("log-file")
        if state is None or row is None:
            return
        rows.set_value(state, row.record, cm.suggested_log_path(state.workflow))
        row.refresh()
        self.emit_changed()

    def row_changed(self, option_id: str) -> None:
        if option_id in ("outdir", "resume"):
            self.check_outdir()
        if option_id in ("last-m",):
            self._update_static_lines()

    # ================================================================== output folder (worker)

    def check_outdir(self) -> None:
        state = self._state
        if state is None:
            return
        path = str(state.options.get("outdir") or "")
        resume = bool(state.get_option("resume")) if state.catalogue.find("resume") is not None else True
        self._tasks.submit("outdir", lambda: cm.outdir_facts(path, resume), self._on_outdir)

    def _on_outdir(self, facts: Any, error: Optional[str]) -> None:
        if error is not None or facts is None or facts.level == "empty":
            self.outdir_note.setVisible(False)
            return
        role = {"error": "error", "warning": "warn"}.get(facts.level, "dim")
        self.outdir_note.setText(facts.text)
        set_property(self.outdir_note, "role", role)
        self.outdir_note.setVisible(True)
