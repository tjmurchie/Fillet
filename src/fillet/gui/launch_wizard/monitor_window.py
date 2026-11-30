"""The run monitor: a small window that follows a run which was started in the background (``fillet wizard --monitor``).

It shows the same console as the wizard's launch page (stage, percent bar, elapsed time, estimated time left, live log,
Stop, Open results folder) for a run found from its state folder, launch script or output folder, or chosen from the
runs this user has launched. Closing the window never affects the run; Stop asks first and signals the run only after
checking that its process is the recorded one.
"""
from __future__ import annotations

import os
import sys
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QApplication, QDialog, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QMessageBox,
                            QPushButton, QVBoxLayout, QWidget)

from fillet.wizard import monitor

from .page_launch import LaunchPage
from .widgets.run_console import RunConsole


def _state_word(rec: Dict[str, Any]) -> str:
    ref = monitor._ref_from_record(rec)
    try:
        state = monitor.read_exit_state(ref)[0]
    except Exception:       # noqa: BLE001 - a record whose folder vanished is just listed
        state = "unknown"
    return {"running": "running", "finished": "finished", "failed": "failed", "stopped": "stopped", "lost": "ended without exit code",
            "not-started": "not started or removed"}.get(state, state)


class RunPicker(QDialog):
    """Lists the recorded launches (newest first) and returns the chosen one."""

    def __init__(self, runs: List[Dict[str, Any]], parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Choose a run to follow")
        self.resize(640, 360)
        self.runs = runs
        lay = QVBoxLayout(self)
        intro = QLabel("Runs started from the launch wizard on this computer, newest first. Pick one to open its progress window.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.list = QListWidget()
        self.list.setAccessibleName("Recent runs")
        for rec in runs:
            from datetime import datetime
            when = datetime.fromtimestamp(float(rec.get("launched") or 0)).strftime("%Y-%m-%d %H:%M")
            item = QListWidgetItem("%s    %s    %s    [%s]" % (rec.get("name") or "?", rec.get("workflow") or "", when, _state_word(rec)))
            item.setToolTip(str(rec.get("state_dir") or ""))
            self.list.addItem(item)
        if runs:
            self.list.setCurrentRow(0)
        self.list.itemDoubleClicked.connect(lambda _i: self.accept())
        lay.addWidget(self.list, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        self.open_button = QPushButton("Open")
        self.open_button.setEnabled(bool(runs))
        cancel = QPushButton("Cancel")
        self.open_button.clicked.connect(lambda _c=False: self.accept())
        cancel.clicked.connect(lambda _c=False: self.reject())
        row.addWidget(self.open_button)
        row.addWidget(cancel)
        lay.addLayout(row)

    def chosen(self) -> Optional[Dict[str, Any]]:
        row = self.list.currentRow()
        return self.runs[row] if 0 <= row < len(self.runs) else None


class MonitorWindow(QWidget):
    """Progress window for one background run."""

    def __init__(self, ref: "monitor.RunRef", parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.ref = ref
        self.setObjectName("runMonitor")
        self.setWindowTitle("Fillet run monitor: %s" % (ref.name or "run"))
        self.resize(820, 520)
        lay = QVBoxLayout(self)
        self.title = QLabel("%s  (%s)" % (ref.name or "Run", ref.workflow))
        self.title.setTextFormat(Qt.TextFormat.PlainText)
        self.title.setAccessibleName("Run")
        lay.addWidget(self.title)
        self.where = QLabel(ref.log or ref.state_dir)
        self.where.setTextFormat(Qt.TextFormat.PlainText)
        self.where.setProperty("role", "dim")
        self.where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.where)
        self.console = RunConsole()
        lay.addWidget(self.console, 1)
        self.note = QLabel("This window only watches the run. Closing it does not stop the run; Stop does, after asking.")
        self.note.setProperty("role", "dim")
        self.note.setWordWrap(True)
        lay.addWidget(self.note)
        row = QHBoxLayout()
        row.addStretch(1)
        self.close_button = QPushButton("Close")
        self.close_button.setToolTip("Close this window. The run keeps going.")
        self.close_button.clicked.connect(lambda _c=False: self.close())
        row.addWidget(self.close_button)
        lay.addLayout(row)
        self.start()

    def start(self) -> None:
        ref = self.ref
        self.console.set_step_count(ref.steps)
        self.console.clear()
        self.console.set_note({"prepare-databases": LaunchPage.PREPARE_STOP_NOTE, "prepare-site": LaunchPage.SITE_STOP_NOTE}.get(
            ref.workflow, self.console.note.text()))
        self.console.set_stop_text({"prepare-databases": LaunchPage.PREPARE_STOP_TEXT, "prepare-site": LaunchPage.SITE_STOP_TEXT}.get(
            ref.workflow, ""))
        self.console.attach_run(state_dir=ref.state_dir, script=ref.script, mode=ref.mode, log_path=ref.log, outdir=ref.outdir,
                                monitor=True)

    def closeEvent(self, event: Any) -> None:  # noqa: N802
        self.console.shutdown()               # stops the timers only; the run is never signalled by closing
        super().closeEvent(event)


def choose_run(parent: Optional[QWidget] = None) -> Optional["monitor.RunRef"]:
    runs = monitor.list_runs()
    if not runs:
        QMessageBox.information(parent, "No runs recorded", "No run started from the launch wizard has been recorded on this "
                                "computer yet. Give the state folder, launch script or output folder of a run:\n"
                                "fillet wizard --monitor PATH")
        return None
    picker = RunPicker(runs, parent)
    if picker.exec() != QDialog.DialogCode.Accepted:
        return None
    rec = picker.chosen()
    return monitor._ref_from_record(rec) if rec else None


def monitor_main(path: Optional[str] = None) -> int:
    """Open the monitor for PATH (or a chosen recent run). Returns a process exit code."""
    owns_app = QApplication.instance() is None
    app = QApplication.instance() or QApplication(sys.argv[:1])
    try:
        from . import style
        from fillet.gui.main_window import apply_theme
        apply_theme(style.current_theme_name())
    except Exception:       # noqa: BLE001
        pass
    ref: Optional["monitor.RunRef"]
    if path:
        ref, why = monitor.resolve_target(path)
        if ref is None:
            print(why, file=sys.stderr)
            return 2
    else:
        ref = choose_run()
        if ref is None:
            return 1
    window = MonitorWindow(ref)
    window.show()
    delay = os.environ.get("FILLET_WIZARD_AUTOCLOSE_MS", "").strip()
    if delay.isdigit() and int(delay) > 0:
        from qtpy.QtCore import QTimer
        QTimer.singleShot(int(delay), window.close)
    if owns_app:
        app.exec()
    return 0
