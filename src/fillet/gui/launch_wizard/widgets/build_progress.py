"""The 'Building the plausibility table' screen.

``BuildController`` owns one build: it starts the detached process (see :mod:`fillet.wizard.buildrun`), follows the log
with a timer, folds the lines into a :class:`fillet.wizard.buildprogress.BuildProgress` and, when a regional table
finished cleanly, registers it. It lives on the page that started it, so the screen can be closed (the build goes on in
the background) and opened again. ``BuildProgressDialog`` is a non-modal window showing the controller: a confirmation
page, the progress page, and a result, failure or stopped page.
"""
from __future__ import annotations

import os
import time
from typing import Any, Callable, List, Optional

from qtpy.QtCore import QObject, Qt, QTimer, Signal
from qtpy.QtWidgets import (QAbstractItemView, QDialog, QHBoxLayout, QHeaderView, QLabel, QMessageBox, QPlainTextEdit, QProgressBar,
                            QPushButton, QStackedWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from fillet.wizard import buildprogress as bp
from fillet.wizard import buildrun, monitor, pagecore

from ..style import SPACE_M, SPACE_S, SPACE_XS, set_property, style_table
from .control_tips import apply_control_tips

POLL_MS = 200
PAGE_CONFIRM, PAGE_PROGRESS, PAGE_RESULT, PAGE_FAILED = range(4)
NETWORK_NOTE = ("Waiting for GBIF is normal and can take a minute for a busy area. A query that gets no answer stops after "
                "five minutes and is reported below; the table is still built from the other records.")
STATUS_TEXT = {"running": "running ...", "done": "done", "cached": "from the cache", "failed": "no answer", "note": "note"}


class BuildController(QObject):
    """One build: process, log follower, progress model and result hook."""

    updated = Signal()
    finished = Signal(int)

    def __init__(self, spec: bp.BuildSpec, parent: Optional[QObject] = None, poll_ms: int = POLL_MS) -> None:
        super().__init__(parent)
        self.spec = spec
        self.model = bp.BuildProgress(kind=spec.kind)
        self.tail = buildrun.LogTail(spec.log_path)
        self.raw_lines: List[str] = []
        self.pid = 0
        self.running = False
        self.background = False
        self.user_stopped = False
        self.start_error = ""
        self.registration: Optional[tuple] = None
        self.stop_asked_at: Optional[float] = None
        self._timer = QTimer(self)
        self._timer.setInterval(poll_ms)
        self._timer.timeout.connect(self.poll)

    # ------------------------------------------------------------------ run

    def start(self) -> bool:
        if self.running:
            return False
        self.model = bp.BuildProgress(kind=self.spec.kind)
        self.raw_lines = []
        self.tail.reset()
        self.user_stopped = False
        self.registration = None
        self.start_error = ""
        self.stop_asked_at = None
        try:
            self.pid = buildrun.start(self.spec)
        except OSError as exc:
            self.start_error = "The build could not be started: %s" % exc
            self.model.error_text = self.start_error
            self.model.finish(127)
            self.updated.emit()
            return False
        self.running = True
        buildrun.record_for_monitor(self.spec)               # a build that outlives its window stays listed in the monitor
        self.model.start()
        self._timer.start()
        self.updated.emit()
        return True

    def poll(self) -> None:
        """Read the new log lines and the exit state (called by the timer; tests call it directly)."""
        for line in self.tail.read_new():
            self._take(line)
        state, code, _pid = buildrun.exit_state(self.spec)
        if self.running and state in ("finished", "stopped", "failed", "lost"):
            for line in self.tail.read_new() + self.tail.flush():
                self._take(line)
            self._end(code if code is not None else 1, lost=(state == "lost"))
            return
        self.updated.emit()

    def _take(self, line: str) -> None:
        if not line.strip():
            return
        if bp.PROGRESS_PREFIX not in line:                  # the screen shows the structured events itself
            self.raw_lines.append(line)
            if len(self.raw_lines) > 2000:
                del self.raw_lines[:500]
        self.model.feed_line(line)

    def _end(self, code: int, lost: bool = False) -> None:
        self._timer.stop()
        self.running = False
        self.model.user_stopped = self.user_stopped
        if lost and not self.model.error_text:
            self.model.error_text = "The build process disappeared without reporting an exit code."
        self.model.finish(code)
        if self.model.succeeded and self.spec.kind == "regional" and self.spec.table and self.spec.registry_id:
            try:
                self.registration = pagecore.register_site_table(self.spec.table, self.spec.registry_id,
                                                                 self.spec.registry_note)
            except Exception as exc:                       # noqa: BLE001 - registering is a convenience only
                self.registration = (0, None, str(exc))
        self.updated.emit()
        self.finished.emit(code)

    # ------------------------------------------------------------------ stop and background

    def stop(self, force: bool = False) -> bool:
        """Ask the build to stop (the process group gets SIGINT; *force* sends SIGTERM)."""
        if not self.running:
            return False
        import signal
        self.user_stopped = True
        self.stop_asked_at = time.time()
        result = buildrun.stop(self.spec, signal.SIGTERM if force else signal.SIGINT)
        return bool(result.ok)

    def hand_over(self) -> bool:
        """Let the build go on without a screen: remember it for ``fillet wizard --monitor`` and keep following it."""
        if not self.running:
            return False
        self.background = True
        buildrun.record_for_monitor(self.spec)
        return True

    # ------------------------------------------------------------------ result

    def result_table(self) -> str:
        res = self.model.result
        return (res.output if res is not None and res.output else self.spec.table) or ""

    def shutdown(self) -> None:
        self._timer.stop()


def _label(text: str = "", *, dim: bool = False, name: str = "") -> QLabel:
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setTextFormat(Qt.TextFormat.PlainText)
    if dim:
        lab.setProperty("role", "dim")
    if name:
        lab.setAccessibleName(name)
    return lab


class BuildProgressDialog(QDialog):
    """Non-modal progress window for one :class:`BuildController`."""

    PAGE_KEY = "build"
    viewRequested = Signal(str)
    tableUsed = Signal(str)

    def __init__(self, controller: BuildController, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.controller = controller
        self.spec = controller.spec
        self.setModal(False)
        self.setWindowTitle(self.spec.title)
        self.resize(860, 720)
        self.stages_ui: dict = {}
        lay = QVBoxLayout(self)
        lay.setSpacing(SPACE_M)
        self.title_label = _label(self.spec.title, name="Build title")
        self.title_label.setProperty("role", "title")
        lay.addWidget(self.title_label)
        self.header_label = _label("\n".join(self.spec.header_lines), dim=True, name="Build description")
        lay.addWidget(self.header_label)
        self.stack = QStackedWidget()
        lay.addWidget(self.stack, 1)
        self.stack.addWidget(self._build_confirm())
        self.stack.addWidget(self._build_progress())
        self.stack.addWidget(self._build_result())
        self.stack.addWidget(self._build_failed())
        controller.updated.connect(self.refresh)
        apply_control_tips(self)
        self.refresh()

    # ------------------------------------------------------------------ pages

    def _row(self, *buttons: QPushButton) -> QHBoxLayout:
        row = QHBoxLayout()
        row.addStretch(1)
        for b in buttons:
            b.setAutoDefault(False)
            row.addWidget(b)
        return row

    def _build_confirm(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.addWidget(_label("Nothing has been fetched yet. Pressing Start building will:", name="Confirmation heading"))
        self.confirm_label = _label("\n".join("- " + t for t in self.spec.confirm_lines), name="What will be queried")
        lay.addWidget(self.confirm_label)
        lay.addStretch(1)
        self.start_button = QPushButton("Start building")
        set_property(self.start_button, "primary", True)
        self.cancel_button = QPushButton("Cancel")
        self.start_button.clicked.connect(lambda _c=False: self.start_build())
        self.cancel_button.clicked.connect(lambda _c=False: self.close())
        lay.addLayout(self._row(self.cancel_button, self.start_button))
        return page

    def _build_progress(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setSpacing(SPACE_S)
        self.overall_bar = QProgressBar()
        self.overall_bar.setRange(0, 1000)
        self.overall_bar.setAccessibleName("Overall progress")
        lay.addWidget(self.overall_bar)
        self.timing_label = _label("", name="Elapsed and remaining time")
        lay.addWidget(self.timing_label)
        self.site_label = _label("", name="Current site")
        lay.addWidget(self.site_label)
        for key, label, _w in bp.STAGES:
            row = QHBoxLayout()
            name = _label(label)
            name.setMinimumWidth(190)
            bar = QProgressBar()
            bar.setRange(0, 100)
            bar.setTextVisible(False)
            bar.setFixedHeight(10)
            state = _label("", dim=True)
            state.setMinimumWidth(130)
            row.addWidget(name)
            row.addWidget(bar, 1)
            row.addWidget(state)
            lay.addLayout(row)
            self.stages_ui[key] = (name, bar, state)
        self.now_label = _label("", name="Now pulling")
        set_property(self.now_label, "role", "accent")
        lay.addWidget(self.now_label)
        self.counters_label = _label("", name="Counters")
        lay.addWidget(self.counters_label)
        self.activity = QTableWidget(0, 6)
        self.activity.setHorizontalHeaderLabels(["Taxon or group", "Source", "Area", "Records", "Status", "Seconds"])
        self.activity.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.activity.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.activity.verticalHeader().setVisible(False)
        self.activity.setAccessibleName("Activity")
        style_table(self.activity)
        self.activity.setMinimumHeight(170)
        hh = self.activity.horizontalHeader()
        hh.setStretchLastSection(False)
        for col in (1, 2, 3, 5):
            hh.setSectionResizeMode(col, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        hh.setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)
        lay.addWidget(self.activity, 1)
        self.network_label = _label(NETWORK_NOTE, dim=True, name="Network note")
        lay.addWidget(self.network_label)
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(500)
        self.log_view.setFixedHeight(90)
        self.log_view.setAccessibleName("Build log")
        self.log_view.setVisible(False)
        lay.addWidget(self.log_view)
        self.log_toggle = QPushButton("Show the log")
        self.log_toggle.clicked.connect(lambda _c=False: self._toggle_log())
        self.stop_button = QPushButton("Stop")
        self.stop_button.clicked.connect(lambda _c=False: self.ask_stop())
        self.background_button = QPushButton("Run in background")
        self.background_button.clicked.connect(lambda _c=False: self.run_in_background())
        lay.addLayout(self._row(self.log_toggle, self.background_button, self.stop_button))
        return page

    def _build_result(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        self.result_title = _label("", name="Result")
        self.result_title.setProperty("role", "title")
        lay.addWidget(self.result_title)
        self.result_label = _label("", name="Result details")
        self.result_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.result_label)
        self.registered_label = _label("", dim=True, name="Registration")
        lay.addWidget(self.registered_label)
        lay.addStretch(1)
        self.view_button = QPushButton("View / edit table...")
        self.use_button = QPushButton("Use this table in my run")
        set_property(self.use_button, "primary", True)
        self.done_button = QPushButton("Close")
        self.view_button.clicked.connect(lambda _c=False: self.view_table())
        self.use_button.clicked.connect(lambda _c=False: self.use_table())
        self.done_button.clicked.connect(lambda _c=False: self.close())
        lay.addLayout(self._row(self.view_button, self.use_button, self.done_button))
        return page

    def _build_failed(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        self.failed_title = _label("", name="Problem")
        self.failed_title.setProperty("role", "title")
        lay.addWidget(self.failed_title)
        self.failed_label = _label("", name="Problem details")
        self.failed_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.failed_label)
        self.failed_log = QPlainTextEdit()
        self.failed_log.setReadOnly(True)
        self.failed_log.setAccessibleName("Last log lines")
        lay.addWidget(self.failed_log, 1)
        self.retry_button = QPushButton("Retry")
        set_property(self.retry_button, "primary", True)
        self.failed_close = QPushButton("Close")
        self.retry_button.clicked.connect(lambda _c=False: self.start_build())
        self.failed_close.clicked.connect(lambda _c=False: self.close())
        lay.addLayout(self._row(self.failed_close, self.retry_button))
        return page

    # ------------------------------------------------------------------ actions

    def confirm_stop(self) -> bool:
        """Ask before stopping (replaced in tests)."""
        return QMessageBox.question(self, "Stop the build", self.spec.stop_text) == QMessageBox.StandardButton.Yes

    def start_build(self) -> bool:
        ok = self.controller.start()
        self.refresh()
        return ok

    def ask_stop(self) -> bool:
        c = self.controller
        if not c.running:
            return False
        if c.stop_asked_at is not None:                     # a second press: the firmer stop
            return c.stop(force=True)
        if not self.confirm_stop():
            return False
        ok = c.stop()
        self.refresh()
        return ok

    def run_in_background(self) -> bool:
        ok = self.controller.hand_over()
        if ok:
            self.hide()
        return ok

    def view_table(self) -> None:
        path = self.controller.result_table()
        if path:
            self.viewRequested.emit(path)

    def use_table(self) -> bool:
        path = self.controller.result_table()
        if not path:
            return False
        self.tableUsed.emit(path)
        cb = self.spec.use_table
        if cb is not None:
            cb(path)
        self.use_button.setEnabled(False)
        self.use_button.setText("Table in use")
        return True

    def _toggle_log(self) -> None:
        show = not self.log_view.isVisible()
        self.log_view.setVisible(show)
        self.log_toggle.setText("Hide the log" if show else "Show the log")

    def closeEvent(self, event: Any) -> None:  # noqa: N802
        if self.controller.running and not self.controller.background:
            self.controller.hand_over()                      # closing a running build never stops it
        super().closeEvent(event)

    # ------------------------------------------------------------------ refresh

    def current_page(self) -> int:
        return self.stack.currentIndex()

    def refresh(self) -> None:
        c, m = self.controller, self.controller.model
        if not c.running and not m.finished and m.started_at is None:
            self.stack.setCurrentIndex(PAGE_CONFIRM)
            return
        if c.running:
            self.stack.setCurrentIndex(PAGE_PROGRESS)
            self._refresh_progress()
            return
        if m.succeeded:
            self._refresh_result()
            self.stack.setCurrentIndex(PAGE_RESULT)
        else:
            self._refresh_failed()
            self.stack.setCurrentIndex(PAGE_FAILED)

    def _refresh_progress(self) -> None:
        c, m = self.controller, self.controller.model
        frac = m.fraction()
        self.overall_bar.setRange(0, 1000 if frac is not None else 0)
        if frac is not None:
            self.overall_bar.setValue(int(round(frac * 1000)))
        self.overall_bar.setFormat("%.0f%%" % ((frac or 0.0) * 100))
        elapsed = m.elapsed()
        self.timing_label.setText("Elapsed %s     Remaining: %s" % (monitor.format_duration(elapsed), m.eta_text()))
        if m.kind == "samples":
            self.site_label.setText("Site %d of %d: %s" % (min(m.sample_done + 1, m.sample_total), m.sample_total,
                                                           m.sample_label))
        self.site_label.setVisible(m.kind == "samples")
        for st in m.stages:
            name, bar, state = self.stages_ui[st.key]
            bar.setValue(int(round(st.fraction * 100)))
            if st.state == "skipped":
                text = "not used"
            elif st.key == "gbif" and st.total:
                text = "%d of %d queries" % (st.done, st.total)
            else:
                text = {"pending": "waiting", "active": "working ...", "done": "done"}.get(st.state, st.state)
            state.setText(text)
        self.now_label.setText("Now: %s" % m.now_text if m.now_text else "Starting ...")
        self.counters_label.setText(m.counters_text())
        self._fill_activity(m)
        self.log_view.setPlainText("\n".join(c.raw_lines[-200:]))
        self.stop_button.setText("Force stop" if c.stop_asked_at is not None else "Stop")
        self.background_button.setEnabled(not c.background)

    def _fill_activity(self, m: "bp.BuildProgress") -> None:
        rows = list(m.activity)
        table = self.activity
        if table.rowCount() != len(rows):
            table.setRowCount(len(rows))
        for r, a in enumerate(rows):
            records = "" if a.records is None else format(a.records, ",")
            secs = "" if a.seconds is None else "%.1f" % a.seconds
            status = STATUS_TEXT.get(a.status, a.status) + ((": " + a.note) if a.note else "")
            for col, text in enumerate((a.taxon, a.source, a.area, records, status, secs)):
                item = table.item(r, col)
                if item is None:
                    item = QTableWidgetItem()
                    table.setItem(r, col, item)
                if item.text() != text:
                    item.setText(text)
        if rows:
            table.scrollToBottom()

    def _refresh_result(self) -> None:
        c, m = self.controller, self.controller.model
        self.result_title.setText("The table is ready" if m.kind == "regional" else "The tables are ready")
        self.result_label.setText("\n".join(m.summary_lines()) + "\nTook %s." % monitor.format_duration(m.elapsed()))
        reg = c.registration
        if reg is None:
            self.registered_label.setText("")
        elif reg[1]:
            self.registered_label.setText("Registered as %s." % reg[1])
        else:
            self.registered_label.setText("It was not registered (%s)." % (reg[2] or "unknown reason"))
        regional = m.kind == "regional"
        self.view_button.setVisible(regional)
        self.use_button.setVisible(regional and self.spec.use_table is not None)
        if regional and not self.use_button.isEnabled() and self.use_button.text() != "Table in use":
            self.use_button.setEnabled(True)

    def _refresh_failed(self) -> None:
        c, m = self.controller, self.controller.model
        if m.stopped or c.user_stopped:
            self.failed_title.setText("The build was stopped")
            text = ("Nothing was registered. Records already fetched stay in the cache, so building again continues from "
                    "them.")
        else:
            self.failed_title.setText("The build did not finish")
            text = m.error_text or "The build ended with an error."
            if m.kind == "samples" and m.sample_failed:
                text = "\n".join(m.summary_lines())
        self.failed_label.setText(text + "\nLog file: %s" % self.spec.log_path)
        self.failed_log.setPlainText("\n".join(c.raw_lines[-40:]))
