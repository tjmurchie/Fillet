"""``RunConsole``: the log pane, stage label and progress bar of a run started from the Save-and-launch page, with Stop.

Two kinds of run are shown:

* **in this window**: the console starts the launch script itself (``start_inwindow``), reads its output on a plain
  Python thread, and owns the child process, which runs in its own process group. Stop sends SIGINT to that group
  (Fillet's ``--resume`` makes a restart safe); if the run is still going after 30 seconds the Stop button offers
  SIGTERM, which needs a second confirmation.
* **in the background** (screen, nohup, a terminal window): the console follows the log file the launch script writes
  (``attach_run``). Stop reads the pid file the script wrote and signals the process only after
  ``/proc/<pid>/cmdline`` has been checked against the expected script; anything else is refused.

Only processes started by this console, or recorded by a script this window started, are ever signalled.
"""
from __future__ import annotations

import os
import re
import signal
import time
from typing import Any, Callable, List, Optional, Sequence

from qtpy.QtCore import QObject, Qt, QTimer, QUrl, Signal
from qtpy.QtGui import QDesktopServices, QFontDatabase, QTextCursor
from qtpy.QtWidgets import (QHBoxLayout, QLabel, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QVBoxLayout,
                            QWidget)

from fillet.wizard import runctl

from ..style import SPACE_S

_BAR_LINE = re.compile(r"^\s*\[[█▓▒░#=>\- ]{3,}\]")
ATTACH_GRACE_S = 120                   # how long a background run may take to record its process id
LOG_BLOCKS = 5000
MONITOR_TAIL_BYTES = 200 * 1024        # how much of the end of the log a monitor window shows when it opens
PRIME_BYTES = 64 * 1024 * 1024         # how far back the earlier log is scanned for progress
READ_CHUNK_BYTES = 4 * 1024 * 1024     # one poll reads at most this much (a catch-up on a big log continues on the next poll)
POLL_MS = 1000


class _Bridge(QObject):
    """Reader thread -> GUI thread (queued): text chunks and the end of the stream."""

    chunk = Signal(str)
    ended = Signal(int)


def _default_confirm(parent: QWidget, title: str, text: str) -> bool:
    B = QMessageBox.StandardButton
    return QMessageBox.question(parent, title, text, B.Yes | B.No, B.No) == B.Yes


class RunConsole(QWidget):
    """See the module docstring."""

    started = Signal()
    finished = Signal(int)
    progress_changed = Signal(str, float)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("runConsole")
        self.escalate_after_s: float = runctl.STOP_ESCALATE_S
        self.confirm: Callable[[QWidget, str, str], bool] = _default_confirm
        self.results_handler: Optional[Callable[[str], None]] = None
        self._step_count: Optional[int] = None
        self.progress = runctl.RunProgress()
        self.exit_code: Optional[int] = None
        self.log_path = ""
        self.outdir = ""
        self.signals_sent: List[int] = []
        self._proc: Any = None
        self._thread: Any = None
        self._stop_asked_at: Optional[float] = None
        self._transient = False
        self._last_was_bar = False
        self._buffer = ""
        self._attached: Optional[dict] = None
        self._offset = 0
        self._results: List[str] = []
        self._mode = "idle"            # idle | inwindow | attached | finished

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(SPACE_S)

        head = QHBoxLayout()
        self.stage_label = QLabel("No run started in this window.")
        self.stage_label.setTextFormat(Qt.TextFormat.PlainText)
        self.stage_label.setAccessibleName("Stage")
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setValue(0)
        self.bar.setTextVisible(False)          # the percent is a label beside the bar: always legible on any theme
        self.bar.setFixedWidth(180)
        self.bar.setAccessibleName("Run progress")
        self.percent_label = QLabel("")
        self.percent_label.setMinimumWidth(40)
        self.percent_label.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.percent_label.setAccessibleName("Run progress percent")
        head.addWidget(self.stage_label, 1)
        head.addWidget(self.bar)
        head.addWidget(self.percent_label)
        outer.addLayout(head)

        self.clock_label = QLabel("")
        self.clock_label.setTextFormat(Qt.TextFormat.PlainText)
        self.clock_label.setAccessibleName("Elapsed time and estimate")
        self.clock_label.setToolTip("Elapsed: time since the run started. ETA: the time left if the rest goes at the pace so far; "
                                    "it is shown only when the run reports how far along it is, and it is an estimate only.")
        self.clock_label.setVisible(False)
        outer.addWidget(self.clock_label)

        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(LOG_BLOCKS)
        self.log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.log.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.log.setMinimumHeight(140)
        self.log.setAccessibleName("Run log")
        outer.addWidget(self.log, 1)

        buttons = QHBoxLayout()
        self.stop_button = QPushButton("Stop")
        self.stop_button.setAutoDefault(False)
        self.stop_button.setEnabled(False)
        self.stop_button.setToolTip("Stop the run now. Press again after 30 seconds if it is still going (firmer stop). "
                                    "Finished stages are kept, so starting the same run again resumes it when resume is on.")
        self.stop_button.clicked.connect(lambda _checked=False: self.stop())
        self.log_button = QPushButton("Open log folder")
        self.log_button.setAutoDefault(False)
        self.log_button.setEnabled(False)
        self.log_button.clicked.connect(lambda _checked=False: self.open_log_folder())
        self.results_button = QPushButton("Open results in Fillet")
        self.results_button.setAutoDefault(False)
        self.results_button.setVisible(False)
        self.results_button.clicked.connect(lambda _checked=False: self.open_results())
        self.outdir_button = QPushButton("Open results folder")
        self.outdir_button.setAutoDefault(False)
        self.outdir_button.setEnabled(False)
        self.outdir_button.setToolTip("Open the run's output folder in the file manager")
        self.outdir_button.clicked.connect(lambda _checked=False: self.open_outdir())
        self.note = QLabel("Stop ends the run at once; finished stages are kept. If it is still going after 30 seconds, "
                           "Stop offers a firmer stop.")
        self.note.setProperty("role", "dim")
        self.note.setWordWrap(True)
        self.note.setTextFormat(Qt.TextFormat.PlainText)
        buttons.addWidget(self.note, 1)
        buttons.addWidget(self.stop_button)
        buttons.addWidget(self.log_button)
        buttons.addWidget(self.outdir_button)
        buttons.addWidget(self.results_button)
        outer.addLayout(buttons)

        self._bridge = _Bridge(self)
        self._bridge.chunk.connect(self._on_chunk, Qt.ConnectionType.QueuedConnection)
        self._bridge.ended.connect(self._on_ended, Qt.ConnectionType.QueuedConnection)
        self._poll = QTimer(self)
        self._poll.setInterval(POLL_MS)
        self._poll.timeout.connect(self._poll_attached)
        self._clock = QTimer(self)
        self._clock.setInterval(1000)
        self._clock.timeout.connect(self.update_clock)
        self._t_start: Optional[float] = None
        self._t_end: Optional[float] = None
        self._start_from_file = False
        self._inode: Optional[int] = None

    # ------------------------------------------------------------------ elapsed time and estimate

    def step_count(self) -> Optional[int]:
        return self._step_count

    def _begin_clock(self, started: Optional[float] = None, from_file: bool = False) -> None:
        self._t_start = time.time() if started is None else started
        self._t_end = None
        self._start_from_file = from_file
        self.clock_label.setVisible(True)
        self._clock.start()
        self.update_clock()

    def _end_clock(self, finished: Optional[float] = None) -> None:
        self._clock.stop()
        self._t_end = time.time() if finished is None else finished
        self.update_clock()

    def clock_text(self, now: Optional[float] = None) -> str:
        """'Elapsed 01:02:03   ETA about 3 h ...   3 of 12 libraries done' (while going) or 'Took 01:02:03'."""
        if self._t_start is None:
            return ""
        from fillet.wizard import monitor
        now = time.time() if now is None else now
        if self._t_end is not None:
            parts = ["Took %s" % monitor.format_duration(self._t_end - self._t_start)]
        else:
            elapsed = max(0.0, now - self._t_start)
            parts = ["Elapsed %s" % monitor.format_duration(elapsed),
                     monitor.eta_text(elapsed, self.progress.fraction, self.progress.log_eta_s)]
        count = self.progress.count_text()
        if count:
            parts.append(count)
        return "   ".join(parts)

    def update_clock(self) -> None:
        if self._attached is not None and not self._start_from_file and self._t_end is None:
            from fillet.wizard import monitor
            stamp = monitor.read_stamp(os.path.join(self._attached["state_dir"], "started"))
            if stamp is not None and stamp >= self._attached["t0"] - 5:
                self._t_start, self._start_from_file = stamp, True
        self.clock_label.setText(self.clock_text())

    # ------------------------------------------------------------------ state

    def is_running(self) -> bool:
        """True while a run started from this console is going (in this window or in the background)."""
        if self._mode == "inwindow":
            return self._proc is not None and self._proc.poll() is None
        if self._mode == "attached":
            return self._attached is not None and not self._attached.get("done", False)
        return False

    def mode(self) -> str:
        return self._mode

    def clear(self) -> None:
        self.log.clear()
        self._transient = False
        self._last_was_bar = False
        self._buffer = ""
        self.progress = runctl.RunProgress(prepare_steps=self._step_count)
        self.bar.setRange(0, 1000)
        self.bar.setValue(0)
        self.percent_label.setText("")
        self.exit_code = None
        self.signals_sent = []
        self._results = []
        self.results_button.setVisible(False)
        self._clock.stop()
        self._t_start = self._t_end = None
        self.clock_label.setText("")
        self.clock_label.setVisible(False)

    def set_step_count(self, count: Optional[int]) -> None:
        """Tell the console how many steps the prepare script has, so its bar can advance by finished steps.

        ``None`` (the default) keeps the bar indeterminate while a prepare script runs. Applies from the next ``clear()``."""
        self._step_count = int(count) if count else None
        self.progress.prepare_steps = self._step_count

    def set_note(self, text: str) -> None:
        self.note.setText(text)

    DEFAULT_STOP_TEXT = ("Fillet stops now. Finished stages and alignment chunks are kept and reused when you "
                         "start the same run again (if resume is on). Work in the current step is lost. Stop now?")

    def set_stop_text(self, text: str = "") -> None:
        """The wording of the first Stop confirmation (empty: the text for a classification run)."""
        self._stop_text = text or self.DEFAULT_STOP_TEXT

    def _set_bar(self, value: int) -> None:
        """Set the bar (0..1000) and the percent text beside it."""
        self.bar.setRange(0, 1000)
        value = max(0, min(1000, int(value)))
        self.bar.setValue(value)
        self.percent_label.setText("%d%%" % int(round(value / 10.0)))

    def _set_idle_ui(self, running: bool) -> None:
        self.stop_button.setEnabled(running)
        self.stop_button.setText("Stop")
        if not running:
            self.bar.setRange(0, 1000)              # leave the busy state when the run ends
        self.log_button.setEnabled(bool(self.log_path))
        self.outdir_button.setEnabled(bool(self.outdir) and os.path.isdir(self.outdir))

    # ------------------------------------------------------------------ in this window

    def start_inwindow(self, argv: Sequence[str], *, cwd: Optional[str] = None, env: Optional[dict] = None,
                       log_path: str = "", outdir: str = "", label: str = "") -> bool:
        """Start *argv* as the run shown in this console. Returns False (and starts nothing) while a run is going."""
        if self.is_running():
            return False
        self.clear()
        self.log_path, self.outdir = log_path, outdir
        try:
            import subprocess
            proc = runctl.popen(list(argv), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                cwd=cwd, env=env, start_new_session=True, bufsize=0)
        except OSError as exc:
            self.stage_label.setText("Could not start: %s" % exc)
            self._mode = "idle"
            return False
        self._proc = proc
        self._mode = "inwindow"
        self._stop_asked_at = None
        self.stage_label.setText(label or "Starting ...")
        self._set_idle_ui(True)
        self._start_reader(proc)
        self._begin_clock()
        self.started.emit()
        return True

    def _start_reader(self, proc: Any) -> None:
        import threading
        bridge = self._bridge

        def read() -> None:
            stream = proc.stdout
            gone = False
            try:
                while True:
                    data = os.read(stream.fileno(), 4096)
                    if not data:
                        break
                    if not gone:
                        try:
                            bridge.chunk.emit(data.decode("utf-8", "replace"))
                        except RuntimeError:
                            gone = True     # the console was deleted: keep draining so the child never blocks, then reap it
            except (OSError, ValueError):
                pass
            code = proc.wait()
            try:
                bridge.ended.emit(int(code))
            except RuntimeError:
                pass                    # the console is gone

        self._thread = threading.Thread(target=read, name="fillet-run-reader", daemon=True)
        self._thread.start()

    def _on_chunk(self, text: str) -> None:
        self._buffer += text
        while True:
            cut = min([i for i in (self._buffer.find("\n"), self._buffer.find("\r")) if i >= 0], default=-1)
            if cut < 0:
                break
            piece, sep = self._buffer[:cut], self._buffer[cut]
            self._buffer = self._buffer[cut + 1:]
            if sep == "\r" and self._buffer.startswith("\n"):
                self._buffer = self._buffer[1:]
                sep = "\n"
            self.feed_line(piece, transient=(sep == "\r"))

    def _on_ended(self, code: int) -> None:
        if self._buffer:
            self.feed_line(self._buffer)
            self._buffer = ""
        self.exit_code = code
        self._mode = "finished"
        self._stop_asked_at = None
        self._set_idle_ui(False)
        self.note.setText("")
        text = "Finished (exit code %d)." % code if code == 0 else "Stopped or failed (exit code %d)." % code
        self.stage_label.setText("%s %s" % (text, self.progress.label) if self.progress.label else text)
        if code == 0:
            self._set_bar(1000)
        self._end_clock()
        self._after_end()
        self.finished.emit(code)

    # ------------------------------------------------------------------ log pane and progress

    def feed_line(self, text: str, transient: bool = False) -> None:
        """Show one line (a carriage-return update replaces the previous one) and fold it into the stage label and bar."""
        cursor = self.log.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        is_bar = bool(_BAR_LINE.match(text))
        replace = self._transient or (is_bar and self._last_was_bar)      # progress-bar updates share one line
        self._last_was_bar = is_bar
        if replace:
            cursor.movePosition(QTextCursor.MoveOperation.StartOfBlock, QTextCursor.MoveMode.KeepAnchor)
            cursor.removeSelectedText()
        elif self.log.document().characterCount() > 1:
            cursor.insertBlock()
        cursor.insertText(text)
        self._transient = transient
        self.log.moveCursor(QTextCursor.MoveOperation.End)
        self.log.horizontalScrollBar().setValue(0)
        event = self.progress.feed(text)
        if event is not None:
            if self.progress.label:
                self.stage_label.setText(self.progress.label)
            if self.progress.fraction is not None:
                self._set_bar(int(round(self.progress.fraction * 1000)))
            elif self.progress.indeterminate:
                self.bar.setRange(0, 0)               # busy bar: a step is running and no total is known
                self.percent_label.setText("")
            self.progress_changed.emit(self.progress.label, float(self.progress.fraction or 0.0))

    def log_text(self) -> str:
        return self.log.toPlainText()

    # ------------------------------------------------------------------ background runs

    def attach_run(self, *, state_dir: str, script: str, mode: str, log_path: str, outdir: str, monitor: bool = False) -> None:
        """Follow a run that the launch script started in the background (screen, nohup or a terminal window).

        The log pane is not cleared here: the caller may already have shown the launch script's own output.

        With *monitor* the run may have started long ago (or be finished): its status files count whatever their age, the
        end of the log is shown (``MONITOR_TAIL_BYTES``) and the earlier part only feeds the progress bar and the estimate."""
        self.log_path, self.outdir = log_path, outdir
        try:
            size = os.path.getsize(log_path)
            self._inode = os.stat(log_path).st_ino
        except OSError:
            size, self._inode = 0, None
        self._offset = size
        now = time.time()
        self._attached = {"state_dir": state_dir, "script": os.path.abspath(script) if script else "", "mode": mode,
                          "t0": 0.0 if monitor else now, "t_open": now, "done": False, "pid": None, "starttime": None,
                          "monitor": monitor}
        self._mode = "attached"
        self._stop_asked_at = None
        if monitor:
            self._offset = max(0, size - MONITOR_TAIL_BYTES)
            self._prime_progress(self._offset)
            if self._offset:
                self.feed_line("... earlier output not shown; the whole log is in %s" % log_path)
            self.stage_label.setText(self.progress.label or "Following %s" % os.path.basename(log_path))
            if self.progress.fraction is not None:
                self._set_bar(int(round(self.progress.fraction * 1000)))
        else:
            self.stage_label.setText("Started in the background; following %s" % os.path.basename(log_path))
        self._set_idle_ui(True)
        self._poll.start()
        stamp = None
        if monitor:
            from fillet.wizard import monitor as _mon
            stamp = _mon.read_stamp(os.path.join(state_dir, "started")) if state_dir else None
        self._begin_clock(stamp, from_file=stamp is not None)
        self.started.emit()
        if monitor:
            self._poll_attached()                  # a finished run shows its end state at once

    def _prime_progress(self, upto: int) -> None:
        """Fold the log before byte *upto* into the progress state without showing it (a long run's log can be huge)."""
        if upto <= 0:
            return
        first = max(0, upto - PRIME_BYTES)
        try:
            with open(self.log_path, "rb") as fh:
                fh.seek(first)
                data = fh.read(upto - first)
        except OSError:
            return
        text = data.decode("utf-8", "replace")
        if first:
            text = text.split("\n", 1)[-1]
        for piece in text.replace("\r", "\n").split("\n"):
            if piece.strip():
                self.progress.feed(piece)

    def _read_new(self) -> str:
        try:
            stat = os.stat(self.log_path)
            if stat.st_size < self._offset or (self._inode is not None and stat.st_ino != self._inode):
                self._offset = 0                  # the log was truncated or replaced: read the new one from its start
            self._inode = stat.st_ino
            with open(self.log_path, "rb") as fh:
                fh.seek(self._offset)
                data = fh.read(READ_CHUNK_BYTES)
        except OSError:
            return ""
        if not data:
            return ""
        if len(data) >= READ_CHUNK_BYTES:         # cut at a line end so a multi-byte character is never split
            cut = max(data.rfind(b"\n"), data.rfind(b"\r"))
            if cut >= 0:
                data = data[:cut + 1]
        self._offset += len(data)
        return data.decode("utf-8", "replace")

    def _feed_text(self, text: str) -> None:
        self._on_chunk(text)

    def _poll_attached(self) -> None:
        if self._attached is None:
            self._poll.stop()
            return
        text = self._read_new()
        if text:
            self._feed_text(text)
            self.update_clock()
        code = self._attached_exit_code()
        if code is not None:
            self._finish_attached(code)
            return
        self._check_attached_alive()

    def _attached_exit_code(self) -> Optional[int]:
        """The exit code the script wrote for this run, or None while there is none (or it is from an earlier run)."""
        directory = self._attached["state_dir"]
        status = runctl.read_state_file(directory, "exit_code")
        started = runctl.read_state_file(directory, "started")
        fresh = False
        try:
            fresh = os.path.getmtime(os.path.join(directory, "exit_code")) >= self._attached["t0"] - 2
        except OSError:
            pass
        if started and fresh and status.lstrip("-").isdigit():
            return int(status)
        return None

    def _check_attached_alive(self) -> None:
        """Follow the recorded process: when it is gone without an exit code, the run ended abnormally (killed, out of
        memory, restarted computer). The pid is bound once, from this run's own pid file, together with its start time."""
        att = self._attached
        directory = att["state_dir"]
        if att.get("pid") is None:
            pid = runctl.read_pid(directory)
            stamp = runctl.read_state_file(directory, "starttime")
            fresh = False
            try:
                fresh = os.path.getmtime(os.path.join(directory, "pid")) >= att["t0"] - 2
            except OSError:
                pass
            if pid is not None and stamp and fresh:
                att["pid"], att["starttime"] = pid, stamp
            elif time.time() - att.get("t_open", att["t0"]) > ATTACH_GRACE_S:
                self._finish_attached(None, "The run never recorded a process id; it may not have started. Check the log.")
            return
        if not att["script"]:                     # only a state folder was given: the process itself can only be checked for existing
            ok = runctl.read_cmdline(att["pid"]) is not None and runctl.read_starttime(att["pid"]) == str(att["starttime"]).strip()
        else:
            ok, _why = runctl.verify_pid(att["pid"], runctl.expected_for_script(att["script"], att["mode"]),
                                         starttime=att["starttime"])
        if not ok and att.get("monitor") and att["script"]:         # a run found from its folder: its start mode is only a guess, try the other
            other = "foreground" if att["mode"] != "foreground" else "screen"
            ok, _why = runctl.verify_pid(att["pid"], runctl.expected_for_script(att["script"], other), starttime=att["starttime"])
        if ok:
            return
        code = self._attached_exit_code()       # the script writes the code before it exits; read once more
        self._finish_attached(code, "" if code is not None else
                              "The run ended without writing an exit code (it was killed, ran out of memory, or the "
                              "computer restarted). Check the log.")

    def _finish_attached(self, code: Optional[int], why: str = "") -> None:
        if self._attached is None:
            return
        for _ in range(64):                      # the rest of the log (a long catch-up is read in chunks)
            tail = self._read_new()
            if not tail:
                break
            self._feed_text(tail)
        if self._buffer:
            self.feed_line(self._buffer)
            self._buffer = ""
        self._attached["done"] = True
        self._poll.stop()
        self.exit_code = code
        self._mode = "finished"
        self._set_idle_ui(False)
        if code is None:
            self.stage_label.setText("Ended without an exit code.")
            self.note.setText(why)
        else:
            text = "Finished (exit code %d)." % code if code == 0 else "Stopped or failed (exit code %d)." % code
            self.stage_label.setText("%s %s" % (text, self.progress.label) if self.progress.label else text)
        if code == 0:
            self._set_bar(1000)
        finished = None
        if self._attached.get("state_dir"):
            from fillet.wizard import monitor as _mon
            finished = _mon.read_stamp(os.path.join(self._attached["state_dir"], "finished"))
        self._end_clock(finished)
        self._after_end()
        self.finished.emit(-1 if code is None else code)

    def _after_end(self) -> None:
        self._results = runctl.find_results(self.outdir) if self.outdir else []
        self.results_button.setVisible(bool(self._results))

    # ------------------------------------------------------------------ Stop

    def stop(self) -> bool:
        """The Stop button. Returns True when a signal was sent.

        First press: confirm, then SIGINT. After ``escalate_after_s`` seconds with the run still going: confirm again,
        then SIGTERM. Nothing is sent for a run this console did not start.
        """
        if not self.is_running():
            return False
        if self._stop_asked_at is None:
            if not self.confirm(self, "Stop the run?", getattr(self, "_stop_text", "") or self.DEFAULT_STOP_TEXT):
                return False
            sig = signal.SIGINT
        else:
            waited = time.monotonic() - self._stop_asked_at
            if waited < self.escalate_after_s:
                self.note.setText("Stop was requested %d s ago; the run has not ended yet." % waited)
                return False
            if not self.confirm(self, "Stop harder?",
                                "The run has not stopped. Send it a termination signal (SIGTERM)? Work in progress "
                                "is lost; finished stages are kept."):
                return False
            sig = signal.SIGTERM
        sent = self._send(sig)
        if sent:
            if self._stop_asked_at is None:
                self._stop_asked_at = time.monotonic()
                self.note.setText("Stop requested. The button offers a firmer stop after %d s if the run is still going." % self.escalate_after_s)
                QTimer.singleShot(int(self.escalate_after_s * 1000) + 50, self._offer_escalation)
            else:
                self.note.setText("Termination signal sent.")
        return sent

    def _offer_escalation(self) -> None:
        if self.is_running() and self._stop_asked_at is not None:
            self.stop_button.setText("Stop harder")
            self.stop_button.setEnabled(True)

    def _send(self, sig: int) -> bool:
        if self._mode == "inwindow" and self._proc is not None:
            pid = self._proc.pid
            try:
                if self._proc.poll() is not None:
                    return False        # already reaped: its pid could be reused
                if os.getpgid(pid) != pid:
                    self.note.setText("The run is not in its own process group; nothing was signalled.")
                    return False
                runctl.send_group_signal(pid, int(sig))
            except OSError as exc:
                self.note.setText("Could not signal the run: %s" % exc)
                return False
            self.signals_sent.append(int(sig))
            return True
        if self._mode == "attached" and self._attached is not None:
            pid = self._attached.get("pid") or runctl.read_pid(self._attached["state_dir"])
            stamp = self._attached.get("starttime") or runctl.read_state_file(self._attached["state_dir"], "starttime")
            if not self._attached.get("script"):
                self.note.setText("The launch script of this run is not known, so the run cannot be identified safely; "
                                  "nothing was signalled. Open the monitor with the launch script to enable Stop.")
                return False
            if pid is None:
                self.note.setText("The run has not written its process id yet; nothing was signalled.")
                return False
            if not stamp:
                self.note.setText("The run has not recorded its start time, so it cannot be identified; nothing was signalled.")
                return False
            result = runctl.stop_run(pid, runctl.expected_for_script(self._attached["script"], self._attached["mode"]), sig,
                                     starttime=stamp)
            self.note.setText(result.message if not result.ok else "Stop signal sent.")
            if result.ok:
                self.signals_sent.append(int(sig))
            return result.ok
        return False

    # ------------------------------------------------------------------ other buttons

    def open_outdir(self) -> bool:
        if self.outdir and os.path.isdir(self.outdir):
            return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(self.outdir)))
        return False

    def open_log_folder(self) -> bool:
        folder = os.path.dirname(self.log_path) if self.log_path else ""
        if folder and os.path.isdir(folder):
            return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(folder)))
        return False

    def results(self) -> List[str]:
        return list(self._results)

    def open_results(self) -> bool:
        if not self._results:
            return False
        if self.results_handler is not None:
            self.results_handler(self._results[0])
            return True
        return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(os.path.dirname(self._results[0]))))

    # ------------------------------------------------------------------ lifecycle

    def shutdown(self, *, stop_inwindow: bool = False) -> None:
        """Stop the timers; with *stop_inwindow* also ask an in-window run to stop. Never waits for the child."""
        self._poll.stop()
        self._clock.stop()
        if stop_inwindow and self._mode == "inwindow" and self.is_running():
            self._send(signal.SIGINT)

    def closeEvent(self, event: Any) -> None:  # noqa: N802
        self.shutdown()
        super().closeEvent(event)
