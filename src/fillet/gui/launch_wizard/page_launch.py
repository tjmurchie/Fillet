"""Save and launch page (design 6.11): write the files, check them, and start the run the way the user chose.

Buttons: **Save** (write the profile, launch script and README), **Save and check** (the default: save, then run every
validation tier on a worker, the same as ``fillet run --profile P --check``), **Save and run** (disabled while errors
exist; warnings need one acknowledgement) and **Show command** (the exact command with a Copy button).

Launch methods: a screen session (recommended; the script falls back to nohup when screen is not installed), nohup, a new
terminal window, inside this window (live console with Stop), or not at all. Before anything is saved the page refuses a
screen session name that is already in use (``screen -ls``, read-only) and a missing terminal emulator, so no work is
wasted. A run started here can be stopped from the console; see :mod:`.widgets.run_console`.

Nothing in this module signals or kills a process; starting and stopping go through :mod:`fillet.wizard.runctl`.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (QApplication, QButtonGroup, QDialog, QFileDialog, QFormLayout, QGridLayout, QGroupBox,
                            QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QPushButton, QRadioButton,
                            QVBoxLayout, QWidget)

from fillet.wizard import emit, launch, monitor, pagecore, prelaunch, readiness, reviewmodel as rm, runctl, sitegeo
from fillet.wizard.issues import ALL_TIERS

from .style import SPACE_M, SPACE_S, set_property
from .widgets import prelaunch_dialog, saved_notice
from .widgets.issue_list import IssueList, scrolled
from .widgets.path_field import PathField
from .widgets.run_console import RunConsole
from .widgets.scroll_page import WizardPageBase
from .workers import TaskRunner

METHODS = (
    ("screen", "Background screen session (recommended)"),
    ("nohup", "Background with nohup"),
    ("terminal", "New terminal window"),
    ("foreground", "Inside this window"),
    ("none", "Do not run, just save"),
)
AFTER_CHOICES = (
    ("close", "Close this window; the run carries on in the background",
     "What: the window closes as soon as the run has started and the terminal gets the commands to watch it. "
     "Why this is the default for Fillet runs and database set-up: they take hours to days and need no window. "
     "Impact: the run is not affected; open a progress window any time with fillet wizard --monitor."),
    ("keep", "Keep this window open to watch the run",
     "What: the window stays and shows the live console (stage, percent, elapsed time, estimated time left, log, Stop). "
     "Why this is the default for the quick site table build: it takes a few minutes. "
     "Impact: closing the window later does not stop a background run."),
)
CLOSE_COUNTDOWN_S = 8
MONITOR_DELAY_MS = 3000
START_TIMEOUT_S = 30


FILE_KINDS = (                      # (suffix, what it is, what it holds)
    (".fillet_run.manifest.json", "Manifest", "versions and databases"),
    (".fillet_run.toml", "Run profile", "all settings"),
    (".config.toml", "Settings file", "the changed scoring settings"),
    (".README.md", "README", "every command"),
    (".sheet.tsv", "Sample sheet", "the libraries"),
    (".sh", "Launch script", "starts the run"),
)


def describe_file(path: str) -> tuple:
    """``(kind, what it holds)`` of a written file, from its name."""
    base = os.path.basename(path)
    for suffix, kind, holds in FILE_KINDS:
        if base.endswith(suffix):
            return kind, holds
    return "File", ""


def _write_text_atomic(path: str, text: str) -> None:
    """Write *text* to *path* (new or replaced) through a temporary file in the same folder."""
    import tempfile
    folder = os.path.dirname(os.path.abspath(path))
    os.makedirs(folder, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".commands.", suffix=".tmp", dir=folder)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _registry_time() -> str:
    """Now, written the way the database registry writes its times (UTC, whole seconds)."""
    from datetime import datetime, timezone
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _label(text: str = "", *, role: str = "") -> QLabel:
    label = QLabel(text)
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    if role:
        label.setProperty("role", role)
    return label


class CommandDialog(QDialog):
    """The exact command, the equivalent ``fillet run --profile`` line and a Copy button."""

    def __init__(self, command: str, profile_line: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("The command")
        self.resize(820, 460)
        lay = QVBoxLayout(self)
        intro = QLabel("This is exactly what runs. Copy it to run it yourself.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.command_edit = QPlainTextEdit(command)
        self.command_edit.setReadOnly(True)
        self.command_edit.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.command_edit.setAccessibleName("Command")
        lay.addWidget(self.command_edit, 1)
        lay.addWidget(QLabel("The same run from the saved profile:"))
        self.profile_edit = QPlainTextEdit(profile_line)
        self.profile_edit.setReadOnly(True)
        self.profile_edit.setMaximumHeight(48)
        self.profile_edit.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.profile_edit.setAccessibleName("Equivalent profile command")
        lay.addWidget(self.profile_edit)
        row = QHBoxLayout()
        self.copy_command = QPushButton("Copy command")
        self.copy_profile = QPushButton("Copy profile line")
        close = QPushButton("Close")
        for b in (self.copy_command, self.copy_profile, close):
            b.setAutoDefault(False)
        self.copy_command.clicked.connect(lambda _c=False: self._copy(self.command_edit.toPlainText()))
        self.copy_profile.clicked.connect(lambda _c=False: self._copy(self.profile_edit.toPlainText()))
        close.clicked.connect(self.accept)
        row.addStretch(1)
        row.addWidget(self.copy_command)
        row.addWidget(self.copy_profile)
        row.addWidget(close)
        lay.addLayout(row)

    @staticmethod
    def _copy(text: str) -> None:
        from qtpy.QtWidgets import QApplication
        QApplication.clipboard().setText(text)


class LaunchPage(WizardPageBase):
    PAGE_KEY = "launch"
    TITLE = "Save and launch"
    SUBTITLE = "Write the run profile and launch script."
    STAGE = None
    WORKFLOWS = None

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._report: Any = None
        self._check_report: Any = None
        self._standalone_folder = ""
        self._loading = False
        self.saved_paths: List[str] = []
        self._acknowledged_warnings: frozenset = frozenset()
        self.monitor_delay_ms = MONITOR_DELAY_MS
        self._monitor_pending: Optional[tuple] = None
        self._monitor_timer = QTimer(self)
        self._monitor_timer.setSingleShot(True)
        self._monitor_timer.timeout.connect(self._show_monitor)
        self.last_message = ""
        lay = self.content_layout()

        # ---- where and what
        where = QGroupBox("Where to save")
        form = QFormLayout(where)
        form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.folder = PathField(mode="dir", must_exist=False, placeholder="Folder for the run files", caption="Save the run files into")
        self.folder.changed.connect(self._on_folder)
        self.register_field("save-folder", self.folder)
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText("Run name")
        self.name_edit.setAccessibleName("Run name")
        self.name_edit.textEdited.connect(self._on_name)
        self.register_field("name", self.name_edit)
        form.addRow("Save to folder", self.folder)
        form.addRow("Name", self.name_edit)
        self.db_label = _label("", role="dim")
        self.db_label.setAccessibleName("Databases")
        form.addRow("Databases", self.db_label)
        lay.addWidget(where)

        # ---- how to run
        how = QGroupBox("How should it run?")
        hlay = QVBoxLayout(how)
        self.group = QButtonGroup(self)
        self.radios: Dict[str, QRadioButton] = {}
        for key, text in METHODS:
            radio = QRadioButton(text)
            radio.setProperty("method", key)
            self.group.addButton(radio)
            self.radios[key] = radio
            hlay.addWidget(radio)
            radio.toggled.connect(self._on_method_toggled)
        self.session_row = QWidget()
        line = QHBoxLayout(self.session_row)
        line.setContentsMargins(0, 0, 0, 0)
        line.addWidget(QLabel("Screen session name"))
        self.session_edit = QLineEdit()
        self.session_edit.setAccessibleName("Screen session name")
        self.session_edit.setMinimumWidth(120)
        self.session_edit.textEdited.connect(self._on_session)
        line.addWidget(self.session_edit, 1)
        hlay.addWidget(self.session_row)
        self.method_note = _label("", role="dim")
        hlay.addWidget(self.method_note)
        self.after_row = QWidget()
        arow = QVBoxLayout(self.after_row)
        arow.setContentsMargins(0, SPACE_S, 0, 0)
        arow.addWidget(QLabel("After starting"))
        self.after_group = QButtonGroup(self)
        self.after_radios: Dict[str, QRadioButton] = {}
        for key, text, tip in AFTER_CHOICES:
            radio = QRadioButton(text)
            radio.setProperty("after", key)
            radio.setToolTip(tip)
            self.after_group.addButton(radio)
            self.after_radios[key] = radio
            arow.addWidget(radio)
            radio.toggled.connect(self._on_after_toggled)
        self.after_note = _label("", role="dim")
        arow.addWidget(self.after_note)
        hlay.addWidget(self.after_row)
        self._after_pref: Optional[str] = None        # the user's own choice (None: follow the default for the method)
        lay.addWidget(how)

        # ---- files (names before Save, the written paths after) and the commands that start and follow the run
        self.files_box = QGroupBox("Files that Save writes")
        self.files_box.setObjectName("filesCard")
        fl = QVBoxLayout(self.files_box)
        frow = QHBoxLayout()
        self.files_note = _label("", role="dim")
        self.files_note.setAccessibleName("Where the files are")
        self.open_folder_button = QPushButton("Open folder")
        self.copy_paths_button = QPushButton("Copy all paths")
        for b in (self.open_folder_button, self.copy_paths_button):
            b.setAutoDefault(False)
        self.open_folder_button.setToolTip("Open the folder of the run files in the file manager")
        self.copy_paths_button.setToolTip("Copy the full path of every file to the clipboard, one per line")
        self.open_folder_button.clicked.connect(lambda _c=False: self.open_folder())
        self.copy_paths_button.clicked.connect(lambda _c=False: self.copy_all_paths())
        frow.addWidget(self.files_note, 1)
        frow.addWidget(self.open_folder_button)
        frow.addWidget(self.copy_paths_button)
        fl.addLayout(frow)
        self.files_grid = QGridLayout()
        self.files_grid.setHorizontalSpacing(SPACE_M)
        self.files_grid.setColumnStretch(1, 1)
        fl.addLayout(self.files_grid)
        self.files_rows: List[Dict[str, Any]] = []
        self._files_key: Optional[tuple] = None
        lay.addWidget(self.files_box)

        self.commands_box = QGroupBox("Commands")
        self.commands_box.setObjectName("commandsCard")
        cl = QVBoxLayout(self.commands_box)
        crow = QHBoxLayout()
        self.commands_note = _label("The same commands are in the README that Save writes.", role="dim")
        self.copy_all_button = QPushButton("Copy all commands")
        self.save_commands_button = QPushButton("Save commands to file...")
        for b in (self.copy_all_button, self.save_commands_button):
            b.setAutoDefault(False)
        self.copy_all_button.setToolTip("Copy every command below to the clipboard, each under a # label line")
        self.save_commands_button.setToolTip("Write the commands to a text file you choose (default: next to the run files)")
        self.copy_all_button.clicked.connect(lambda _c=False: self.copy_all_commands())
        self.save_commands_button.clicked.connect(lambda _c=False: self.save_commands())
        crow.addWidget(self.commands_note, 1)
        crow.addWidget(self.copy_all_button)
        crow.addWidget(self.save_commands_button)
        cl.addLayout(crow)
        self.commands_grid = QGridLayout()
        self.commands_grid.setHorizontalSpacing(SPACE_M)
        self.commands_grid.setColumnStretch(1, 1)
        cl.addLayout(self.commands_grid)
        self.command_rows: List[Dict[str, Any]] = []
        self._commands_key: Optional[tuple] = None
        self.commands_status = _label("")
        self.commands_status.setAccessibleName("Commands saved")
        self.commands_status.setVisible(False)
        cl.addWidget(self.commands_status)
        self.saved_commands_path = ""
        lay.addWidget(self.commands_box)

        # ---- buttons
        bar = QHBoxLayout()
        self.save_button = QPushButton("Save")
        self.check_button = QPushButton("Save and check")
        self.run_button = QPushButton("Save and run")
        self.show_button = QPushButton("Show command")
        for b in (self.save_button, self.check_button, self.run_button, self.show_button):
            b.setAutoDefault(False)
        for b in (self.save_button, self.check_button, self.run_button):
            bar.addWidget(b)
        bar.addStretch(1)
        set_property(self.show_button, "linkButton", True)
        self.show_button.setCursor(Qt.CursorShape.PointingHandCursor)
        set_property(self.check_button, "primary", True)
        self.save_button.setToolTip("Write the profile, launch script and README into the folder")
        self.check_button.setToolTip("Save, then check everything, including the slow checks (same as fillet run --profile ... --check)")
        self.show_button.setToolTip("Show the exact command, with a Copy button")
        self.save_button.clicked.connect(lambda _c=False: self.save())
        self.check_button.clicked.connect(lambda _c=False: self.save_and_check())
        self.run_button.clicked.connect(lambda _c=False: self.save_and_run())
        self.show_button.clicked.connect(lambda _c=False: self.show_command())
        # The buttons live in a fixed strip under the scrolling content, so they are always fully visible.
        foot = self.footer_layout()
        foot.addLayout(bar)
        self.reason_label = _label("", role="dim")
        self.reason_label.setAccessibleName("Why Save and run is not available")
        foot.addWidget(self.reason_label)
        foot.addWidget(self.show_button, 0, Qt.AlignmentFlag.AlignLeft)
        self.status_label = _label("")
        self.status_label.setAccessibleName("Status")
        foot.addWidget(self.status_label)

        self.check_box = QGroupBox("Check result")
        clay = QVBoxLayout(self.check_box)
        self.check_counts = _label("")
        clay.addWidget(self.check_counts)
        self.check_issues = IssueList()
        self.check_issues.go_to.connect(self._on_go_to)
        clay.addWidget(scrolled(self.check_issues, 320))
        self.check_box.setVisible(False)
        lay.addWidget(self.check_box)

        # ---- console
        self.console_box = QGroupBox("Console")
        conlay = QVBoxLayout(self.console_box)
        self.console = RunConsole()
        conlay.addWidget(self.console)
        self.monitor_label = _label("")
        self.monitor_label.setAccessibleName("Monitor commands")
        conlay.addWidget(self.monitor_label)
        self.registered_label = _label("", role="dim")
        self.registered_label.setAccessibleName("Registered databases")
        self.registered_label.setVisible(False)
        conlay.addWidget(self.registered_label)
        self.handoff_button = QPushButton("Start a run with these databases")
        self.handoff_button.setAutoDefault(False)
        self.handoff_button.setToolTip("Open a new batch run with the databases that were just registered filled in")
        self.handoff_button.setVisible(False)
        self.handoff_button.clicked.connect(lambda _c=False: self.start_run_with_databases())
        conlay.addWidget(self.handoff_button, 0, Qt.AlignmentFlag.AlignLeft)
        self._handoff_selection: Any = None
        self._handoff_table: Optional[str] = None
        self.table_button = QPushButton("Use this site table in a new run")
        self.table_button.setAutoDefault(False)
        self.table_button.setToolTip("Open a new batch run that uses this table as its one regional plausibility table")
        self.table_button.setVisible(False)
        self.table_button.clicked.connect(lambda _c=False: self.start_run_with_table())
        conlay.addWidget(self.table_button, 0, Qt.AlignmentFlag.AlignLeft)
        self._tasks = TaskRunner(self)
        lay.addWidget(self.console_box)
        self.add_stretch()
        self.console.finished.connect(lambda _code: self._update_buttons())
        self.console.finished.connect(self._after_prepare)
        self.console.started.connect(lambda: self._update_buttons())

    # ------------------------------------------------------------------ message seams (tests replace these)

    def notify(self, title: str, text: str) -> None:
        self.last_message = text
        self.status_label.setText(text)
        QMessageBox.warning(self, title, text)

    def confirm_warnings(self, warnings: List[Any]) -> bool:
        B = QMessageBox.StandardButton
        listing = "\n".join("- " + w.message for w in warnings[:12])
        if len(warnings) > 12:
            listing += "\n... and %d more" % (len(warnings) - 12)
        answer = QMessageBox.question(
            self, "Warnings found", "The check found warnings:\n\n%s\n\nStart the run anyway?" % listing, B.Yes | B.No, B.No)
        return answer == B.Yes

    def readiness_checks(self) -> List[Any]:
        """The launch-readiness checks for the current settings (tests replace this seam)."""
        if self._state is None:
            return []
        import copy
        state, folder, method = copy.deepcopy(self._state), self.folder_path(), self.method()
        from fillet.wizard import plauscheck
        return self._bounded(lambda: readiness.run_checks(state, folder=folder, method=method,
                                                          network_probe=plauscheck.default_network_probe))

    READINESS_LIMIT_S = 8.0

    def _bounded(self, fn: Any) -> List[Any]:
        """Run *fn* (the readiness probes: statvfs, directory listings, discovery) on a worker thread and wait for it
        with the event loop running, so a slow network mount never freezes the window. 'Checking ...' is shown while
        it runs. When it takes longer than the time limit the answer is a single warning, never a blocker."""
        import threading
        import time
        from qtpy.QtCore import QEventLoop
        from qtpy.QtWidgets import QApplication
        box: Dict[str, Any] = {}

        def work() -> None:
            try:
                box["checks"] = list(fn())
            except BaseException as exc:    # noqa: BLE001 - a probe failure is a warning, never a crash
                box["error"] = "%s: %s" % (type(exc).__name__, exc)

        thread = threading.Thread(target=work, name="fillet-readiness", daemon=True)
        previous = self.status_label.text()
        self.status_label.setText("Checking ...")
        self.run_button.setEnabled(False)
        try:
            thread.start()
            deadline = time.monotonic() + float(self.READINESS_LIMIT_S)
            while thread.is_alive() and time.monotonic() < deadline:
                QApplication.processEvents(QEventLoop.ProcessEventsFlag.ExcludeUserInputEvents, 25)
                thread.join(0.01)
        finally:
            self.status_label.setText(previous)
            self._update_buttons()
        if thread.is_alive():
            return [readiness.Check("readiness", readiness.WARN, "The readiness checks took too long",
                                    "The disk or a network folder did not answer within %d seconds, so the computer was not "
                                    "checked." % int(self.READINESS_LIMIT_S), "Check that the folders are reachable.")]
        if "error" in box:
            return [readiness.Check("readiness", readiness.WARN, "The readiness checks could not finish", box["error"])]
        return box.get("checks", [])

    def confirm_reminder(self, reminder: Any) -> bool:
        """Show the pre-launch reminder; False when the user cancels (tests replace this seam through the dialog module)."""
        return bool(prelaunch_dialog.ask_reminder(self, reminder))

    def build_reminder(self, method: str, folder: str, name: str, session: str, screen_missing: bool, checks: List[Any]) -> Any:
        """The reminder for the run about to start: the command line and how to reattach for a hand-off, or the duration
        warning for a run inside this window."""
        state = self._state
        task = {"prepare-databases": prelaunch.TASK_DATABASE, "prepare-site": prelaunch.TASK_PLAUSIBILITY}.get(
            state.workflow, prelaunch.TASK_RUN)
        script = runctl.script_path_for(folder, name, state.workflow)
        outdir = str(state.options.get("outdir") or "")
        log = runctl.console_log_path(outdir, folder, name, state.workflow)
        sdir = runctl.state_dir(folder, name)
        shown = "nohup" if (method == "screen" and screen_missing) else method
        flag = {"screen": "--screen", "nohup": "--nohup", "terminal": "--foreground"}.get(shown, "")
        command = ("bash %s %s" % (_shell(script), flag)) if flag else ""
        reminder = prelaunch.reminder_for(task, shown, command=command, session=session, log=log, state_dir=sdir,
                                          uses_screen=(shown == "screen"), what=name,
                                          warnings=[c.text for c in readiness.warnings(checks)])
        if reminder.detached:
            try:
                reminder.commands = prelaunch.command_list(state, folder, shown)
            except (emit.EmitError, ValueError, OSError):
                reminder.commands = []
        return reminder

    # ------------------------------------------------------------------ page contract

    def wizard_host(self) -> Any:
        wizard = self.wizard()
        return wizard if wizard is not None and hasattr(wizard, "save_to") else None

    def set_state(self, state: Any) -> None:
        if state is not self._state:
            self._reset_handoff()                  # an offer made for another run does not carry over
        self._state = state
        self._loading = True
        try:
            self.name_edit.setText(state.name or "")
            method = emit.launch_method(state)
            self.radios[method].setChecked(True)
            stored = str(state.launch.get("after") or "")
            self._after_pref = stored if stored in emit.AFTER_LAUNCH_CHOICES else None
            self.after_radios[emit.after_launch(state)].setChecked(True)
            self.session_edit.setText(emit.session_name(state))
            self.folder.set_path(self._current_folder())
            host = self.wizard_host()
            handler = getattr(host, "open_results_handler", None) if host is not None else None
            if handler is not None:
                self.console.results_handler = handler
        finally:
            self._loading = False
        self._refresh()

    def get_state(self, state: Any) -> None:
        self._state = state
        state.name = self.name_edit.text().strip()
        method = self.method()
        if method == "screen":
            state.launch.pop("method", None)
        else:
            state.launch["method"] = method
        state.launch.pop("after", None)
        if self._after_pref and self._after_pref != emit.default_after_launch(state.workflow, method):
            state.launch["after"] = self._after_pref
        session = self.session_edit.text().strip()
        state.launch.pop("session", None)
        default = emit.session_name(state)
        if session and session != default:
            state.launch["session"] = session

    def on_report(self, report: Any) -> None:
        self._report = report
        self._update_buttons()

    def method(self) -> str:
        for key, radio in self.radios.items():
            if radio.isChecked():
                return key
        return "screen"

    def set_method(self, key: str) -> None:
        self.radios[key].setChecked(True)

    def after_choice(self) -> str:
        """'close' or 'keep': what the window does once a detached run has started."""
        return "keep" if self.after_radios["keep"].isChecked() else "close"

    def set_after(self, key: str) -> None:
        """Choose the after-starting behaviour as the user would (it is then remembered in the profile)."""
        self.after_radios[key].setChecked(True)

    def _on_after_toggled(self, checked: bool) -> None:
        if checked and not self._loading:
            self._after_pref = str(self.after_group.checkedButton().property("after"))
            self._changed()

    def _sync_after_row(self, method: str) -> None:
        """Show the default for the method until the user chooses; a run inside the window always keeps it open."""
        state = self._state
        detached = method in ("screen", "nohup", "terminal")
        self.after_row.setVisible(method != "none")
        for radio in self.after_radios.values():
            radio.setEnabled(detached)
        if method == "foreground":
            wanted = "keep"
            note = "A run inside this window needs the window, so it stays open and closing it asks to stop the run."
        else:
            wanted = self._after_pref or emit.default_after_launch(
                state.workflow if state is not None else "batch", method)
            note = ("When the window closes, the terminal it was started from prints how to watch the run: screen -r, "
                    "tail -f on the log, and fillet wizard --monitor." if wanted == "close" else
                    "A progress window below follows the run; closing the wizard later does not stop it.")
        if self.after_choice() != wanted:
            was, self._loading = self._loading, True
            try:
                self.after_radios[wanted].setChecked(True)
            finally:
                self._loading = was
        self.after_note.setText(note)

    def _current_folder(self) -> str:
        host = self.wizard_host()
        if host is not None:
            return host.current_save_folder()
        return self._standalone_folder or emit.artifact_folder(self._state)

    def folder_path(self) -> str:
        return os.path.abspath(os.path.expanduser(self.folder.text())) if self.folder.text() else ""

    # ------------------------------------------------------------------ editing

    def _changed(self) -> None:
        if self._loading or self._state is None:
            return
        self.get_state(self._state)
        self._refresh()
        self.emit_changed("launch")

    def _on_name(self, _text: str) -> None:
        self._changed()

    def _on_session(self, _text: str) -> None:
        self._changed()

    def _on_folder(self, text: str) -> None:
        if self._loading:
            return
        host = self.wizard_host()
        if host is not None:
            host.save_folder = os.path.abspath(os.path.expanduser(text)) if text else None
        else:
            self._standalone_folder = text
        self._refresh()

    def _on_method_toggled(self, checked: bool) -> None:
        if checked and not self._loading:
            self._changed()

    # ------------------------------------------------------------------ display

    def _refresh(self) -> None:
        state = self._state
        if state is None:
            return
        method = self.method()
        self.session_row.setVisible(method == "screen")
        self.method_note.setText(self._method_note(method))
        self._sync_after_row(method)
        self._refresh_files()
        self._refresh_commands()
        lines = rm.database_lines(state)
        self.db_label.setText(" · ".join(lines) if lines else "No database choice recorded; the folders are listed in the README.")
        self._update_buttons()

    def _method_note(self, method: str) -> str:
        yes = " Detached methods add --yes, because nothing can answer the confirmation question."
        if method == "terminal":
            key = (os.environ.get("TERMINAL", ""), os.environ.get("PATH", ""))
            cached = getattr(self, "_emulator_cache", None)
            if cached is None or cached[0] != key:                  # the PATH scan is done once, not on every refresh
                cached = (key, launch.find_terminal_emulator())
                self._emulator_cache = cached
            emulator = cached[1]
            return ("A terminal window opens and runs the script there." if emulator else
                    "No terminal program was found on this computer (set the TERMINAL variable, or pick another method).")
        if method == "screen":
            return "The run survives logging out. The script uses nohup instead when screen is not installed." + yes
        if method == "nohup":
            return "The run keeps going after you log out; follow it with tail -f on the log." + yes
        if method == "foreground":
            return "Output appears in the console below. Closing this window asks to stop the run."
        return "Only the files are written; start the run later with the launch script." + yes

    # ------------------------------------------------------------------ files and commands cards

    @staticmethod
    def _clear_grid(grid: QGridLayout) -> None:
        while grid.count():
            item = grid.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()

    def _saved_here(self) -> bool:
        """True when ``saved_paths`` were written into the folder that is chosen now, under the current name."""
        if not self.saved_paths or self._state is None:
            return False
        folder = self.folder_path()
        if not folder or os.path.dirname(os.path.abspath(self.saved_paths[0])) != folder:
            return False
        return os.path.basename(self.saved_paths[0]).startswith(emit.safe_name(self._state.name))

    def file_paths(self) -> List[str]:
        """Full paths shown on the Files card: the ones Save wrote, else the ones it would write."""
        if self._saved_here():
            return list(self.saved_paths)
        folder = self.folder_path()
        return [os.path.join(folder, n) for n in self.expected_files()]

    def _refresh_files(self) -> None:
        saved = self._saved_here()
        paths = self.file_paths()
        key = (tuple(paths), saved, getattr(self, "_saved_at", ""))
        if key == self._files_key:
            return
        self._files_key = key
        self._clear_grid(self.files_grid)
        self.files_rows = []
        if saved:
            self.files_box.setTitle("Saved %d files (%s)" % (len(paths), getattr(self, "_saved_at", "")))
            self.files_note.setText("Saved into %s. These are the files that were written." % self.folder_path())
        else:
            self.files_box.setTitle("Files that Save writes")
            self.files_note.setText("Nothing is written until you press Save." if paths else "(cannot be built yet: choose a folder and a name)")
        for r, path in enumerate(paths):
            kind, holds = describe_file(path)
            kind_label = QLabel(kind)
            path_label = _label(path, role="" if saved else "dim")
            path_label.setAccessibleName("%s path" % kind)
            holds_label = _label(holds, role="dim")
            copy = QPushButton("Copy")
            copy.setAutoDefault(False)
            copy.setToolTip("Copy this path to the clipboard")
            copy.clicked.connect(lambda _c=False, p=path: QApplication.clipboard().setText(p))
            for c, w in enumerate((kind_label, path_label, holds_label, copy)):
                self.files_grid.addWidget(w, r, c)
            self.files_rows.append({"kind": kind_label, "path": path_label, "holds": holds_label, "copy": copy, "full": path})
        self.open_folder_button.setEnabled(bool(self.folder_path()))
        self.copy_paths_button.setEnabled(bool(paths))

    def command_pairs(self) -> List[tuple]:
        """``(label, command)`` of every command for the run as it is set up now (Qt-free source: prelaunch.command_list)."""
        state = self._state
        folder = self.folder_path()
        if state is None or not folder or not (state.name or "").strip():
            return []
        try:
            return prelaunch.command_list(state, folder, self.method())
        except (emit.EmitError, ValueError, OSError):
            return []

    def _refresh_commands(self) -> None:
        pairs = self.command_pairs()
        key = tuple(pairs)
        if key == self._commands_key:
            return
        self._commands_key = key
        self._clear_grid(self.commands_grid)
        self.command_rows = []
        for r, (label, command) in enumerate(pairs):
            name = QLabel(label)
            edit = QLineEdit(command)
            edit.setReadOnly(True)
            edit.setCursorPosition(0)
            edit.setAccessibleName(label)
            edit.setToolTip("%s: select the text or press Copy" % label)
            copy = QPushButton("Copy")
            copy.setAutoDefault(False)
            copy.setToolTip("Copy this command to the clipboard")
            copy.clicked.connect(lambda _c=False, c=command: QApplication.clipboard().setText(c))
            for c, w in enumerate((name, edit, copy)):
                self.commands_grid.addWidget(w, r, c)
            self.command_rows.append({"label": name, "edit": edit, "copy": copy, "command": command})
        self.copy_all_button.setEnabled(bool(pairs))
        self.save_commands_button.setEnabled(bool(pairs))

    def commands_text(self) -> str:
        return prelaunch.commands_text(self.command_pairs())

    def copy_all_commands(self) -> str:
        """Put every command on the clipboard (each under a ``# label`` line). Returns the text copied."""
        text = self.commands_text()
        if not text.strip():
            return ""
        QApplication.clipboard().setText(text)
        self.commands_status.setText("Copied %d commands to the clipboard." % len(self.command_pairs()))
        self.commands_status.setVisible(True)
        return text

    def copy_all_paths(self) -> str:
        paths = self.file_paths()
        if paths:
            QApplication.clipboard().setText("\n".join(paths))
        return "\n".join(paths)

    def open_folder(self) -> bool:
        folder = self.folder_path()
        if not folder or not os.path.isdir(folder):
            return False
        from qtpy.QtCore import QUrl
        from qtpy.QtGui import QDesktopServices
        return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(folder)))

    def ask_commands_path(self, default: str) -> str:
        """Ask where to save the commands (tests replace this seam). '' means cancelled."""
        path, _filter = QFileDialog.getSaveFileName(self, "Save the commands", default, "Text files (*.txt);;All files (*)")
        return path or ""

    def save_commands(self, path: Optional[str] = None) -> Optional[str]:
        """Write the commands to a text file and say where it is. Only this button writes it; Save does not.

        Returns the full path written, or None when cancelled or when it failed (the page then says why)."""
        text = self.commands_text()
        if not text.strip():
            self.commands_status.setText("There are no commands to save yet: choose a folder and a name.")
            self.commands_status.setVisible(True)
            return None
        if path is None:
            default = os.path.join(self.folder_path(), prelaunch.default_commands_filename(self._state.name))
            path = self.ask_commands_path(default)
            if not path:
                return None
        path = os.path.abspath(os.path.expanduser(path))
        try:
            _write_text_atomic(path, text)
        except OSError as exc:
            self.commands_status.setText("The commands could not be saved to %s (%s)." % (path, exc))
            self.commands_status.setVisible(True)
            return None
        self.saved_commands_path = path
        self.commands_status.setText("Commands saved. The file is %s" % path)
        self.commands_status.setVisible(True)
        saved_notice.mark_saved(self.status_label, "Commands saved to %s" % path, path)
        return path

    def expected_files(self) -> List[str]:
        folder = self.folder_path()
        if self._state is None or not folder:
            return []
        try:
            return launch.expected_artifact_names(self._state, folder, sheet=self._sheet())
        except Exception:       # noqa: BLE001
            return []

    def _sheet(self) -> Any:
        host = self.wizard_host()
        return getattr(host, "sheet", None) if host is not None else None

    def run_block_reason(self) -> str:
        """Why Save and run is not available right now ('' when it is)."""
        state = self._state
        if state is None:
            return "Nothing to run yet."
        if getattr(state, "read_only", False):
            return "This profile was written by a newer Fillet and is read-only."
        if self.method() == "none":
            return "The method is 'Do not run'."
        if self.console.is_running():
            return "A run started from this window is still going."
        report = self._check_report or self._report
        if report is not None and report.errors:
            return "Fix the %d error%s on the Review page first." % (len(report.errors), "" if len(report.errors) == 1 else "s")
        if not self.folder_path() or not (state.name or "").strip():
            return "Choose a folder and a name."
        return ""

    def _update_buttons(self) -> None:
        state = self._state
        ready = bool(state is not None and self.folder_path() and (state.name or "").strip()) and not getattr(state, "read_only", False)
        self.save_button.setEnabled(ready)
        self.check_button.setEnabled(ready)
        reason = self.run_block_reason()
        self.run_button.setEnabled(not reason)
        self.run_button.setToolTip(reason or "Save, then start the run the chosen way")
        self.reason_label.setText(("Save and run is not available: %s" % reason) if reason else "")
        self.reason_label.setVisible(bool(reason))
        self.show_button.setEnabled(state is not None)

    # ------------------------------------------------------------------ Save

    def save_block_reason(self, folder: str) -> str:
        """Why saving into *folder* under the current name is refused right now ('' when it is allowed).

        A running batch re-reads its saved config file for every library, so the files of a run that was started from
        this window are not rewritten while it is going."""
        target = getattr(self, "_running_target", None)
        state = self._state
        if target is None or state is None or not self.console.is_running():
            return ""
        if (os.path.realpath(os.path.abspath(folder)), emit.safe_name(state.name)) != target:
            return ""
        return ("A run started from this window is still going from these files, and it re-reads its settings file as it "
                "goes. Saving over them now would change the settings of the libraries that have not run yet. Wait for "
                "the run to finish, or save under another run name or into another folder.")

    def _confirm_overwrite(self, clash: Exception) -> bool:
        """Ask whether files of another run with the same name may be replaced (default: No)."""
        B = QMessageBox.StandardButton
        shown = "\n".join("  " + os.path.basename(x) for x in getattr(clash, "existing", []))
        return QMessageBox.question(
            self, "Replace existing files?",
            "A run with this name was already saved in this folder (it may be a different run):\n\n%s\n\n"
            "Replace these files? Choose No to go back and use another run name (for example %s) or another folder." % (
                shown, getattr(clash, "suggested_name", "")),
            B.Yes | B.No, B.No) == B.Yes

    def save(self) -> Optional[List[str]]:
        """Write the profile, script and README. Returns the written paths, or None when that failed."""
        state = self._state
        if state is None:
            return None
        self.get_state(state)
        folder = self.folder_path()
        if not folder:
            self.notify("Cannot save", "Choose a folder to save into.")
            return None
        blocked = self.save_block_reason(folder)
        if blocked:
            self.notify("Cannot save now", blocked)
            return None
        host = self.wizard_host()
        if host is not None:
            host.save_folder = folder
            paths = host.save_to(folder)
        else:
            try:
                try:
                    paths = [str(p) for p in launch.write_artifacts(state, folder, sheet=self._sheet(), write_manifest=True)]
                except launch.ArtifactExistsError as clash:
                    if not self._confirm_overwrite(clash):
                        return None
                    paths = [str(p) for p in launch.write_artifacts(
                        state, folder, sheet=self._sheet(), write_manifest=True, on_collision="overwrite")]
                state.profile_path = paths[0]
            except (emit.EmitError, OSError, ValueError) as exc:
                self.notify("Cannot save", str(exc))
                return None
        if not paths:
            return None
        self.saved_paths = list(paths)
        from datetime import datetime
        self._saved_at = datetime.now().strftime("%H:%M")
        self._refresh_files()
        self._refresh_commands()
        note = ""
        if launch.LAST_MANIFEST_WARNINGS:
            note = " (the run manifest has %d note%s: %s)" % (
                len(launch.LAST_MANIFEST_WARNINGS), "" if len(launch.LAST_MANIFEST_WARNINGS) == 1 else "s",
                launch.LAST_MANIFEST_WARNINGS[0])
        self.status_label.setText("Saved %d files into %s%s. The full paths are listed under Files above." % (len(paths), folder, note))
        self._update_buttons()
        return list(paths)

    # ------------------------------------------------------------------ Save and check

    def save_and_check(self) -> bool:
        paths = self.save()
        if paths is None:
            return False
        host = self.wizard_host()
        self.check_box.setVisible(True)
        self.check_counts.setText("Checking (all tiers) ...")
        self.check_issues.clear()
        if host is None:
            return True
        host.validate_async("launch_check", ALL_TIERS, self._on_checked, folder=self.folder_path())
        return True

    def _on_checked(self, report: Any, error: Optional[str]) -> None:
        if error is not None or report is None:
            self.check_counts.setText("The check failed: %s" % (error or "no result"))
            return
        self._check_report = report
        e, w, i = rm.severity_counts(report)
        self.check_counts.setText("%d error%s   %d warning%s   %d note%s" % (
            e, "" if e == 1 else "s", w, "" if w == 1 else "s", i, "" if i == 1 else "s"))
        set_property(self.check_counts, "role", "error" if e else ("warn" if w else ""))
        self.check_issues.set_issues(list(report.issues))
        self._update_buttons()

    def _on_go_to(self, page: str, field: str, row: int) -> None:
        host = self.wizard_host()
        if host is not None and hasattr(host, "go_to_issue"):
            host.go_to_issue(page, field, row)

    # ------------------------------------------------------------------ Show command

    def command_and_profile_line(self) -> tuple:
        state = self._state
        self.get_state(state)
        from fillet.wizard import runner
        folder = self.folder_path() or None
        text = runner.command_text(state, folder=folder)
        name = emit.safe_name(state.name)
        profile = state.profile_path or os.path.join(folder or os.getcwd(), "%s.fillet_run.toml" % name)
        line = "fillet run --profile %s" % _shell(profile)
        if not state.profile_path:
            line += "     # after Save"
        return text, line

    def build_command_dialog(self) -> CommandDialog:
        text, line = self.command_and_profile_line()
        return CommandDialog(text, line, self)

    def show_command(self) -> None:
        if self._state is None:
            return
        try:
            dialog = self.build_command_dialog()
        except (emit.EmitError, ValueError) as exc:
            self.notify("Cannot show the command", str(exc))
            return
        dialog.exec()

    # ------------------------------------------------------------------ Save and run

    def save_and_run(self) -> bool:
        """Check what can be checked before saving, save, then start the run the chosen way."""
        state = self._state
        if state is None:
            return False
        self.get_state(state)
        reason = self.run_block_reason()
        if reason:
            self.notify("Cannot run", reason)
            return False
        method = self.method()
        folder = self.folder_path()
        name = emit.safe_name(state.name)
        session = emit.session_name(state)

        # Everything that can fail cheaply is checked before the files are written.
        emulator = None
        if method == "terminal":
            emulator = launch.find_terminal_emulator()
            if emulator is None:
                self.notify("No terminal program", "No terminal program was found on this computer. Set the TERMINAL "
                            "environment variable, or choose the screen or nohup method.")
                return False
        screen_missing = False
        if method == "screen":
            in_use = runctl.session_in_use(session)
            if in_use:
                self.notify("Session name in use", "A screen session named %s already exists, so nothing was started or "
                            "saved. Attach with: screen -r %s, or give this run another session name." % (session, session))
                return False
            screen_missing = in_use is None
        report = self._check_report or self._report
        warnings = list(report.warnings) if report is not None else []
        warning_set = frozenset(w.message for w in warnings)
        if warnings and warning_set != self._acknowledged_warnings:
            if not self.confirm_warnings(warnings):
                return False
            self._acknowledged_warnings = warning_set       # asked again only when the set of warnings changes

        # Readiness of this computer for the run, then the reminder of what starting means; nothing is saved before both.
        checks = self.readiness_checks()
        stoppers = readiness.blockers(checks)
        if stoppers:
            self.notify("Not ready to start", "Nothing was started or saved. Fix these first:\n\n" + "\n\n".join(
                c.text for c in stoppers))
            return False
        if not self.confirm_reminder(self.build_reminder(method, folder, name, session, screen_missing, checks)):
            return False

        paths = self.save()
        if paths is None:
            return False
        script = runctl.script_path_for(folder, name, state.workflow)
        outdir = str(state.options.get("outdir") or "")
        log = runctl.console_log_path(outdir, folder, name, state.workflow)
        sdir = runctl.state_dir(folder, name)
        self.console.set_step_count(self._prepare_step_count(state, folder))
        self.console.clear()
        self._reset_handoff()
        self.console.set_note({"prepare-databases": self.PREPARE_STOP_NOTE, "prepare-site": self.SITE_STOP_NOTE}.get(
            state.workflow, self.console.note.text()))
        self.console.set_stop_text({"prepare-databases": self.PREPARE_STOP_TEXT, "prepare-site": self.SITE_STOP_TEXT}.get(
            state.workflow, ""))
        if method in ("screen", "nohup"):
            ok = self._start_background(script, "--screen" if method == "screen" else "--nohup", method, sdir, log, outdir,
                                        note="screen is not installed, so nohup is used instead." if screen_missing else "")
        elif method == "terminal":
            ok = self._start_terminal(script, emulator, sdir, log, outdir)
        else:
            ok = self.console.start_inwindow(["bash", script, "--foreground"], log_path=log, outdir=outdir,
                                             label="Starting ...")
            if not ok:
                self.notify("Cannot start", "The run could not be started inside this window.")
        if ok:
            self._running_target = (os.path.realpath(os.path.abspath(folder)), name)
            self._prepare_started = _registry_time()
            self._prepare_folder = folder
            self._prepare_capture = self._capture_prepare(state, folder)
            self._schedule_monitor(session, log, outdir, state.workflow, uses_screen=(method == "screen" and not screen_missing))
            if method in ("screen", "nohup", "terminal"):
                ref = monitor.RunRef(
                    name=name, workflow=state.workflow, state_dir=sdir, script=script, log=log, outdir=outdir, folder=folder,
                    mode="foreground" if method == "terminal" else method, session=session,
                    steps=self.console.step_count())
                self._after_started(ref, state, uses_screen=(method == "screen" and not screen_missing))
        self._update_buttons()
        return ok

    # ------------------------------------------------------------------ after a detached start

    def _after_started(self, ref: Any, state: Any, *, uses_screen: bool) -> None:
        """Record the detached launch (so ``fillet wizard --monitor`` can list it) and, when chosen, close the window.

        The run is its own session (screen, setsid + nohup, or a terminal window of its own), so closing this window does
        not signal it; only a run started inside the window is ever stopped by closing."""
        monitor.record_launch(name=ref.name, workflow=ref.workflow, mode=ref.mode, session=ref.session, script=ref.script,
                              state_dir=ref.state_dir, log=ref.log, outdir=ref.outdir, folder=ref.folder,
                              profile=state.profile_path or "", steps=ref.steps)
        if emit.after_launch(state) != "close":
            return
        ref.mode = ref.mode if (uses_screen or ref.mode != "screen") else "nohup"
        hints = monitor.monitor_hints(ref)
        if not self.ask_close_after_launch(hints):
            return
        self.print_hints(hints)
        host = self.wizard_host()
        if host is not None and hasattr(host, "close_after_launch"):
            host.close_after_launch()

    def ask_close_after_launch(self, hints: List[str]) -> bool:
        """Tell the user the run is going and the window is about to close; False when they pick Keep open.

        Closes by itself after a short countdown, so a launch needs no extra click. When the run ends while the
        countdown is going (or had ended before it), the window stays open and the box says so. (Tests replace this
        seam.)"""
        if self.console.mode() == "finished":
            return False
        box = QMessageBox(self)
        box.setWindowTitle("The run has started")
        box.setIcon(QMessageBox.Icon.Information)
        box.setText("The run is going in the background and does not need this window.\n\n" + "\n".join(hints[2:]))
        close_btn = box.addButton("Close this window", QMessageBox.ButtonRole.AcceptRole)
        keep_btn = box.addButton("Keep open", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(close_btn)
        box.setEscapeButton(keep_btn)
        remaining = [CLOSE_COUNTDOWN_S]
        timer = QTimer(box)

        ended = [False]

        def run_ended(*_args: Any) -> None:
            if ended[0]:
                return
            ended[0] = True
            timer.stop()
            code = self.console.exit_code
            box.setWindowTitle("The run has ended")
            box.setIcon(QMessageBox.Icon.Warning)
            box.setText("The run ended%s while this window was waiting. The window stays open so you can read the "
                        "log.\n\nSee the progress area for the reason, and the log file for details." % (
                            "" if code is None else " (exit code %d)" % code))
            close_btn.setVisible(False)
            keep_btn.setText("OK")

        def tick() -> None:
            if self.console.mode() == "finished":
                run_ended()
                return
            remaining[0] -= 1
            close_btn.setText("Close this window (%d)" % remaining[0])
            if remaining[0] <= 0:
                close_btn.click()

        self.console.finished.connect(run_ended)
        timer.timeout.connect(tick)
        timer.start(1000)
        close_btn.setText("Close this window (%d)" % remaining[0])
        try:
            box.exec()
        finally:
            timer.stop()
            try:
                self.console.finished.disconnect(run_ended)
            except (TypeError, RuntimeError):
                pass
        return box.clickedButton() is close_btn and not ended[0]

    @staticmethod
    def print_hints(lines: List[str]) -> None:
        """Write the monitor hints to the terminal the wizard was started from."""
        import sys
        if sys.stdout is None:                  # started without a terminal (desktop launcher)
            return
        try:
            sys.stdout.write("\n".join(lines) + "\n")
            sys.stdout.flush()
        except (OSError, ValueError, AttributeError):
            pass

    PREPARE_STOP_NOTE = ("Stopping a download or build is safe; starting the script again continues it. "
                         "Stop ends the script at once; if it is still going after 30 seconds, Stop offers a firmer stop.")

    PREPARE_STOP_TEXT = ("The download or build stops now. Finished steps are kept, and starting the same script again "
                         "continues from the step that was stopped. Work in the current step may be partly lost. Stop now?")

    SITE_STOP_TEXT = ("The table build stops now. Nothing is registered. Starting the script again builds the table "
                      "again. Stop now?")

    SITE_STOP_NOTE = ("Stopping is safe; starting the script again builds the table again, unless a finished table for the "
                      "same site description is already there. Building the table needs a network connection for the modern "
                      "records and usually takes a few minutes.")

    @staticmethod
    def _prepare_step_count(state: Any, folder: str) -> Optional[int]:
        """How many steps the prepare script runs (None for any other workflow, or when the steps cannot be built)."""
        if state.workflow not in ("prepare-databases", "prepare-site"):
            return None
        try:
            return len(emit.build_invocation(state, folder=folder).steps) or None
        except (emit.EmitError, ValueError, OSError):
            return None

    # ------------------------------------------------------------------ after a prepare chain

    def _reset_handoff(self) -> None:
        self._handoff_selection = None
        self._handoff_table = None
        self.handoff_button.setVisible(False)
        self.table_button.setVisible(False)
        self.registered_label.setVisible(False)
        self.registered_label.setText("")

    @staticmethod
    def _capture_prepare(state: Any, folder: str) -> dict:
        """What the follow-up needs, read from the state at the moment the chain starts (the page stays editable)."""
        info: dict = {"workflow": state.workflow}
        if state.workflow == "prepare-site":
            try:
                spec = emit.site_spec(state, folder)
            except (emit.EmitError, ValueError, TypeError):
                return info
            name = spec.name or state.name
            info["site"] = (sitegeo.output_paths(folder, name)["table"], sitegeo.registry_id(name), sitegeo.registry_note(spec))
        elif state.workflow == "prepare-databases":
            info["roots"] = [os.path.expanduser(str(state.options.get(i)))
                             for i in ("prepare.outdir", "prepare.taxonomy-outdir", "prepare.db-dir") if state.options.get(i)]
        return info

    def _after_prepare(self, code: int) -> None:
        """When a preparation script finished cleanly: make sure its products are registered and offer the next run."""
        state = self._state
        if code != 0 or state is None:
            return
        captured = getattr(self, "_prepare_capture", None) or self._capture_prepare(state, self.folder_path())
        if captured.get("workflow") == "prepare-site":
            self._after_site(captured)
            return
        if captured.get("workflow") != "prepare-databases":
            return
        roots = list(captured.get("roots") or [])
        rescan = "registry was not updated" in self.console.log_text()
        since = getattr(self, "_prepare_started", None)

        def work() -> Any:
            found = pagecore.fresh_database_set(roots, rescan, since)
            try:                                       # remember the new paths for the next wizard start; never fails the step
                from fillet.wizard import userconfig
                if not userconfig.sandboxed():
                    userconfig.update_from_registry(found[0])
            except Exception:
                pass
            return found

        self._tasks.submit("prepare-registry", work, self._on_prepare_registered)

    def _on_prepare_registered(self, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.registered_label.setText("The databases were built, but the registry could not be read: %s" % error)
            self.registered_label.setVisible(True)
            return
        entries, combo = result
        text = pagecore.describe_database_set(entries)
        if not text:
            text = "No database was registered; scan the folders from the Databases page to register them."
        self.registered_label.setText(text)
        self.registered_label.setVisible(True)
        if combo is not None:
            from fillet.wizard import dbchoice
            self._handoff_selection = dbchoice.select(
                entries, nt=combo.nt.id if combo.nt else None, taxonomy=combo.taxonomy.id if combo.taxonomy else None,
                kraken=combo.kraken.id if combo.kraken else None)
            self.handoff_button.setVisible(True)
        host = self.wizard_host()
        if host is not None and hasattr(host, "invalidate_page_cache"):
            host.invalidate_page_cache()               # the Databases page reads the registry again when next shown

    def _after_site(self, captured: dict) -> None:
        """The site table was built: count its taxa, register it (a failure is only a note) and offer to use it.

        *captured* holds the table path, registry id and note read when the build started, so edits made while it
        ran do not change what is registered."""
        site = captured.get("site")
        if not site:
            return
        table, registry_id, note = site

        def work() -> Any:
            return pagecore.register_site_table(table, registry_id, note)

        self._tasks.submit("site-registry", work, lambda result, error: self._on_site_registered(table, result, error))

    def _on_site_registered(self, table: str, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.registered_label.setText("The table was built, but it could not be checked: %s" % error)
            self.registered_label.setVisible(True)
            return
        taxa, entry_id, problem = result
        if taxa == 0:
            self.registered_label.setText("The table has no taxa, so it was not registered and cannot be used. Check the site, "
                                          "the age, the organism groups and the record sources.")
            self.registered_label.setVisible(True)
            return
        text = "Site table ready with %d taxa: %s." % (taxa, table)
        text += (" Registered as %s." % entry_id) if entry_id else (" It was not registered (%s)." % problem)
        self.registered_label.setText(text)
        self.registered_label.setVisible(True)
        self._handoff_table = table
        self.table_button.setVisible(True)
        host = self.wizard_host()
        if host is not None and hasattr(host, "invalidate_page_cache"):
            host.invalidate_page_cache()               # the Plausibility page offers registered tables when next shown

    def start_run_with_table(self) -> bool:
        host = self.wizard_host()
        table = self._handoff_table
        if host is None or not table or not hasattr(host, "start_run_with_table"):
            return False
        return bool(host.start_run_with_table(table))

    def start_run_with_databases(self) -> bool:
        host = self.wizard_host()
        selection = self._handoff_selection
        if host is None or selection is None or not hasattr(host, "start_run_with_databases"):
            return False
        return bool(host.start_run_with_databases(selection))

    def _start_background(self, script: str, flag: str, mode: str, sdir: str, log: str, outdir: str, note: str = "") -> bool:
        try:
            proc = runctl.run(["bash", script, flag], capture_output=True, text=True, timeout=START_TIMEOUT_S, check=False)
        except Exception as exc:     # noqa: BLE001 - timeouts and a missing bash are reported, not raised
            self.notify("Cannot start", "The launch script could not be started: %s" % exc)
            return False
        for line in ((proc.stdout or "") + (proc.stderr or "")).splitlines():
            self.console.feed_line(line)
        if proc.returncode != 0:
            self.notify("The run did not start", "The launch script reported a problem (exit code %s); see the console." % proc.returncode)
            return False
        if note:
            self.console.feed_line(note)
        self.console.attach_run(state_dir=sdir, script=script, mode=mode, log_path=log, outdir=outdir)
        return True

    def _start_terminal(self, script: str, emulator: Optional[str], sdir: str, log: str, outdir: str) -> bool:
        import subprocess
        try:
            argv = launch.terminal_launch_argv(script, emulator)
            runctl.popen(argv, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                         start_new_session=True)
        except (OSError, emit.EmitError) as exc:
            self.notify("Cannot open a terminal", str(exc))
            return False
        self.console.feed_line("Opened a terminal window running: bash %s --foreground" % script)
        self.console.attach_run(state_dir=sdir, script=script, mode="foreground", log_path=log, outdir=outdir)
        return True

    def _schedule_monitor(self, session: str, log: str, outdir: str, workflow: str, *, uses_screen: bool) -> None:
        lines = runctl.monitor_commands(session, log, outdir, workflow, uses_screen=uses_screen)
        self._monitor_pending = ("Monitor:  " + "   ·   ".join(lines), log)
        if self.monitor_delay_ms <= 0:
            self._show_monitor()
        else:
            self._monitor_timer.start(self.monitor_delay_ms)      # a child timer: it dies with the page

    def _show_monitor(self) -> None:
        if self._monitor_pending is None:
            return
        text, log = self._monitor_pending
        self._monitor_pending = None
        self.monitor_label.setText(text)
        head = runctl.head_text(log)
        if head and self.console.log_text().strip() == "":
            for line in head.splitlines():
                self.console.feed_line(line)

    def monitor_text(self) -> str:
        return self.monitor_label.text()


def _shell(path: str) -> str:
    import shlex
    return shlex.quote(path)
