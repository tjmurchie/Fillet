"""The reminder shown before the wizard starts a run, a database build or a plausibility build.

``ask_reminder(parent, reminder)`` returns True when the task should go ahead: the user pressed Continue, or turned the
reminder off for this kind of task earlier. The text comes from :mod:`fillet.wizard.prelaunch`. The per-task choice is the
setting ``launchWizard/remind/<task>`` (true while the reminder is wanted, which is the default). Tests replace
``ask_reminder`` (see ``tests/conftest.py``).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional

from qtpy.QtCore import QSettings, Qt
from qtpy.QtWidgets import (QApplication, QCheckBox, QDialog, QFrame, QGridLayout, QHBoxLayout, QLabel, QLineEdit,
                            QPlainTextEdit, QPushButton, QRadioButton, QScrollArea, QVBoxLayout, QWidget)

from fillet.wizard import prelaunch


def _settings() -> QSettings:
    return QSettings("TackleBox", "Fillet")


def wanted(task: str, settings: Optional[QSettings] = None) -> bool:
    """True while the reminder for *task* should be shown (the default)."""
    s = settings or _settings()
    return str(s.value(prelaunch.SETTINGS_KEY % task, True)).lower() not in ("false", "0")


def set_wanted(task: str, value: bool, settings: Optional[QSettings] = None) -> None:
    s = settings or _settings()
    s.setValue(prelaunch.SETTINGS_KEY % task, bool(value))
    s.sync()


class ReminderDialog(QDialog):
    def __init__(self, reminder: "prelaunch.Reminder", parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.reminder = reminder
        self.setWindowTitle(reminder.title)
        self.setModal(True)
        self.resize(780, 520)
        lay = QVBoxLayout(self)
        # The text sits in a scroll area, so a long reminder is scrolled instead of clipped.
        self.text_label = QLabel("\n\n".join(reminder.lines))
        self.text_label.setWordWrap(True)
        self.text_label.setTextFormat(Qt.TextFormat.PlainText)
        self.text_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.text_label.setAccessibleName("Reminder")
        self.text_label.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignLeft)
        self.text_area = QScrollArea()
        self.text_area.setWidgetResizable(True)
        self.text_area.setFrameShape(QFrame.Shape.NoFrame)
        self.text_area.setWidget(self.text_label)
        lay.addWidget(self.text_area, 1)
        self.command_edit: Optional[QPlainTextEdit] = None
        self.copy_button: Optional[QPushButton] = None
        if reminder.command:
            self.command_edit = QPlainTextEdit(reminder.command)
            self.command_edit.setReadOnly(True)
            self.command_edit.setMaximumHeight(60)
            self.command_edit.setLineWrapMode(QPlainTextEdit.LineWrapMode.WidgetWidth)
            self.command_edit.setAccessibleName("Command line")
            lay.addWidget(self.command_edit)
            self.copy_button = QPushButton("Copy command")
            self.copy_button.setAutoDefault(False)
            self.copy_button.setToolTip("Copy the command line to the clipboard so you can run it in a terminal yourself.")
            self.copy_button.clicked.connect(lambda _c=False: QApplication.clipboard().setText(reminder.command))
            lay.addWidget(self.copy_button, 0, Qt.AlignmentFlag.AlignLeft)
        self.command_rows = []
        if reminder.commands:
            grid = QGridLayout()
            grid.setColumnStretch(1, 1)
            for r, (label, command) in enumerate(reminder.commands):
                name = QLabel(label)
                edit = QLineEdit(command)
                edit.setReadOnly(True)
                edit.setCursorPosition(0)
                edit.setAccessibleName(label)
                edit.setToolTip("%s: select the text or press Copy" % label)
                copy = QPushButton("Copy")
                copy.setAutoDefault(False)
                copy.clicked.connect(lambda _c=False, c=command: QApplication.clipboard().setText(c))
                for c, w in enumerate((name, edit, copy)):
                    grid.addWidget(w, r, c)
                self.command_rows.append({"label": name, "edit": edit, "copy": copy, "command": command})
            lay.addLayout(grid)
        self.warning_label = QLabel("\n".join("Warning: " + w for w in reminder.warnings))
        self.warning_label.setWordWrap(True)
        self.warning_label.setTextFormat(Qt.TextFormat.PlainText)
        self.warning_label.setProperty("role", "warn")
        self.warning_label.setVisible(bool(reminder.warnings))
        lay.addWidget(self.warning_label)
        self.dont_show = QCheckBox(reminder.checkbox_text)
        self.dont_show.setToolTip("Stop showing this reminder before every %s. You can turn it back on by clearing the "
                                  "setting launchWizard/remind/%s." % (prelaunch.TASK_NAMES[reminder.task], reminder.task))
        lay.addWidget(self.dont_show)
        row = QHBoxLayout()
        row.addStretch(1)
        self.cancel_button = QPushButton("Cancel")
        self.continue_button = QPushButton("Continue")
        self.cancel_button.setToolTip("Do not start; nothing has been started yet.")
        self.continue_button.setToolTip("Start now.")
        self.continue_button.setDefault(True)
        self.cancel_button.clicked.connect(self.reject)
        self.continue_button.clicked.connect(self.accept)
        row.addWidget(self.cancel_button)
        row.addWidget(self.continue_button)
        lay.addLayout(row)

    def dont_show_again(self) -> bool:
        return self.dont_show.isChecked()


MODEL_WINDOW, MODEL_TERMINAL = "window", "terminal"
MODEL_KEY = "launchWizard/plausibility/launch_model"
OFFER_KEY = "launchWizard/plausibility/offer_reopen"


@dataclass
class LaunchChoice:
    model: str = MODEL_WINDOW        # "window" (progress screen in this window) | "terminal" (detached screen/nohup)
    offer_reopen: bool = False       # terminal only: ask to reopen the wizard when the build has finished


class LaunchModelDialog(QDialog):
    """How to run a plausibility build: here with a progress screen, or handed to the terminal."""

    def __init__(self, parent: Optional[QWidget] = None, *, model: str = MODEL_WINDOW, offer: bool = False,
                 what: str = "") -> None:
        super().__init__(parent)
        self.setWindowTitle("How should the table be built?")
        self.setModal(True)
        lay = QVBoxLayout(self)
        intro = QLabel("Building %s%s." % ("the plausibility table", (" for " + what) if what else ""))
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.window_radio = QRadioButton("Run in this window (shows progress)")
        self.window_radio.setToolTip("Builds the table as a separate process and follows it here with a progress screen. Best "
                                     "for short builds; closing the wizard leaves the build running but its table is then not "
                                     "registered for you.")
        self.terminal_radio = QRadioButton("Hand off to the terminal (screen or nohup)")
        self.terminal_radio.setToolTip("Starts the build the way a Fillet run is started, in a screen session or with nohup. "
                                       "It keeps running after the wizard closes and writes a note when it finishes.")
        lay.addWidget(self.window_radio)
        lay.addWidget(self.terminal_radio)
        self.offer_box = QCheckBox("Offer to reopen the wizard when it finishes")
        self.offer_box.setToolTip("When the build ends, the terminal asks whether to reopen the wizard (only when a display "
                                  "is available and you are at that terminal). It never starts a run.")
        lay.addWidget(self.offer_box)
        row = QHBoxLayout()
        row.addStretch(1)
        self.cancel_button = QPushButton("Cancel")
        self.continue_button = QPushButton("Continue")
        self.cancel_button.setToolTip("Do not build now.")
        self.continue_button.setToolTip("Go on with the chosen way.")
        self.continue_button.setDefault(True)
        self.cancel_button.clicked.connect(self.reject)
        self.continue_button.clicked.connect(self.accept)
        row.addWidget(self.cancel_button)
        row.addWidget(self.continue_button)
        lay.addLayout(row)
        self.window_radio.toggled.connect(lambda _c=False: self._sync())
        (self.terminal_radio if model == MODEL_TERMINAL else self.window_radio).setChecked(True)
        self.offer_box.setChecked(bool(offer))
        self._sync()

    def _sync(self) -> None:
        self.offer_box.setEnabled(self.terminal_radio.isChecked())

    def choice(self) -> LaunchChoice:
        terminal = self.terminal_radio.isChecked()
        return LaunchChoice(MODEL_TERMINAL if terminal else MODEL_WINDOW, bool(terminal and self.offer_box.isChecked()))


def ask_launch_model_real(parent: Any, what: str = "", settings: Optional[QSettings] = None) -> Optional[LaunchChoice]:
    """Ask how to build; None when cancelled. The last choice is remembered and preselected."""
    s = settings or _settings()
    model = str(s.value(MODEL_KEY, MODEL_WINDOW))
    offer = str(s.value(OFFER_KEY, False)).lower() in ("true", "1")
    dialog = LaunchModelDialog(parent if isinstance(parent, QWidget) else None, model=model, offer=offer, what=what)
    if dialog.exec() != QDialog.DialogCode.Accepted:
        return None
    choice = dialog.choice()
    s.setValue(MODEL_KEY, choice.model)
    s.setValue(OFFER_KEY, choice.offer_reopen)
    s.sync()
    return choice


def ask_launch_model(parent: Any, what: str = "") -> Optional[LaunchChoice]:
    """The seam the pages call; tests replace it (the default stub answers 'run in this window')."""
    return ask_launch_model_real(parent, what)


def ask_reminder_real(parent: Any, reminder: "prelaunch.Reminder", settings: Optional[QSettings] = None) -> bool:
    """Show the reminder (unless turned off for its task); True when the task should go ahead."""
    if not wanted(reminder.task, settings):
        return True
    dialog = ReminderDialog(reminder, parent if isinstance(parent, QWidget) else None)
    accepted = dialog.exec() == QDialog.DialogCode.Accepted
    if accepted and dialog.dont_show_again():
        set_wanted(reminder.task, False, settings)
    return accepted


def ask_reminder(parent: Any, reminder: "prelaunch.Reminder") -> bool:
    """The seam the pages call; tests replace it."""
    return ask_reminder_real(parent, reminder)
