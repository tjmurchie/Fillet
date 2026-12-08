"""The text of the reminder shown before the wizard starts anything long (no Qt).

Three kinds of task are told apart: ``run`` (a Fillet run), ``database`` (downloading or building databases) and
``plausibility`` (building a plausibility table). A task is started in one of two ways:

* handed to the terminal (screen, nohup or a terminal window): the reminder gives the exact command line, how to reattach
  and that the job goes on after the window closes;
* inside the window: the reminder warns how long it takes and what closing the window does.

``reminder_for`` only builds text. The window that shows it and the per-task "do not show this again" setting live in
``fillet.gui.launch_wizard.widgets.prelaunch_dialog``; the setting is ``launchWizard/remind/<task>``.
"""
from __future__ import annotations

import os
import shlex
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

TASK_RUN, TASK_DATABASE, TASK_PLAUSIBILITY = "run", "database", "plausibility"
TASKS = (TASK_RUN, TASK_DATABASE, TASK_PLAUSIBILITY)
SETTINGS_KEY = "launchWizard/remind/%s"
TASK_NAMES = {TASK_RUN: "Fillet run", TASK_DATABASE: "database set-up", TASK_PLAUSIBILITY: "plausibility table build"}
TASK_PLURAL = {TASK_RUN: "Fillet runs", TASK_DATABASE: "database set-ups", TASK_PLAUSIBILITY: "plausibility table builds"}
DETACHED_METHODS = ("screen", "nohup", "terminal")
DURATIONS = {
    TASK_PLAUSIBILITY: "A plausibility table build takes from a few minutes to an hour or more, depending on the size of the "
                       "area, the number of organism groups and the speed of the network.",
    TASK_DATABASE: "Database set-up takes a day or more for the NT download and the screening database build; the taxonomy "
                   "alone takes minutes.",
    TASK_RUN: "A Fillet run takes hours to days per batch, depending on the number and size of the libraries and on this computer.",
}


@dataclass
class Reminder:
    task: str
    title: str
    detached: bool
    lines: List[str] = field(default_factory=list)
    command: str = ""
    warnings: List[str] = field(default_factory=list)
    commands: List[tuple] = field(default_factory=list)      # (label, command) pairs from command_list, for the dialog

    @property
    def setting_key(self) -> str:
        return SETTINGS_KEY % self.task

    @property
    def checkbox_text(self) -> str:
        return "Don't show this again for %s" % TASK_PLURAL.get(self.task, self.task)

    def text(self) -> str:
        parts = list(self.lines)
        if self.command:
            parts.append("Command: " + self.command)
        parts.extend("Warning: " + w for w in self.warnings)
        return "\n".join(parts)


def is_detached(method: str) -> bool:
    return method in DETACHED_METHODS


def reminder_for(task: str, method: str, *, command: str = "", session: str = "", log: str = "", state_dir: str = "",
                 uses_screen: bool = True, warnings: Sequence[str] = (), what: str = "") -> Reminder:
    """Build the reminder of *task* started with *method*. *command* is the exact command line the wizard runs (for a
    handed-off job); *what* names the thing being started (a run name, a table name)."""
    if task not in TASKS:
        raise ValueError("unknown task %r" % (task,))
    detached = is_detached(method)
    noun = TASK_NAMES[task]
    title = "Start the %s?" % noun
    lines: List[str] = []
    label = (" %s" % what) if what else ""
    if detached:
        lines.append("The %s%s is handed to the terminal; it keeps running after this window closes." % (noun, label))
        if command:
            lines.append("The command line that starts it is shown below. You can also run it yourself in any terminal.")
        if method == "terminal":
            lines.append("It runs in a new terminal window. Closing that terminal window stops it, so leave it open.")
        if method == "screen" and uses_screen and session:
            lines.append("Reattach: screen -r %s     (leave it running again with Ctrl+A, then D)" % shlex.quote(session))
        if log:
            lines.append("Follow the log: tail -f %s" % shlex.quote(log))
        if state_dir:
            lines.append("Follow progress in a window: fillet wizard --monitor %s" % shlex.quote(state_dir))
        lines.append(DURATIONS[task])
    else:
        lines.append("The %s%s runs inside this window." % (noun, label))
        lines.append(DURATIONS[task])
        if task == TASK_RUN:
            lines.append("Closing this window stops the run (the window asks first). Finished stages are kept, and starting "
                         "the same run again resumes it when resume is on. To keep it going after the window closes, hand it "
                         "to the terminal (screen) instead.")
        elif task == TASK_PLAUSIBILITY:
            lines.append("The build is its own process, so closing this window does not stop it, but the finished table is "
                         "then not registered or selected for you. To let it finish unattended and offer to reopen the "
                         "wizard when done, hand it to the terminal instead.")
        else:
            lines.append("Closing this window may stop the job. Hand it to the terminal (screen) so it survives.")
    return Reminder(task=task, title=title, detached=detached, lines=lines, command=command, warnings=list(warnings))


# ------------------------------------------------------------------------------------------ the commands of a saved run

START_FLAGS = {"screen": "--screen", "nohup": "--nohup", "terminal": "--foreground", "foreground": "--foreground",
               "none": "--screen"}


def command_list(state, folder: str, method: str = "screen") -> List["tuple[str, str]"]:
    """The commands that start and follow a saved run as ``(label, command)`` pairs (no Qt, nothing is run).

    Built from the same helpers the reminder and the README use (``runctl.script_path_for``, ``runctl.console_log_path``,
    ``runctl.state_dir`` and ``emit.session_name``), so the page, the reminder and the README cannot disagree."""
    from . import emit, runctl

    name = emit.safe_name(state.name)
    workflow = state.workflow
    script = runctl.script_path_for(folder, name, workflow)
    outdir = str(state.options.get("outdir") or "")
    log = runctl.console_log_path(outdir, folder, name, workflow) if (outdir or workflow.startswith("prepare-")) else ""
    sdir = runctl.state_dir(folder, name)
    session = emit.session_name(state)
    q = shlex.quote
    shown = method if method in START_FLAGS else "screen"
    flag = START_FLAGS[shown]
    out: List[tuple] = []
    start_label = {"screen": "Start (background screen)", "nohup": "Start (background nohup)",
                   "terminal": "Start (terminal window)", "foreground": "Start (in a terminal)",
                   "none": "Start later (background screen)"}[shown]
    out.append((start_label, "bash %s %s" % (q(script), flag)))
    out.append(("Show the command only", "bash %s --print" % q(script)))
    if shown in ("screen", "none"):
        out.append(("Reattach", "screen -r %s" % q(session)))
    if log:
        out.append(("Follow the log", "tail -f %s" % q(log)))
    out.append(("Progress window", "fillet wizard --monitor %s" % q(sdir)))
    if workflow == "batch" and outdir:
        out.append(("Progress summary", "fillet batch-status --outdir %s" % q(outdir)))
    if not workflow.startswith("prepare-"):
        # always the file Save will write for THIS folder + name (state.profile_path can be stale after a change)
        profile = os.path.join(os.path.abspath(folder), "%s.fillet_run.toml" % name)
        out.append(("Run from the profile", "fillet run --profile %s" % q(profile)))
    from . import simgrade
    if simgrade.is_blind(state):
        out.append(("Grade the blind simulation later (after the run)", simgrade.score_command(state)))
    return out


def commands_text(commands: Sequence["tuple[str, str]"]) -> str:
    """``# label`` then the command, one block per command (what Copy all commands and Save commands write)."""
    return "\n\n".join("# %s\n%s" % (label, command) for label, command in commands) + "\n"


def default_commands_filename(name: str) -> str:
    from . import emit
    return "%s.commands.txt" % emit.safe_name(name)
