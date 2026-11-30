"""Start a plausibility build the way the user chose: in this window, or handed to the terminal.

``start_build(page, build)`` is what the Plausibility page and the Site page call instead of opening the progress screen
directly. It asks how to run (the progress screen in this window, or a detached screen / nohup job with a note written when
it finishes), shows the reminder for that way, and then starts the build. Nothing here ever starts a Fillet run.

The page passed in must offer ``open_build_screen(build)`` (the in-window way); ``wizard()`` is used to save the restore
point a handed-off build records, so ``fillet wizard --resume`` can bring the user back to the Plausibility page.
"""
from __future__ import annotations

import os
import sys
from typing import Any, Callable, Dict, Optional

from fillet.wizard import monitor, plaushandoff, prelaunch, runctl

from .widgets import prelaunch_dialog

START_TIMEOUT_S = 30


def restore_point(wizard: Any, build: Any) -> Dict[str, str]:
    """Save the wizard's settings next to the build so they can be restored later; ``{"profile", "draft", "page"}``.

    The profile path is the one the settings were last saved to (empty when never saved); the draft is a copy of the
    settings as they are now. A problem here only loses the draft, never the build."""
    profile = str(getattr(getattr(wizard, "state", None), "profile_path", "") or "")
    draft = ""
    if wizard is None or getattr(wizard, "state", None) is None:
        return plaushandoff.resume_record(profile, "")
    try:
        from fillet.wizard import drafts
        root = os.path.join(build.state_dir, plaushandoff.RESUME_DIR)
        session = drafts.DraftSession(root, "wizard")
        fossil = wizard._fossil_sheet() if hasattr(wizard, "_fossil_sheet") else None
        if drafts.write_state(session, wizard.state, sheet=getattr(wizard, "sheet", None), fossil=fossil,
                              page_key=plaushandoff.RESUME_PAGE, kind="save"):
            draft = str(session.dir)
        elif os.path.isfile(os.path.join(session.dir, "manifest.json")):
            draft = str(session.dir)
        session.close(clean=True)
    except Exception:                                   # noqa: BLE001 - the draft is a convenience
        draft = ""
    return plaushandoff.resume_record(profile, draft)


def _print_lines(lines: list) -> None:
    if sys.stdout is None:
        return
    try:
        sys.stdout.write("\n".join(lines) + "\n")
        sys.stdout.flush()
    except (OSError, ValueError, AttributeError):
        pass


def start_build(page: Any, build: Any, *, what: str = "", status: Optional[Callable[[str], Any]] = None) -> bool:
    """Ask how to run, remind, then start *build*. Returns False when cancelled or when it could not be started."""
    say = status or (lambda _text: None)
    choice = prelaunch_dialog.ask_launch_model(page, what)
    if choice is None:
        return False
    if choice.model != prelaunch_dialog.MODEL_TERMINAL:
        reminder = prelaunch.reminder_for(prelaunch.TASK_PLAUSIBILITY, "window", what=what)
        if not prelaunch_dialog.ask_reminder(page, reminder):
            return False
        return bool(page.open_build_screen(build))
    return _hand_off(page, build, choice, what, say)


def _hand_off(page: Any, build: Any, choice: Any, what: str, say: Callable[[str], Any]) -> bool:
    session = plaushandoff.session_name(build)
    in_use = runctl.session_in_use(session)
    if in_use:
        say("A screen session named %s already exists, so nothing was started. Attach with: screen -r %s" % (session, session))
        return False
    uses_screen = in_use is not None
    script = plaushandoff.script_path(build)
    method = "screen" if uses_screen else "nohup"
    reminder = prelaunch.reminder_for(
        prelaunch.TASK_PLAUSIBILITY, method, command=plaushandoff.launch_command(script, method), session=session,
        log=build.log_path, state_dir=build.state_dir, uses_screen=uses_screen, what=what)
    if not prelaunch_dialog.ask_reminder(page, reminder):
        return False
    wizard = page.wizard() if hasattr(page, "wizard") else None
    resume = restore_point(wizard, build)
    try:
        script = plaushandoff.write_script(build, python=sys.executable, resume=resume, offer_reopen=choice.offer_reopen)
    except OSError as exc:
        say("The launch script could not be written: %s" % exc)
        return False
    try:
        proc = runctl.run(["bash", script, "--screen" if uses_screen else "--nohup"], capture_output=True, text=True,
                          timeout=START_TIMEOUT_S, check=False)
    except Exception as exc:                            # noqa: BLE001 - timeouts and a missing bash are reported, not raised
        say("The build could not be started: %s" % exc)
        return False
    if proc.returncode != 0:
        say("The build did not start (exit code %s): %s" % (proc.returncode, ((proc.stderr or "") + (proc.stdout or "")).strip()))
        return False
    ref = monitor.RunRef(name=os.path.basename(build.state_dir), workflow="prepare-site", state_dir=build.state_dir,
                         script=script, log=build.log_path, outdir=build.folder, folder=build.folder,
                         mode="screen" if uses_screen else "nohup", session=session)
    monitor.record_launch(name=ref.name, workflow=ref.workflow, mode=ref.mode, session=ref.session, script=ref.script,
                          state_dir=ref.state_dir, log=ref.log, outdir=ref.outdir, folder=ref.folder,
                          profile=resume.get("profile", ""))
    hints = monitor.monitor_hints(ref)
    _print_lines(hints)
    say("Handed to the terminal. Follow it with: %s. When it finishes the terminal prints: fillet wizard --resume <marker>." % (
        ("screen -r %s" % session) if uses_screen else ("tail -f %s" % build.log_path)))
    return True
