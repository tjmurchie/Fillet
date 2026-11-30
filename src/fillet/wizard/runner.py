"""``fillet run`` and ``fillet wizard``: the command-line front doors of the launch wizard.

``fillet run --profile P [--profile Q ...]`` loads each profile, validates it with the same
:func:`fillet.wizard.validate.validate` the wizard window uses, and then either reports (``--check``),
prints the command (``--print-command``), writes the generated files (``--emit``) or runs the
workflow in this process through ``fillet.cli.main``. Several profiles run one after the other and
the sequence stops at the first failure.

Exit codes: 0 success; 1 an error was found (or the run itself failed); 2 only warnings were found
and ``--strict`` was given, or the request cannot be served (for example running a database
preparation profile in-process).
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
from typing import Callable, List, Optional, Sequence, TextIO

from .emit import EmitError, build_invocation, resolve_placeholders, resolve_thread_percent, shell_command_text
from .issues import ALL_TIERS, Report
from .profile import ProfileError, load_profile
from .state import WizardState
from .validate import validate

GUI_MODULE = "fillet.gui.launch_wizard"
GUI_UNAVAILABLE = "GUI not available in this build"
GUI_NEEDS_QT = (
    "The launch wizard window needs the optional GUI packages (PyQt and qtpy), which are not installed in this "
    "Python. Install them with `pip install fillet[gui]`, or use the terminal version, which needs nothing extra: "
    "`fillet wizard --text`."
)


NO_DISPLAY = (
    "No display was found (neither DISPLAY nor WAYLAND_DISPLAY is set), so the wizard window cannot open. Use the terminal "
    "version, `fillet wizard --text`, or connect with a display, for example `ssh -X` or X2Go."
)


def display_missing(environ: Optional[dict] = None, platform: Optional[str] = None) -> bool:
    """True on Linux when no display is set and no Qt platform was chosen (offscreen and similar need no display)."""
    env = os.environ if environ is None else environ
    if not (platform or sys.platform).startswith("linux"):
        return False
    if (env.get("QT_QPA_PLATFORM") or "").strip():
        return False
    return not ((env.get("DISPLAY") or "").strip() or (env.get("WAYLAND_DISPLAY") or "").strip())


def parse_tiers(text: str) -> List[str]:
    tiers = [t.strip() for t in str(text).split(",") if t.strip()]
    bad = [t for t in tiers if t not in ALL_TIERS]
    if bad or not tiers:
        raise ValueError("--tiers takes a comma-separated subset of %s (got %r)" % (",".join(ALL_TIERS), text))
    return tiers


def load_state(path: str, err: TextIO) -> Optional[WizardState]:
    """Load a profile; print the problem and return None when it cannot be used."""
    try:
        return load_profile(path)
    except ProfileError as exc:
        print("Error: %s" % exc, file=err)
        return None


def command_text(state: WizardState, *, force_yes: Optional[bool] = None, folder: Optional[str] = None) -> str:
    """What ``--print-command`` prints: the shell command, then the config file it needs (if any)."""
    inv = build_invocation(state, folder=folder, force_yes=force_yes)
    text = shell_command_text(inv)
    if inv.config_toml is not None:
        text += "\n\n# config file: %s\n%s" % (inv.config_path, inv.config_toml.rstrip("\n"))
    return text


def check_state(state: WizardState, tiers: Sequence[str]) -> Report:
    return validate(state, tiers=tiers)


def _print_report(report: Report, out: TextIO) -> None:
    print(report.format(), file=out)


def plausibility_setup_text(state: WizardState) -> str:
    """The plausibility setup checks (the same ones the wizard shows), or '' when they do not apply. Never raises.

    The GBIF probe is one bounded request; set FILLET_WIZARD_NO_NETWORK_PROBE=1 to skip it."""
    if getattr(state, "workflow", "") not in ("batch", "metagenome"):
        return ""
    try:
        from . import plauscheck
        checks = plauscheck.checks_for(state, probe=plauscheck.default_network_probe)
        # Quiet when everything is fine (stderr stays empty); the full list is on the Review page and in `fillet wizard --text`.
        return plauscheck.report_text(checks) if plauscheck.trouble(checks) else ""
    except Exception as exc:                            # noqa: BLE001 - a probe problem never fails the check
        return "Plausibility setup: could not be checked (%s: %s)" % (type(exc).__name__, exc)


def _print_plausibility_setup(state: WizardState, out: TextIO) -> None:
    text = plausibility_setup_text(state)
    if text:
        print(text, file=out)


def _write_config(state: WizardState, folder: Optional[str]) -> Optional[str]:
    """Write the ``--config`` TOML the command needs (if any); returns its path."""
    inv = build_invocation(state, folder=folder)
    if inv.config_toml is None or inv.config_path is None:
        return None
    os.makedirs(os.path.dirname(inv.config_path), exist_ok=True)
    with open(inv.config_path, "w", encoding="utf-8") as fh:
        fh.write(inv.config_toml)
    return inv.config_path


def in_process_argv(state: WizardState, *, yes: bool, cpu_count: Optional[int] = None,
                    folder: Optional[str] = None) -> List[str]:
    """Arguments for ``fillet.cli.main`` with the thread placeholder resolved on this computer.

    *folder* must be the same folder :func:`_write_config` wrote the ``--config`` file into.
    """
    inv = build_invocation(state, folder=folder, force_yes=bool(yes))
    threads = None
    if inv.uses_thread_placeholder:
        percent = int(str(inv.threads_intent).rstrip("%"))
        threads = resolve_thread_percent(percent, cpu_count or os.cpu_count() or 1)
    return resolve_placeholders(inv.cli_args, threads=threads)


def run_one(state: WizardState, args: argparse.Namespace, tiers: Sequence[str], out: TextIO, err: TextIO,
            main: Optional[Callable[[Sequence[str]], int]] = None) -> int:
    """Handle one profile according to the flags; returns the exit code."""
    label = state.profile_path or state.name
    if args.print_command:
        try:
            print(command_text(state, force_yes=True if args.yes else None), file=out)
        except EmitError as exc:
            print("Error: %s" % exc, file=err)
            return 1
        return 0
    report = check_state(state, tiers)
    if args.check:
        _print_report(report, out)
        _print_plausibility_setup(state, err)       # stderr: stdout stays identical to the window's report (parity tests)
        if report.errors:
            return 1
        if report.warnings and args.strict:
            return 2
        return 0
    if args.emit:
        if report.errors:
            _print_report(report, out)
            print("Not writing files: fix the errors above first.", file=err)
            return 1
        if report.warnings:
            _print_report(report, out)
            if args.strict:
                print("Not writing files: warnings were found and --strict was given.", file=err)
                return 2
        from .launch import write_artifacts
        folder = args.folder or (os.path.dirname(os.path.abspath(state.profile_path)) if state.profile_path else None)
        drifted = any(i.code == "DEFAULTS_CHANGED" for i in report.warnings)
        try:
            written = write_artifacts(state, folder or os.getcwd(), keep_defaults_sha256=drifted, on_collision="rename")
        except (EmitError, ProfileError, OSError) as exc:
            print("Error: %s" % exc, file=err)
            return 1
        for path in written:
            print(path, file=out)
        if drifted:
            print("Note: the default-settings fingerprint saved in the profile was kept, so the changed-defaults "
                  "warning will appear again until you review the settings and re-save the profile in the wizard.",
                  file=err)
        return 0
    # run in this process
    if state.workflow in ("prepare-databases", "prepare-site"):
        kind = "site" if state.workflow == "prepare-site" else "database-preparation"
        print("Error: %s is a %s profile; run the generated script instead "
              "(`fillet run --profile %s --emit` writes it)." % (label, kind, label), file=err)
        return 2
    if report.errors:
        _print_report(report, out)
        print("Not running %s: fix the errors above first." % label, file=err)
        return 1
    if report.warnings:
        _print_report(report, out)
        if args.strict:
            print("Not running %s: warnings were found and --strict was given." % label, file=err)
            return 2
    try:
        config = _write_config(state, args.folder)
        argv = in_process_argv(state, yes=args.yes, folder=args.folder)
    except (EmitError, OSError) as exc:
        print("Error: %s" % exc, file=err)
        return 1
    if config:
        print("Wrote %s" % config, file=out)
    if main is None:
        from fillet import cli
        main = cli.main
    try:
        code = main(argv)
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else (0 if exc.code is None else 1)
    return int(code or 0)


def run_main(args: argparse.Namespace, *, out: Optional[TextIO] = None, err: Optional[TextIO] = None,
             main: Optional[Callable[[Sequence[str]], int]] = None) -> int:
    """Entry point for ``fillet run``."""
    out = out or sys.stdout
    err = err or sys.stderr
    try:
        tiers = parse_tiers(args.tiers)
    except ValueError as exc:
        print("Error: %s" % exc, file=err)
        return 1
    for path in args.profile:
        state = load_state(path, err)
        if state is None:
            return 1
        if len(args.profile) > 1:
            print("== %s ==" % path, file=out)
        code = run_one(state, args, tiers, out, err, main)
        if code != 0:
            return code
    return 0


def wizard_main(args: argparse.Namespace, *, out: Optional[TextIO] = None, err: Optional[TextIO] = None,
                stdin: Optional[TextIO] = None) -> int:
    """Entry point for ``fillet wizard [PROFILE] [--text]``."""
    out = out or sys.stdout
    err = err or sys.stderr
    if getattr(args, "monitor", None) is not None:
        if getattr(args, "resume", None):
            print("fillet wizard: --monitor and --resume cannot be combined; use one of them.", file=err)
            return 2
        target = args.monitor or getattr(args, "profile", None) or None
        if getattr(args, "text", False):
            from . import monitor
            return monitor.text_main(target, out=out, err=err)
        try:
            module = importlib.import_module(GUI_MODULE)
        except ImportError:
            print(GUI_NEEDS_QT, file=err)
            return 2
        if display_missing():
            print(NO_DISPLAY, file=err)
            return 2
        return int(module.monitor_main(target) or 0)
    resume_path = getattr(args, "resume", None)
    resume_target = None
    if resume_path:
        from . import resume as resume_mod
        try:
            resume_target = resume_mod.parse(resume_path)
        except resume_mod.ResumeError as exc:
            print("fillet wizard --resume: %s" % exc, file=err)
            return 2
        if getattr(args, "text", False):
            print("fillet wizard --resume opens the wizard window; --text cannot be combined with it.", file=err)
            return 2
    if getattr(args, "text", False):
        from .text_wizard import run_text_wizard
        return run_text_wizard(args.profile, stdin=stdin, out=out, skip_tutorial=bool(getattr(args, "skip_tutorial", False)))
    try:
        module = importlib.import_module(GUI_MODULE)
    except ModuleNotFoundError as exc:
        if exc.name in (GUI_MODULE, "fillet.gui"):
            print(GUI_UNAVAILABLE, file=err)
        else:
            print(GUI_NEEDS_QT, file=err)
        return 2
    except ImportError:
        print(GUI_NEEDS_QT, file=err)
        return 2
    if display_missing():
        print(NO_DISPLAY, file=err)
        return 2
    if resume_target is not None:
        return int(module.main(args.profile, resume=resume_target) or 0)
    return int(module.main(args.profile) or 0)
