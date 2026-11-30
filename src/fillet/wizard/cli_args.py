"""Argument definitions of ``fillet run`` and ``fillet wizard``.

Kept apart from :mod:`fillet.wizard.runner` so building the main parser stays cheap: only this small
module is imported when ``fillet`` starts.
"""
from __future__ import annotations

import argparse

from .issues import ALL_TIERS


def add_parsers(sub: "argparse._SubParsersAction") -> None:
    """Add the ``run`` and ``wizard`` subcommands (called once from ``fillet.cli.build_parser``)."""
    run = sub.add_parser(
        "run",
        help="Check, print, write out or run one or more launch-wizard profiles (.fillet_run.toml).",
        description="Load launch-wizard profiles and validate them with the same checks the wizard window uses. "
                    "Without --check, --print-command or --emit the workflow is then run in this process.",
    )
    run.add_argument("--profile", action="append", required=True, metavar="FILE",
                     help="A .fillet_run.toml profile. Repeat to run several in order; the sequence stops at the first failure.")
    run.add_argument("--check", action="store_true",
                     help="Validate only and print the report. Exit 0 when there are no errors, 1 when there are errors; "
                          "with --strict warnings also exit 2.")
    run.add_argument("--print-command", action="store_true",
                     help="Print the exact command (and the generated config file, if any) and exit.")
    run.add_argument("--emit", action="store_true",
                     help="Write the generated files (config, launch script, README) and exit.")
    run.add_argument("--yes", "-y", action="store_true", help="Pass --yes through to the workflow (skip its confirmation prompt).")
    run.add_argument("--strict", action="store_true", help="Treat warnings as a failure (exit 2) instead of continuing.")
    run.add_argument("--tiers", default=",".join(ALL_TIERS), metavar="LIST",
                     help="Checks to run: a comma-separated subset of cheap,medium,heavy (default: all; heavy runs blastdbcmd "
                          "and probes tool versions).")
    run.add_argument("--folder", default=None, metavar="DIR",
                     help="Where --emit writes the generated files (default: next to the profile).")
    wiz = sub.add_parser(
        "wizard",
        help="Open the launch wizard (window, or --text for a terminal version) to prepare a run.",
        description="Prepare a validated run profile and launch script step by step.",
    )
    wiz.add_argument("profile", nargs="?", default=None, metavar="PROFILE", help="An existing .fillet_run.toml to open.")
    wiz.add_argument("--text", action="store_true", help="Use the terminal version (questions and answers, no window).")
    wiz.add_argument("--skip-presetup", action="store_true", dest="skip_tutorial",
                     help="With --text: do not print the Pre-setup introduction (the three databases and the plausibility "
                          "table, and how long they take) first.")
    wiz.add_argument("--skip-tutorial", action="store_true", dest="skip_tutorial", help=argparse.SUPPRESS)
    wiz.add_argument("--resume", default=None, metavar="PATH",
                     help="Reopen the wizard where an earlier step left it. PATH is the completion marker (completion.json) or "
                          "state folder of a plausibility table build that was handed to the terminal, a wizard draft folder, or "
                          "a run profile. The wizard restores the saved settings, opens the Plausibility page and shows the "
                          "table that was built. It never starts a run.")
    wiz.add_argument("--monitor", nargs="?", const="", default=None, metavar="PATH",
                     help="Do not prepare a run: follow one that is already going (or finished). PATH is the run's state folder "
                          "(NAME.launch_state), its launch script, or its output folder; without PATH, choose from the runs "
                          "started from the wizard on this computer. Opens a progress window (elapsed time, estimate, percent, "
                          "live log, Stop); with --text prints one status report on the terminal instead. Closing it never "
                          "stops the run.")
