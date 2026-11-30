"""Qt layer of the Fillet launch wizard (``fillet wizard``).

The state, validation and file-writing logic lives in the Qt-free :mod:`fillet.wizard` package;
this package only presents it. Importing this package needs a Qt binding (qtpy), which is how
``fillet wizard`` detects a missing GUI install.
"""
from __future__ import annotations

from qtpy import QtWidgets as _QtWidgets  # noqa: F401  (fails here, early, when no Qt binding is installed)


def main(profile=None, resume=None) -> int:
    """Open the wizard window (optionally on an existing run profile, or resuming a finished build) and return the exit code."""
    from .app import launch
    return launch(profile, resume=resume)


def monitor_main(path=None) -> int:
    """Open the run monitor (``fillet wizard --monitor [PATH]``) and return the exit code."""
    from .monitor_window import monitor_main as _monitor_main
    return _monitor_main(path)


__all__ = ["main", "monitor_main"]
