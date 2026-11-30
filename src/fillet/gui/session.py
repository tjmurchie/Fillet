"""Session logging, Qt message forwarding and the uncaught-exception hook shared by the Fillet GUI programs.

``install_session_logging(app_name)`` creates one log file per session in the log folder, keeps only the most recent
ones, forwards Qt's own messages to Python logging, and installs an exception hook that logs the traceback, writes a
crash file and shows a dialog. The log folder is ``~/.fillet/logs`` and the crash folder ``~/.fillet/crashes``; the
environment variable ``FILLET_LOG_DIR`` replaces the log folder (crash files then go to its ``crashes`` sub-folder),
which keeps tests out of the real home directory.
"""
from __future__ import annotations

import atexit
import datetime
import logging
import os
import sys
from pathlib import Path
from typing import Optional, Tuple

LOG_KEEP = 5
CRASH_KEEP = 10
LOG_DIR_ENV = "FILLET_LOG_DIR"


def log_folders() -> Tuple[Path, Path]:
    """``(log folder, crash folder)`` for this process (the environment override is read at call time)."""
    override = os.environ.get(LOG_DIR_ENV, "").strip()
    if override:
        base = Path(override).expanduser()
        return base, base / "crashes"
    home = Path.home() / ".fillet"
    return home / "logs", home / "crashes"


def install_session_logging(app_name: str = "fillet") -> Path:
    """Start the session log and install the exception hook. Returns the session log path.

    The log is ``<app_name>_<timestamp>.log``; only the five newest ``<app_name>_*.log`` files are kept. The names
    ``fillet`` and ``fillet-wizard`` cannot match each other's pattern, so the two programs never prune each other's logs.
    """
    log_dir, crash_dir_default = log_folders()
    log_dir.mkdir(parents=True, exist_ok=True)

    # Keep only the 5 most recent session logs of this program (for the main GUI that is "fillet_*.log"; the launch
    # wizard's "fillet-wizard_*.log" files are a separate pool that neither program counts or removes).
    old_logs = sorted(log_dir.glob(f"{app_name}_*.log"), key=lambda p: p.stat().st_mtime)
    for stale in old_logs[:-(LOG_KEEP - 1)]:
        try:
            stale.unlink()
        except OSError:
            pass

    session_ts = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    session_log_path = log_dir / f"{app_name}_{session_ts}.log"

    file_handler = logging.FileHandler(session_log_path, encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(
        logging.Formatter(
            "%(asctime)s %(levelname)-8s %(name)s: %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logging.getLogger().setLevel(logging.DEBUG)
    logging.getLogger().addHandler(file_handler)
    # Silence noisy third-party DEBUG output; these produce hundreds of lines per render
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("PIL").setLevel(logging.WARNING)

    session_log = logging.getLogger("fillet.gui")
    title = "Fillet GUI" if app_name == "fillet" else "Fillet launch wizard"
    session_log.info("=== %s session started (log: %s) ===", title, session_log_path)
    atexit.register(lambda: session_log.info("=== %s session ended cleanly ===", title))

    # Redirect Qt internal messages to Python logging
    try:
        from qtpy.QtCore import (
            qInstallMessageHandler,
            QtCriticalMsg, QtWarningMsg, QtFatalMsg, QtInfoMsg,
        )
        qt_log = logging.getLogger("fillet.qt")

        def _qt_msg_handler(msg_type, _ctx, message):
            if msg_type == QtFatalMsg:
                qt_log.critical("Qt: %s", message)
            elif msg_type == QtCriticalMsg:
                qt_log.error("Qt: %s", message)
            elif msg_type == QtWarningMsg:
                qt_log.warning("Qt: %s", message)
            elif msg_type == QtInfoMsg:
                qt_log.info("Qt: %s", message)
            else:
                qt_log.debug("Qt: %s", message)
        qInstallMessageHandler(_qt_msg_handler)
    except Exception:
        pass

    # Global uncaught-exception handler: log + crash file + dialog
    def _excepthook(exc_type, exc_value, exc_tb):
        import traceback
        import platform
        from fillet import __version__ as _fv
        from qtpy.QtWidgets import QMessageBox
        msg = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
        session_log.critical("UNCAUGHT EXCEPTION:\n%s", msg)

        # Write structured crash file for bug reporting
        crash_path: Optional[Path]
        try:
            crash_dir = log_folders()[1]
            crash_dir.mkdir(parents=True, exist_ok=True)
            crash_ts = datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
            crash_path = crash_dir / f"crash_{crash_ts}.txt"
            sysinfo = (
                f"Fillet: {_fv}\n"
                f"Python: {sys.version}\n"
                f"Platform: {platform.platform()}\n"
                f"Session log: {session_log_path}\n"
            )
            crash_path.write_text(
                f"=== Fillet Crash Report {crash_ts} ===\n\n"
                + sysinfo + "\n"
                + msg,
                encoding="utf-8",
            )
            # Keep only the 10 most recent crash files
            old_crashes = sorted(crash_dir.glob("crash_*.txt"), key=lambda p: p.stat().st_mtime)
            for stale in old_crashes[:-(CRASH_KEEP - 1)]:
                try:
                    stale.unlink()
                except OSError:
                    pass
        except Exception:
            crash_path = None

        try:
            dlg = QMessageBox()
            dlg.setWindowTitle("Unexpected Error")
            dlg.setIcon(QMessageBox.Critical)
            crash_note = f"\nCrash report saved to:\n{crash_path}" if crash_path else ""
            dlg.setText(
                "An unexpected error occurred. The GUI will try to continue.\n\n"
                "Please save your work. Full details are in the Error Log below\n"
                f"and in the session log:\n{session_log_path}{crash_note}"
            )
            dlg.setDetailedText(msg)
            dlg.exec()
        except Exception:
            pass
        sys.__excepthook__(exc_type, exc_value, exc_tb)

    sys.excepthook = _excepthook
    return session_log_path
