"""W60: global crash safety net for the GUI.

PyQt calls qFatal()/abort() when a Python exception escapes a Qt slot unless ``sys.excepthook`` has been replaced, and a
worker thread's uncaught exception is invisible without ``threading.excepthook``.  ``install()`` therefore:

* replaces ``sys.excepthook`` and ``threading.excepthook`` with a handler that appends the traceback (with a timestamp
  and the source) to ``~/.cache/fillet/crash.log`` and shows ONE non-fatal dialog per distinct error (rate-limited);
* enables :mod:`faulthandler` writing native crash tracebacks (SIGSEGV/SIGABRT/...) to
  ``~/.cache/fillet/faulthandler.log``.

Nothing here can stop a genuine ``qFatal`` raised by Qt itself (e.g. destroying a running QThread); those leave a
Python-level traceback in faulthandler.log, which is what makes them diagnosable.
"""
from __future__ import annotations

import datetime
import faulthandler
import sys
import threading
import time
import traceback
from pathlib import Path
from typing import Callable, Dict, Optional

MAX_DIALOGS_PER_SESSION = 5
MIN_DIALOG_INTERVAL_S = 5.0

_state: Dict[str, object] = {
    "log_dir": None, "fh_file": None, "seen": set(), "last_dialog": 0.0, "dialogs": 0,
    "bridge": None, "prev_sys": None, "prev_thr": None, "installed": False,
}


def cache_dir() -> Path:
    d = _state.get("log_dir")
    if d is None:
        d = Path.home() / ".cache" / "fillet"
    return Path(d)


def crash_log_path() -> Path:
    return cache_dir() / "crash.log"


def faulthandler_log_path() -> Path:
    return cache_dir() / "faulthandler.log"


def error_signature(exc_type, exc_value, exc_tb) -> str:
    """Stable identity of an error for de-duplication: type + innermost frame (file, line) + message head."""
    last = ""
    tb = exc_tb
    while tb is not None and tb.tb_next is not None:
        tb = tb.tb_next
    if tb is not None:
        last = f"{tb.tb_frame.f_code.co_filename}:{tb.tb_lineno}"
    name = getattr(exc_type, "__name__", str(exc_type))
    return f"{name}|{last}|{str(exc_value)[:80]}"


def log_exception(exc_type, exc_value, exc_tb, source: str = "main") -> Optional[str]:
    """Append the formatted traceback to crash.log (creating the directory); return the text, or None on failure."""
    text = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
    try:
        cache_dir().mkdir(parents=True, exist_ok=True)
        stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with open(crash_log_path(), "a", encoding="utf-8") as fh:
            fh.write(f"==== {stamp}  [{source}] ====\n{text}\n")
    except Exception:
        return None
    return text


def _should_show(sig: str, now: Optional[float] = None) -> bool:
    now = time.monotonic() if now is None else now
    if sig in _state["seen"]:
        return False
    _state["seen"].add(sig)
    if _state["dialogs"] >= MAX_DIALOGS_PER_SESSION:
        return False
    if now - float(_state["last_dialog"]) < MIN_DIALOG_INTERVAL_S and _state["dialogs"] > 0:
        return False
    _state["last_dialog"] = now
    _state["dialogs"] = int(_state["dialogs"]) + 1
    return True


def _make_bridge():
    from qtpy.QtCore import QObject, Signal

    class _Bridge(QObject):
        show_error = Signal(str, str)

        def __init__(self):
            super().__init__()
            self.show_error.connect(self._on_show)   # emitted from any thread -> queued onto the GUI thread

        def _on_show(self, summary: str, details: str) -> None:
            try:
                from qtpy.QtWidgets import QMessageBox
                dlg = QMessageBox()
                dlg.setIcon(QMessageBox.Warning)
                dlg.setWindowTitle("Fillet: unexpected error")
                dlg.setText("Something went wrong, but Fillet is still running. The action may not have completed.\n\n"
                            f"{summary}\n\nDetails were saved to {crash_log_path()}")
                dlg.setDetailedText(details)
                dlg.setAttribute(__import__("qtpy.QtCore", fromlist=["Qt"]).Qt.WA_DeleteOnClose, True)
                dlg.setWindowModality(__import__("qtpy.QtCore", fromlist=["Qt"]).Qt.NonModal)
                _state["last_dialog_widget"] = dlg   # keep a reference while it is open
                dlg.show()
            except Exception:
                pass

    return _Bridge()


def handle_exception(exc_type, exc_value, exc_tb, source: str = "main",
                     show_dialog: Optional[Callable[[str, str], None]] = None) -> None:
    """Core handler (also called directly by tests)."""
    if issubclass(exc_type, (KeyboardInterrupt, SystemExit)):
        return
    text = log_exception(exc_type, exc_value, exc_tb, source)
    try:
        import logging
        logging.getLogger("fillet.gui").critical("UNCAUGHT EXCEPTION [%s]:\n%s", source, text or repr(exc_value))
    except Exception:
        pass
    sig = error_signature(exc_type, exc_value, exc_tb)
    if _should_show(sig):
        summary = f"{getattr(exc_type, '__name__', exc_type)}: {exc_value}"
        if show_dialog is not None:
            show_dialog(summary, text or "")
        else:
            br = _state.get("bridge")
            if br is not None:
                br.show_error.emit(summary, text or "")


def install(log_dir: Optional[Path] = None, with_dialog: bool = True) -> None:
    """Install the hooks (idempotent). ``log_dir`` overrides ~/.cache/fillet (tests)."""
    if log_dir is not None:
        _state["log_dir"] = Path(log_dir)
    cache_dir().mkdir(parents=True, exist_ok=True)
    if with_dialog and _state.get("bridge") is None:
        try:
            _state["bridge"] = _make_bridge()
        except Exception:
            _state["bridge"] = None
    if not _state["installed"]:
        _state["prev_sys"] = sys.excepthook
        _state["prev_thr"] = threading.excepthook
    sys.excepthook = lambda t, v, tb: handle_exception(t, v, tb, "main")
    threading.excepthook = lambda a: handle_exception(
        a.exc_type, a.exc_value, a.exc_traceback, f"thread:{getattr(a.thread, 'name', '?')}")
    try:
        old = _state.get("fh_file")
        f = open(faulthandler_log_path(), "a", buffering=1)
        f.write(f"\n--- session {datetime.datetime.now():%Y-%m-%d %H:%M:%S} ---\n")
        faulthandler.enable(file=f, all_threads=True)
        _state["fh_file"] = f
        if old is not None:
            try:
                old.close()
            except Exception:
                pass
    except Exception:
        pass
    _state["installed"] = True


def uninstall() -> None:
    """Restore the previous hooks (tests)."""
    if _state.get("prev_sys") is not None:
        sys.excepthook = _state["prev_sys"]
    if _state.get("prev_thr") is not None:
        threading.excepthook = _state["prev_thr"]
    try:
        faulthandler.disable()
    except Exception:
        pass
    f = _state.get("fh_file")
    if f is not None:
        try:
            f.close()
        except Exception:
            pass
    _state.update({"fh_file": None, "installed": False, "seen": set(), "dialogs": 0, "last_dialog": 0.0,
                   "bridge": None, "log_dir": None})
