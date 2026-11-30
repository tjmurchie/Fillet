"""Tests of ``fillet.gui.session.install_session_logging`` (the session log, crash file and exception hook that
``fillet gui`` and the launch wizard share): file naming, retention, the crash report and the folder override."""
from __future__ import annotations

import logging
import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet.gui import session  # noqa: E402


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    """Point the log folder at tmp_path and restore the global hooks afterwards."""
    monkeypatch.setenv("FILLET_LOG_DIR", str(tmp_path / "logs"))
    root = logging.getLogger()
    handlers, level, hook = list(root.handlers), root.level, sys.excepthook
    yield tmp_path / "logs"
    for handler in list(root.handlers):
        if handler not in handlers:
            root.removeHandler(handler)
            handler.close()
    root.setLevel(level)
    sys.excepthook = hook


def _age(path: Path, seconds_ago: float) -> None:
    t = time.time() - seconds_ago
    os.utime(path, (t, t))


def test_log_folders_follow_the_override_and_default_to_the_home_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("FILLET_LOG_DIR", str(tmp_path / "x"))
    assert session.log_folders() == (tmp_path / "x", tmp_path / "x" / "crashes")
    monkeypatch.delenv("FILLET_LOG_DIR")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path / "home"))
    assert session.log_folders() == (tmp_path / "home" / ".fillet" / "logs", tmp_path / "home" / ".fillet" / "crashes")


def test_a_session_log_is_created_with_the_fillet_naming(isolated):
    path = session.install_session_logging("fillet")
    assert path.parent == isolated and path.exists()
    assert path.name.startswith("fillet_") and path.name.endswith(".log") and "wizard" not in path.name
    logging.getLogger("fillet.gui").info("hello from the test")
    for handler in logging.getLogger().handlers:
        handler.flush()
    text = path.read_text(encoding="utf-8")
    assert "=== Fillet GUI session started (log: %s) ===" % path in text and "hello from the test" in text


def test_the_wizard_uses_its_own_log_name(isolated):
    path = session.install_session_logging("fillet-wizard")
    assert path.name.startswith("fillet-wizard_") and path.parent == isolated
    assert "Fillet launch wizard session started" in path.read_text(encoding="utf-8")


def test_wizard_and_main_gui_logs_are_separate_pools(isolated):
    """Neither program counts or removes the other's session logs (the main GUI's retention pattern is unchanged)."""
    import fnmatch
    assert not fnmatch.fnmatch("fillet-wizard_2020-01-01_00-00-00.log", "fillet_*.log")
    isolated.mkdir(parents=True)
    main_logs, wizard_logs = [], []
    for i in range(6):
        for kind, bucket in (("fillet", main_logs), ("fillet-wizard", wizard_logs)):
            p = isolated / ("%s_2020-01-%02d_00-00-00.log" % (kind, i + 1))
            p.write_text("x")
            _age(p, 1000 - i * 10)
            bucket.append(p)
    session.install_session_logging("fillet-wizard")
    assert all(p.exists() for p in main_logs), "a wizard session must not prune the main GUI's logs"
    assert len(list(isolated.glob("fillet-wizard_*.log"))) == 5
    session.install_session_logging("fillet")
    assert len(list(isolated.glob("fillet-wizard_*.log"))) == 5, "a main GUI session must not prune the wizard's logs"
    assert len([p for p in isolated.glob("fillet_*.log")]) == 5


def test_only_the_five_newest_logs_are_kept(isolated):
    isolated.mkdir(parents=True)
    old = []
    for i in range(8):
        p = isolated / ("fillet_2020-01-%02d_00-00-00.log" % (i + 1))
        p.write_text("x")
        _age(p, 1000 - i * 10)          # i = 7 is the newest
        old.append(p)
    other = isolated / "unrelated.log"
    other.write_text("x")
    path = session.install_session_logging("fillet")
    survivors = sorted(p.name for p in isolated.glob("fillet_*.log"))
    assert len(survivors) == 5 and path.name in survivors
    assert [p.name for p in old[-4:]] == [n for n in survivors if n != path.name]      # the four newest old ones
    assert other.exists()


def test_the_exception_hook_logs_writes_a_crash_file_and_keeps_ten(isolated, monkeypatch):
    shown = []

    class FakeBox:
        Critical = 3

        def setWindowTitle(self, t): shown.append(("title", t))
        def setIcon(self, i): pass
        def setText(self, t): shown.append(("text", t))
        def setDetailedText(self, t): shown.append(("detail", t))
        def exec(self): shown.append(("exec", None))

    import qtpy.QtWidgets as widgets
    monkeypatch.setattr(widgets, "QMessageBox", FakeBox)
    monkeypatch.setattr(sys, "__excepthook__", lambda *a: None)
    crashes = isolated / "crashes"
    crashes.mkdir(parents=True)
    for i in range(12):
        p = crashes / ("crash_2020-01-%02d_00-00-00.txt" % (i + 1))
        p.write_text("x")
        _age(p, 2000 - i * 10)
    path = session.install_session_logging("fillet")
    try:
        raise ValueError("boom for the test")
    except ValueError:
        sys.excepthook(*sys.exc_info())
    files = sorted(crashes.glob("crash_*.txt"), key=lambda p: p.stat().st_mtime)
    assert len(files) == 9          # unchanged behaviour: the pruning keeps the nine newest after writing the new one
    newest = files[-1].read_text(encoding="utf-8")
    assert "=== Fillet Crash Report" in newest and "ValueError: boom for the test" in newest and "Session log: %s" % path in newest
    assert ("exec", None) in shown and any(k == "text" and str(path) in v for k, v in shown)
    for handler in logging.getLogger().handlers:
        handler.flush()
    assert "UNCAUGHT EXCEPTION" in path.read_text(encoding="utf-8")


def test_gui_main_calls_the_shared_function():
    source = Path(session.__file__).with_name("app.py").read_text(encoding="utf-8")
    assert 'install_session_logging("fillet")' in source and "_excepthook" not in source
