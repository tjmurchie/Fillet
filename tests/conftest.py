"""Shared pytest fixtures for the Fillet test suite."""
from __future__ import annotations

import os
import sys
import tempfile

import pytest

# GUI tests (test_main_window.py etc.) construct a real QApplication and call
# .show() on real widgets. Without this, those windows actually render on
# whatever display the test process is attached to -- including flashing
# on-screen over an X11-forwarded SSH session -- instead of staying invisible
# test fixtures. setdefault() so an explicit override (e.g. deliberately
# watching a GUI test run interactively) still works.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

# The GUI persists state through QSettings("TackleBox", "Fillet"), which on
# Linux resolves to $XDG_CONFIG_HOME/TackleBox/Fillet.conf. Point it at a
# throwaway directory before any test can import Qt, so a GUI test that saves
# a toolbar filter or a last-used directory never changes what the real
# application restores on its next launch. Unconditional (not setdefault):
# a developer's own XDG_CONFIG_HOME is exactly what must not be touched.
_QT_CONFIG_PREFIX = "fillet_tests_qt_config_"
_SESSION_QT_CONFIG_DIR = tempfile.mkdtemp(prefix=_QT_CONFIG_PREFIX)
os.environ["XDG_CONFIG_HOME"] = _SESSION_QT_CONFIG_DIR


def pytest_sessionfinish(session, exitstatus):
    """Remove the session config dir created above -- only that exact
    directory, and only if it still looks like the one mkdtemp() made."""
    import shutil

    path = _SESSION_QT_CONFIG_DIR
    if (
        os.path.basename(path).startswith(_QT_CONFIG_PREFIX)
        and os.path.dirname(path) == tempfile.gettempdir()
        and os.path.isdir(path)
        and not os.path.islink(path)
    ):
        shutil.rmtree(path, ignore_errors=True)


def _point_qsettings_at(directory: str) -> None:
    """Redirect QSettings' user-scope storage, but only once Qt is already
    loaded -- importing Qt here would slow down every non-GUI test."""
    if "qtpy.QtCore" not in sys.modules:
        return
    from qtpy.QtCore import QSettings

    # Qt caches the user-scope path the first time any QSettings is built, so
    # changing XDG_CONFIG_HOME afterwards has no effect; setPath() does.
    for fmt in (QSettings.NativeFormat, QSettings.IniFormat):
        QSettings.setPath(fmt, QSettings.UserScope, directory)


@pytest.fixture(autouse=True)
def _isolate_qt_settings(tmp_path_factory, monkeypatch):
    """Every test gets its own empty QSettings store, so persisted GUI state
    can neither leak into the user's real config nor between tests. Kept out
    of tmp_path so tests that inspect their own tmp_path see only their files."""
    config_dir = tmp_path_factory.mktemp("qt_config")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(config_dir))
    _point_qsettings_at(str(config_dir))
    yield
    _point_qsettings_at(_SESSION_QT_CONFIG_DIR)


@pytest.fixture(autouse=True)
def _no_alignment_blastdb_autodetect(monkeypatch):
    """W61: AlignmentProvider auto-detects the NT BLAST database (settings / env / file / standard location). Tests must
    never reach the real NAS database implicitly; the W61 tests that exercise detection delete this variable."""
    monkeypatch.setenv("FILLET_ALN_NO_AUTODB", "1")
    # W68: the alignment canvas runs its heavy jobs in worker threads; the older tests assume 'set_view() then read
    # canvas.loaded', so they get the inline (synchronous) runner.  tests/test_w68_alignment_large.py sets this to "0".
    monkeypatch.setenv("FILLET_ALN_SYNC_LOAD", "1")
    monkeypatch.delenv("FILLET_NT_BLASTDB", raising=False)


@pytest.fixture(autouse=True)
def _no_annotation_prefetch(monkeypatch):
    """W65: a classification run pre-fetches reference annotations from NCBI when [annotations] prefetch allows it.
    Tests must never reach the network (or write ~/.cache) implicitly; the W65 tests that exercise the hook delete this."""
    monkeypatch.setenv("FILLET_NO_ANNOT_PREFETCH", "1")


@pytest.fixture(autouse=True)
def _isolate_lastdb_reservation_dir(tmp_path, monkeypatch):
    """Every test gets its own lastdb cross-process reservation directory (see
    builddb._lastdb_launch_lock / _wait_for_lastdb_headroom) so test runs never
    read or write the real shared production location (default
    tempfile.gettempdir()/fillet_lastdb_reservations) -- keeps tests from
    contaminating each other's reservation state, and from ever interacting with
    real concurrently-running Fillet jobs on a shared dev/prod box.
    """
    monkeypatch.setenv("FILLET_LASTDB_LOCK_DIR", str(tmp_path / "lastdb_reservations"))
