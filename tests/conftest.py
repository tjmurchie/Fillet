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

# W96: the wizard's GBIF reachability probe makes one real HTTP request. No test may touch the network, so the probe is
# switched off for the whole suite; the probe's own tests clear this variable and pass a fake opener.
os.environ.setdefault("FILLET_WIZARD_NO_NETWORK_PROBE", "1")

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
def _gc_between_wizard_tests(request):
    """Run the cyclic garbage collector only between launch-wizard GUI tests, never inside one.

    PyQt5 finalizes the C++ side of a collected widget tree (and runs Python slots connected to it) on whatever
    thread-stack the collection happens to start in. When that is the middle of a page's show/polish loop, the
    loop's own widget wrappers can be left dangling and the process segfaults, at a different test each run.
    Collecting at the test boundary, after pending events were delivered, makes the group deterministic.
    """
    # FILLET_TEST_GC_ALWAYS=1 leaves the collector running during the tests, so leaks that the
    # between-tests collection would hide stay visible (a scheduled check, not the default).
    if (not request.module.__name__.startswith("test_gui_launch_wizard")
            or os.environ.get("FILLET_TEST_GC_ALWAYS", "") not in ("", "0")):
        yield
        return
    import gc
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        yield
    finally:
        try:
            from qtpy.QtWidgets import QApplication
            app = QApplication.instance()
            if app is not None:
                app.processEvents()
        except Exception:                                   # noqa: BLE001 - Qt unavailable: just collect
            pass
        gc.collect()
        if was_enabled:
            gc.enable()


@pytest.fixture(autouse=True)
def _wizard_launch_dialogs_stubbed(request, monkeypatch):
    """Launch-wizard GUI tests never block on the pre-launch dialogs and never probe this computer.

    The reminder answers Continue, the plausibility launch question answers 'run in this window', and the readiness checks
    find nothing. Tests of those pieces call the real functions (``ask_reminder_real``, ``ask_launch_model_real``,
    ``readiness.run_checks`` with injected probes) or set their own stub with ``monkeypatch``."""
    if not request.module.__name__.startswith("test_gui_launch_wizard"):
        yield
        return
    from fillet.gui.launch_wizard.widgets import prelaunch_dialog
    from fillet.wizard import readiness
    monkeypatch.setattr(prelaunch_dialog, "ask_reminder", lambda parent, reminder: True)
    monkeypatch.setattr(prelaunch_dialog, "ask_launch_model", lambda parent, what="": prelaunch_dialog.LaunchChoice())
    monkeypatch.setattr(readiness, "run_checks", lambda *a, **k: [])
    yield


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
def _fresh_monitor_cache():
    """gui/monitors.py caches its monitor list for ~2 s. A test that mocks the detection (``_detect``, ``monitors``) and
    calls ``monitors()`` leaves the mocked list in that cache, so the next placement test (window guard, splash, log
    window, manual window) can see someone else's screens (the flaky multi-monitor tests). Empty the cache before and
    after every test; a no-op when the GUI package was never imported."""
    def _reset() -> None:
        mod = sys.modules.get("fillet.gui.monitors")
        if mod is not None:
            try:
                mod.invalidate()
            except Exception:                                   # noqa: BLE001
                pass
    _reset()
    yield
    _reset()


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
def _isolate_user_paths_file(tmp_path_factory, monkeypatch):
    """Every test starts with no per-user paths file (the variable names a file that does not exist), so neither the
    developer's checkout file nor ~/.config/fillet can fill in or receive paths. Tests that need one set the variable."""
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path_factory.mktemp("user_paths") / "none.toml"))


@pytest.fixture(autouse=True)
def _isolate_wizard_drafts_dir(tmp_path_factory, monkeypatch):
    """Every test gets its own empty wizard drafts folder, so no test writes drafts into a real user folder or finds a
    draft from another test (which would pop the recovery question). Tests of the drafts set the variable themselves."""
    monkeypatch.setenv("FILLET_DRAFTS_DIR", str(tmp_path_factory.mktemp("wizard_drafts")))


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


@pytest.fixture(autouse=True)
def _wizard_host_tool_probe_stubbed(request, monkeypatch):
    """Launch-wizard tests never run the host's real tools: the run manifest's tool versions are a fixed fake.

    Tests of the real probe (``test_wizard_f4_fixes.py``) take the original function at import time."""
    name = request.module.__name__
    if "wizard" not in name:
        return
    from fillet.wizard import manifest_run
    monkeypatch.setattr(manifest_run, "tool_versions", lambda: {"python": sys.version.split()[0], "fastp": "not found"})
