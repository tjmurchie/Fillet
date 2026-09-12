"""Shared pytest fixtures for the Fillet test suite."""
from __future__ import annotations

import os

import pytest

# GUI tests (test_main_window.py etc.) construct a real QApplication and call
# .show() on real widgets. Without this, those windows actually render on
# whatever display the test process is attached to -- including flashing
# on-screen over an X11-forwarded SSH session -- instead of staying invisible
# test fixtures. setdefault() so an explicit override (e.g. deliberately
# watching a GUI test run interactively) still works.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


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
