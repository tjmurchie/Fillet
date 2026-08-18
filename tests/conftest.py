"""Shared pytest fixtures for the Fillet test suite."""
from __future__ import annotations

import pytest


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
