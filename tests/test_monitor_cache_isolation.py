"""The monitor cache (gui/monitors.py, ~2 s) must not leak a mocked monitor list from one test to the next
(conftest._fresh_monitor_cache).  The two tests run in file order: the first deliberately leaves a fake list cached."""
from __future__ import annotations

import pytest

pytest.importorskip("qtpy")
from qtpy.QtCore import QRect  # noqa: E402

from fillet.gui import monitors as mon  # noqa: E402


def test_a_leaves_a_mocked_list_in_the_cache(monkeypatch):
    monkeypatch.setattr(mon, "_detect", lambda: [mon.Monitor(QRect(0, 0, 123, 77), True, "fake", "test")])
    assert mon.monitors()[0].name == "fake"
    assert mon._cache is not None            # the leak: stays cached after monkeypatch undoes _detect


def test_b_starts_with_an_empty_cache_and_real_detection():
    assert mon._cache is None
    assert all(m.name != "fake" for m in mon.monitors())
