"""Deterministic GUI teardown (teardown.shutdown_gui, app.main epilogue): no live threads/timers after a close, and ten
open/close cycles in a fresh process with ``-X faulthandler`` exit 0.  Run in its own process (Qt)."""
from __future__ import annotations

import os
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QThread, QTimer  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

TESTS = str(Path(__file__).resolve().parent)
SRC = str(Path(__file__).resolve().parents[1] / "src")


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


class _Sleeper(QThread):
    def run(self):
        for _ in range(200):
            if self.isInterruptionRequested():
                return
            time.sleep(0.01)


def test_shutdown_gui_stops_threads_timers_pools_and_deletes_windows(tmp_path):
    from qtpy.QtCore import QThreadPool
    from qtpy.QtWidgets import QWidget
    from fillet.gui import load_guard, teardown
    from fillet.gui.launch_wizard import workers

    app = QApplication.instance()
    w = QWidget()
    timer = QTimer(w)
    timer.start(50)
    th = _Sleeper()
    load_guard.keep_alive_until_finished(th)
    th.start()
    pool = workers._task_pool()
    assert isinstance(pool, QThreadPool)
    assert th.isRunning() and timer.isActive()
    clean = teardown.shutdown_gui(app, [w], [])
    assert clean is True
    assert not th.isRunning()
    assert not load_guard._THREAD_GRAVEYARD or all(not t.isRunning() for t in load_guard._THREAD_GRAVEYARD.values())
    assert workers._TASK_POOL is None and workers._BRIDGE is None
    with pytest.raises(RuntimeError):
        w.objectName()                              # the window really was deleted, while the QApplication lives


def test_close_event_stops_main_window_timers(tmp_path):
    from fillet.gui.main_window import FilletMainWindow
    app = QApplication.instance()
    w = FilletMainWindow()
    w.show()
    app.processEvents()
    probe = QTimer(w)
    probe.start(500)
    w.close()
    assert not probe.isActive()
    from fillet.gui import teardown
    assert teardown.shutdown_gui(app, [w]) is True


_CYCLE_SCRIPT = textwrap.dedent('''
    import os, sys, time
    os.environ["QT_QPA_PLATFORM"] = "offscreen"
    sys.path.insert(0, {tests!r})
    from qtpy.QtCore import QThread
    from qtpy.QtWidgets import QApplication
    from w41a_fixture import build_fixture
    from fillet.gui import load_guard, teardown
    from fillet.gui.main_window import FilletMainWindow

    class Sleeper(QThread):
        def run(self):
            for _ in range(100):
                if self.isInterruptionRequested():
                    return
                time.sleep(0.01)

    app = QApplication([])
    fx = build_fixture({fx!r}, 10)
    for i in range(10):
        w = FilletMainWindow()
        w.show()
        app.processEvents()
        w.open_db(str(fx))
        t0 = time.time()
        while getattr(w, "_db", None) is None and time.time() - t0 < 30:
            app.processEvents()
            time.sleep(0.02)
        th = Sleeper()
        load_guard.keep_alive_until_finished(th)
        th.start()
        w.close()
        assert teardown.shutdown_gui(app, [w]) is True, "cycle %d left a worker running" % i
        assert not th.isRunning()
        del w
        app.processEvents()
    print("CYCLES-OK")
''')


def test_ten_open_close_cycles_exit_cleanly_under_faulthandler(tmp_path):
    script = tmp_path / "cycles.py"
    script.write_text(_CYCLE_SCRIPT.format(tests=TESTS, fx=str(tmp_path / "cyc.fillet")), encoding="utf-8")
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", PYTHONPATH=SRC, XDG_CONFIG_HOME=str(tmp_path / "cfg"),
               HOME=str(tmp_path / "home"))
    (tmp_path / "home").mkdir()
    r = subprocess.run([sys.executable, "-X", "faulthandler", str(script)], env=env, capture_output=True, text=True,
                       timeout=420)
    assert r.returncode == 0, (r.returncode, r.stdout[-800:], r.stderr[-2500:])
    assert "CYCLES-OK" in r.stdout
    assert "Fatal Python error" not in r.stderr
