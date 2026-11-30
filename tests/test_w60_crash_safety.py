"""W60: the multi-select crash ("QThread: Destroyed while thread is still running" -> abort) and the global safety net
(sys.excepthook / threading.excepthook -> crash.log, faulthandler.log).  Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import sys
import threading
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QObject, QSettings, Signal  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from alnview_helpers import make_hit, payload_for, random_genome, write_fillet  # noqa: E402
from fillet.gui import crash_safety as cs  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(tmp_path_factory.mktemp("cfg")))
    return QApplication.instance() or QApplication([])


def _pump(cond, timeout=15.0):
    end = time.time() + timeout
    while time.time() < end:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.01)
    return False


@pytest.fixture()
def hooks(tmp_path):
    cs.uninstall()
    cs.install(log_dir=tmp_path / "fillet_cache", with_dialog=False)
    yield tmp_path / "fillet_cache"
    cs.uninstall()


def test_excepthook_writes_timestamped_traceback_to_crash_log(hooks):
    try:
        raise ValueError("boom-main")
    except ValueError:
        sys.excepthook(*sys.exc_info())
    txt = (hooks / "crash.log").read_text()
    assert "ValueError: boom-main" in txt and "[main]" in txt and txt.startswith("==== 20")


def test_threading_excepthook_logs_worker_exceptions(hooks):
    def work():
        raise RuntimeError("boom-thread")
    t = threading.Thread(target=work, name="w60worker")
    t.start()
    t.join()
    txt = (hooks / "crash.log").read_text()
    assert "RuntimeError: boom-thread" in txt and "thread:w60worker" in txt


def test_faulthandler_log_is_created(hooks):
    assert (hooks / "faulthandler.log").exists()
    import faulthandler
    assert faulthandler.is_enabled()


def test_dialog_is_once_per_distinct_error_and_rate_limited(hooks):
    shown = []
    for _ in range(3):
        try:
            raise KeyError("same")
        except KeyError:
            cs.handle_exception(*sys.exc_info(), show_dialog=lambda s, d: shown.append(s))
    assert len(shown) == 1                      # the same error again does not pop up again
    # a different error right away is held back by the rate limit
    try:
        raise OSError("other")
    except OSError:
        cs.handle_exception(*sys.exc_info(), show_dialog=lambda s, d: shown.append(s))
    assert len(shown) == 1
    # ... but is still logged
    assert "OSError: other" in (hooks / "crash.log").read_text()
    # after the interval another distinct error is shown
    cs._state["last_dialog"] = time.monotonic() - cs.MIN_DIALOG_INTERVAL_S - 1
    try:
        raise IndexError("third")
    except IndexError:
        cs.handle_exception(*sys.exc_info(), show_dialog=lambda s, d: shown.append(s))
    assert len(shown) == 2
    # the session cap
    cs._state["dialogs"] = cs.MAX_DIALOGS_PER_SESSION
    cs._state["last_dialog"] = 0.0
    try:
        raise ZeroDivisionError("capped")
    except ZeroDivisionError:
        cs.handle_exception(*sys.exc_info(), show_dialog=lambda s, d: shown.append(s))
    assert len(shown) == 2


def test_exception_in_a_qt_slot_does_not_abort(hooks):
    class Src(QObject):
        go = Signal()

    class Dst(QObject):
        def slot(self):
            raise RuntimeError("slot-boom")

    s, d = Src(), Dst()
    s.go.connect(d.slot)
    s.go.emit()                    # without the hook PyQt calls qFatal() here and the interpreter aborts
    QApplication.processEvents()
    assert "slot-boom" in (hooks / "crash.log").read_text()


def test_keyboard_interrupt_is_not_logged_or_shown(hooks):
    cs.handle_exception(KeyboardInterrupt, KeyboardInterrupt(), None)
    assert not (hooks / "crash.log").exists()


# ── the actual crash: chained overlay loaders dropped the Python reference to a RUNNING QThread ─────────────────

@pytest.fixture()
def multi_db(tmp_path):
    from fillet.viewer_sqlite import ViewerDB
    g = random_genome(4000, 5)
    pl = []
    taxa = []
    for tid in ("100", "200", "300", "400"):
        taxa.append((tid, "1", f"Taxon{tid}", "species"))
        for i in range(12 if tid != "400" else 0):
            pl.append(payload_for(f"{tid}r{i}", [make_hit(g, 1 + i * 20, 60, 1, taxid=tid)], taxid=tid))
    f = write_fillet(tmp_path / "m.fillet", pl, taxa=tuple(taxa))
    d = ViewerDB(f)
    yield d
    d.close()


def test_damage_overlay_of_many_nodes_including_an_empty_one_does_not_abort(multi_db):
    from fillet.gui.damage_panel import DamagePanel
    p = DamagePanel()
    done = []
    p.load_finished.connect(lambda: done.append(1))
    groups = [(f"Taxon{t}", "#4fc3f7", [t]) for t in ("100", "200", "300", "400", "100", "200", "300", "400")]
    for _ in range(3):                                   # restart while loads are in flight, as rapid re-selection does
        p.load_overlay(groups, multi_db, None)
        QApplication.processEvents()
        time.sleep(0.02)
    assert _pump(lambda: bool(done))
    assert p._plot._overlay_mode and len(p._plot._overlay_groups) >= 3
    assert not p._overlay_loader._thread_graveyard or _pump(lambda: not p._overlay_loader._thread_graveyard)


def test_coverage_overlay_of_many_nodes_does_not_abort(multi_db):
    from fillet.gui.coverage_panel import CoveragePanel
    p = CoveragePanel()
    done = []
    p.load_finished.connect(lambda: done.append(1))
    groups = [(f"Taxon{t}", "#f06292", [t]) for t in ("100", "200", "300", "400", "100", "200")]
    p.load_overlay(groups, multi_db, None)
    assert _pump(lambda: bool(done))
