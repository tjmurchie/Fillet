"""Deterministic end-of-session teardown for the GUI entry points.

Tyler's GUI crashed with a segmentation fault ~45 ms after ``closeEvent`` had saved the settings: the process died in
C++/interpreter teardown, where the QApplication, the main window, worker threads, thread pools and module-level QObjects
were being destroyed in arbitrary order. ``shutdown_gui`` makes that order explicit and bounded:

1. stop every timer and cancel/stop worker threads and thread pools (bounded waits),
2. close database connections,
3. delete the windows and let the event loop run their deferred deletes while the QApplication still exists,
4. drop the module-level pool/bridge of the launch wizard.

It never raises. The return value says whether every worker really stopped; the caller may then skip interpreter
finalisation (``os._exit``) rather than destroy a still-running QThread, which aborts the process.
"""
from __future__ import annotations

import logging
import sys
from typing import Iterable, Optional

log = logging.getLogger("fillet.gui.teardown")


def _stop_timers(roots: Iterable, extra: Iterable) -> None:
    from qtpy.QtCore import QTimer
    for t in list(extra or ()):
        try:
            t.stop()
        except Exception:       # noqa: BLE001
            pass
    for w in roots:
        try:
            for t in w.findChildren(QTimer):
                t.stop()
        except Exception:       # noqa: BLE001
            pass


def _stop_threads(roots: Iterable, timeout_ms: int) -> bool:
    from qtpy.QtCore import QThread
    threads = []
    try:
        from . import load_guard
        threads.extend(list(load_guard._THREAD_GRAVEYARD.values()))
    except Exception:       # noqa: BLE001
        pass
    for w in roots:
        try:
            threads.extend(w.findChildren(QThread))
        except Exception:       # noqa: BLE001
            pass
    clean = True
    seen = set()
    for th in threads:
        if id(th) in seen:
            continue
        seen.add(id(th))
        try:
            cancel = getattr(th, "cancel", None)
            if callable(cancel):
                cancel()
            th.requestInterruption()
            th.quit()
            if not th.wait(int(timeout_ms)):
                clean = False
                log.warning("worker thread %r did not stop within %d ms", type(th).__name__, timeout_ms)
        except RuntimeError:        # the C++ thread object is already gone
            pass
        except Exception:       # noqa: BLE001
            pass
    return clean


def _stop_pools(roots: Iterable, timeout_ms: int) -> bool:
    from qtpy.QtCore import QThreadPool
    clean = True
    pools = [QThreadPool.globalInstance()]
    for w in roots:
        try:
            pools.extend(w.findChildren(QThreadPool))
        except Exception:       # noqa: BLE001
            pass
    for w in roots:        # map-tile loaders and validation runners own pools and know how to abandon their work
        for modname, clsname in (("fillet.gui.launch_wizard.widgets.map_detail", "DetailLoader"),
                                 ("fillet.gui.launch_wizard.workers", "ValidationRunner")):
            mod = sys.modules.get(modname)       # only if the wizard was ever imported
            cls = getattr(mod, clsname, None) if mod is not None else None
            if cls is None:
                continue
            try:
                for obj in w.findChildren(cls):
                    obj.shutdown()
            except Exception:       # noqa: BLE001
                pass
    for p in pools:
        try:
            p.clear()
            if not p.waitForDone(int(timeout_ms)):
                clean = False
        except RuntimeError:
            pass
    mod = sys.modules.get("fillet.gui.launch_wizard.workers")
    if mod is not None:
        try:
            clean = bool(mod.shutdown_task_infrastructure(timeout_ms)) and clean
        except Exception:       # noqa: BLE001
            pass
    return clean


def _close_dbs(roots: Iterable) -> None:
    for w in roots:
        db = getattr(w, "_db", None)
        if db is not None and hasattr(db, "close"):
            try:
                db.close()
            except Exception:       # noqa: BLE001
                pass


def shutdown_gui(app, windows: Iterable = (), extra_timers: Iterable = (), timeout_ms: int = 3000,
                 delete_windows: bool = True) -> bool:
    """Tear the GUI down in a fixed order while the QApplication is still alive. Returns True when every worker stopped."""
    from qtpy.QtCore import QEvent
    from qtpy.QtWidgets import QApplication
    roots = [w for w in windows if w is not None]
    try:
        for w in QApplication.topLevelWidgets():
            if w not in roots:
                roots.append(w)
    except Exception:       # noqa: BLE001
        pass
    clean = True
    try:
        _stop_timers(roots, extra_timers)
        clean = _stop_threads(roots, timeout_ms) and clean
        clean = _stop_pools(roots, timeout_ms) and clean
        _close_dbs(roots)
        try:
            app.processEvents()            # deliver queued results of the stopped workers while their receivers exist
        except Exception:       # noqa: BLE001
            pass
        if delete_windows:
            for w in roots:
                try:
                    w.hide()
                    w.deleteLater()
                except RuntimeError:
                    pass
            for _ in range(3):
                app.processEvents()
                app.sendPostedEvents(None, int(QEvent.DeferredDelete))
    except Exception:       # noqa: BLE001 - teardown must never raise
        log.exception("GUI teardown problem")
        clean = False
    return clean


def finish(app, windows: Iterable, rc: int, extra_timers: Iterable = (), settings: Optional[object] = None) -> int:
    """Entry-point epilogue: ``shutdown_gui`` then, if a worker could not be stopped, leave without interpreter finalisation
    (destroying a running QThread aborts the process) after flushing settings and the fault log."""
    clean = shutdown_gui(app, windows, extra_timers)
    if not clean:
        import os
        try:
            if settings is not None:
                settings.sync()
            sys.stdout.flush()
            sys.stderr.flush()
        except Exception:       # noqa: BLE001
            pass
        os._exit(int(rc))
    return rc
