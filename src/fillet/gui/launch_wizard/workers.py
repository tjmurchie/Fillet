"""Background validation, the "busy" overlay and the GIL switch-interval tweak.

``ValidationRunner`` runs :func:`fillet.wizard.validate.validate` (or a stand-in) on a ``QThreadPool`` thread
against a deep copy of the state, so the window never waits for file checks:

* debounced (default 300 ms) so a burst of edits starts one run;
* a generation counter makes the newest request win; older results are dropped;
* results come back through a queued signal on a QObject that is a child of the runner (itself a child of the
  window), so a result arriving after the window closed is dropped, never delivered to a dead widget;
* results are memoised by a fingerprint of the state, the sheet, the tiers and the stamps (size, mtime) of the
  files the state points at, so an unchanged request is answered without re-running;
* threads are never destroyed while running (a pool owns them).
"""
from __future__ import annotations

import copy
import hashlib
import json
import logging
import itertools
import os
import sys
import threading
import time
import weakref
from collections import OrderedDict
from contextlib import contextmanager
from typing import Any, Callable, Dict, Iterator, Optional, Sequence, Tuple

from qtpy.QtCore import QEventLoop, QObject, QRunnable, Qt, QThreadPool, QTimer, Signal
from qtpy.QtWidgets import QApplication, QFrame, QLabel, QProgressBar, QVBoxLayout, QWidget

log = logging.getLogger("fillet.gui.launch_wizard")

DEBOUNCE_MS = 300
OVERLAY_THRESHOLD_MS = 150
MEMO_LIMIT = 16
SWITCH_INTERVAL = 0.0005


def lower_switch_interval() -> None:
    """Let the GUI thread run between worker bytecodes (only ever lowers the interval)."""
    if sys.getswitchinterval() > 0.001:
        sys.setswitchinterval(SWITCH_INTERVAL)


lower_switch_interval()


# ---------------------------------------------------------------------------------------- fingerprints

def file_stamps(state: Any) -> Tuple[Tuple[str, int, int], ...]:
    """(path, size, mtime_ns) of every existing file or folder named by a string option or input value."""
    out = []
    values = []
    for table in (getattr(state, "options", {}), getattr(state, "inputs", {}), getattr(state, "databases", {})):
        values.extend(table.values())
    for value in values:
        items = value if isinstance(value, (list, tuple)) else [value]
        for item in items:
            if isinstance(item, str) and item[:1] in ("/", "~") and len(item) < 4096:
                path = os.path.expanduser(item)
                try:
                    st = os.stat(path)
                except OSError:
                    continue
                out.append((path, int(st.st_size), int(st.st_mtime_ns)))
    return tuple(sorted(set(out)))


def state_fingerprint(state: Any, sheet: Any = None) -> str:
    """Hash of everything the wizard would write for *state* (plus the sheet and a few flags)."""
    try:
        from fillet.wizard.profile import to_profile_dict
        body = json.dumps(to_profile_dict(state), sort_keys=True, default=str)
    except Exception:
        body = repr(sorted(getattr(state, "options", {}).items(), key=lambda kv: str(kv[0])))
    extra = [getattr(state, "workflow", ""), getattr(state, "name", ""), getattr(state, "description", ""),
             str(getattr(state, "read_only", False)),
             json.dumps(getattr(state, "inputs", {}), sort_keys=True, default=str),
             json.dumps(getattr(state, "databases", {}), sort_keys=True, default=str),
             json.dumps(getattr(state, "plausibility", {}), sort_keys=True, default=str),
             json.dumps(getattr(state, "outputs", {}), sort_keys=True, default=str),
             json.dumps(getattr(state, "compute", {}), sort_keys=True, default=str),
             json.dumps(getattr(state, "launch", {}), sort_keys=True, default=str)]
    if sheet is not None:
        extra.append(json.dumps([getattr(sheet, "columns", []), getattr(sheet, "rows", [])], default=str))
    return hashlib.sha1("\x1f".join([body] + extra).encode("utf-8", "replace")).hexdigest()


# ---------------------------------------------------------------------------------------- validation

class _Bridge(QObject):
    """Worker -> GUI hand-off: emitted from the pool thread, delivered on the GUI thread."""

    ready = Signal(int, object, object)     # generation, Report or None, error text or None


class _Job(QRunnable):
    def __init__(self, fn: Callable[..., Any], gen: int, state: Any, tiers: Sequence[str],
                 kwargs: Dict[str, Any], bridge: _Bridge) -> None:
        super().__init__()
        self.setAutoDelete(True)
        self._fn, self._gen, self._state = fn, gen, state
        self._tiers, self._kwargs, self._bridge = tuple(tiers), kwargs, bridge

    def run(self) -> None:
        report, error = None, None
        try:
            report = self._fn(self._state, tiers=self._tiers, **self._kwargs)
        except BaseException as exc:    # noqa: BLE001 - reported through the signal, never lost
            error = "%s: %s" % (type(exc).__name__, exc)
        try:
            self._bridge.ready.emit(self._gen, report, error)
        except RuntimeError:
            pass                        # the window is gone; drop the result


def _default_validate(state: Any, tiers: Sequence[str], **kwargs: Any) -> Any:
    from fillet.wizard.validate import validate
    return validate(state, tiers, **kwargs)


class ValidationRunner(QObject):
    """Debounced, newest-wins, memoised background validation.

    ``snapshot`` returns ``(state, kwargs)`` on the GUI thread: the live state and the extra keyword arguments for
    the validator (``sheet=...``, ``folder=...``). The runner deep-copies both before handing them to the worker.
    """

    started = Signal()
    finished = Signal(object)       # Report
    failed = Signal(str)

    def __init__(self, parent: QObject, snapshot: Callable[[], Tuple[Any, Dict[str, Any]]],
                 validate_fn: Optional[Callable[..., Any]] = None, tiers: Sequence[str] = ("cheap", "medium"),
                 debounce_ms: int = DEBOUNCE_MS) -> None:
        super().__init__(parent)
        self._snapshot = snapshot
        self._fn = validate_fn or _default_validate
        self.tiers = tuple(tiers)
        self._gen = 0
        self._inflight = 0
        self._closed = False
        self._memo: "OrderedDict[str, Any]" = OrderedDict()
        self._key_by_gen: Dict[int, str] = {}
        self.runs = 0                   # validator calls started
        self.memo_hits = 0
        self.dropped = 0                # stale results discarded
        self.last_report: Any = None
        self._pool = QThreadPool(self)
        self._pool.setMaxThreadCount(1)
        self._bridge = _Bridge(self)
        self._bridge.ready.connect(self._on_ready, Qt.ConnectionType.QueuedConnection)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(int(debounce_ms))
        self._timer.timeout.connect(self.run_now)

    # ------------------------------------------------------------------ requests

    def request(self) -> None:
        """Ask for a validation; a burst of requests collapses into one run after the debounce interval."""
        if not self._closed:
            self._timer.start()

    def run_now(self) -> None:
        if self._closed:
            return
        self._timer.stop()
        try:
            state, kwargs = self._snapshot()
            state = copy.deepcopy(state)
            kwargs = copy.deepcopy(kwargs)
        except Exception as exc:    # noqa: BLE001
            log.exception("could not snapshot the wizard state for validation")
            self.failed.emit("%s: %s" % (type(exc).__name__, exc))
            return
        self._gen += 1
        gen = self._gen
        key = hashlib.sha1(repr((state_fingerprint(state, kwargs.get("sheet")), self.tiers, file_stamps(state),
                                 sorted((k, repr(v)) for k, v in kwargs.items() if k != "sheet"))).encode()).hexdigest()
        cached = self._memo.get(key)
        if cached is not None:
            self.memo_hits += 1
            self._memo.move_to_end(key)
            self.last_report = cached
            self.finished.emit(cached)
            return
        self._key_by_gen[gen] = key
        self.runs += 1
        self._inflight += 1
        self.started.emit()
        self._pool.start(_Job(self._fn, gen, state, self.tiers, kwargs, self._bridge))

    def _on_ready(self, gen: int, report: Any, error: Any) -> None:
        self._inflight = max(0, self._inflight - 1)
        key = self._key_by_gen.pop(gen, None)
        if self._closed or gen != self._gen:
            self.dropped += 1
            return
        if error is not None or report is None:
            log.error("validation failed: %s", error)
            self.failed.emit(str(error or "no report"))
            return
        if key:
            self._memo[key] = report
            while len(self._memo) > MEMO_LIMIT:
                self._memo.popitem(last=False)
        self.last_report = report
        self.finished.emit(report)

    # ------------------------------------------------------------------ lifecycle

    def idle(self) -> bool:
        return not self._timer.isActive() and self._inflight == 0

    def wait_idle(self, timeout_s: float = 10.0) -> bool:
        """Process events until nothing is pending or running (tests). True when idle in time."""
        end = time.monotonic() + timeout_s
        while not self.idle():
            if time.monotonic() > end:
                return False
            QApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 20)
            time.sleep(0.005)
        QApplication.processEvents()
        return True

    def shutdown(self) -> None:
        """Stop accepting work and drop late results. Does not wait for a running job."""
        self._closed = True
        self._timer.stop()


# ---------------------------------------------------------------------------------------- generic tasks

_TASK_POOL: Optional[QThreadPool] = None
_TASK_LOCK = threading.Lock()
_TASK_PENDING = 0


def _task_pool() -> QThreadPool:
    global _TASK_POOL
    if _TASK_POOL is not None:
        # The module-level pool can be destroyed under us when the QApplication that existed at creation time
        # is torn down (several applications in one process); probe it and make a fresh one if so.
        try:
            _TASK_POOL.maxThreadCount()
        except RuntimeError:
            _TASK_POOL = None
    if _TASK_POOL is None:
        _TASK_POOL = QThreadPool()
        _TASK_POOL.setMaxThreadCount(2)
    return _TASK_POOL


def shutdown_task_infrastructure(timeout_ms: int = 3000) -> bool:
    """End-of-process teardown of the two module-level objects (the shared task pool and the GUI-thread bridge).

    Left alone they are destroyed during interpreter finalisation, after the QApplication is gone, which is the classic
    intermittent exit crash. Waits (bounded) for running jobs, then drops both. True when nothing is still running."""
    global _TASK_POOL, _BRIDGE
    clean = True
    pool, _TASK_POOL = _TASK_POOL, None
    if pool is not None:
        try:
            pool.clear()
            clean = bool(pool.waitForDone(int(timeout_ms)))
        except RuntimeError:
            pass
    bridge, _BRIDGE = _BRIDGE, None
    if bridge is not None:
        try:
            bridge.deleteLater()
        except RuntimeError:
            pass
    _KEEP.clear()
    return clean


class _TaskBridge(QObject):
    """One long-lived GUI-thread object that receives every finished job and routes it to its runner.

    A worker thread must never touch a runner (a QObject owned by a page that can be destroyed at any moment) or
    emit one of its signals: the emit would race with the destruction. It only emits this bridge's signal, which
    is never destroyed, and the routing to a still-alive runner happens on the GUI thread.
    """

    done = Signal(object, object, int, object, object, int)        # ..., result, error, token of the job's function
    call = Signal(object, str, object)          # weak reference to an owner, name of its signal, argument tuple

    def __init__(self) -> None:
        super().__init__()
        self.done.connect(self._route, Qt.ConnectionType.QueuedConnection)
        self.call.connect(self._route_call, Qt.ConnectionType.QueuedConnection)

    def _route_call(self, owner_ref: Any, name: str, args: Any) -> None:
        owner = owner_ref()
        if owner is None:
            return
        try:
            getattr(owner, name).emit(*args)    # RuntimeError when the C++ object is already deleted
        except RuntimeError:
            return

    def _route(self, runner_id: Any, key: Any, gen: int, result: Any, error: Any, token: int) -> None:
        # The job's function (its closure may hold widgets) is released here, on the GUI thread, and never on the
        # pool thread, where dropping the last reference would delete a widget from the wrong thread.
        try:
            self._route_result(runner_id, key, gen, result, error)
        finally:
            _KEEP.pop(token, None)

    def _route_result(self, runner_id: Any, key: Any, gen: int, result: Any, error: Any) -> None:
        ref = _RUNNERS.get(runner_id)
        runner = ref() if ref is not None else None
        if runner is None:
            return
        try:
            runner.objectName()         # raises RuntimeError when the C++ object is already deleted
        except RuntimeError:
            _RUNNERS.pop(runner_id, None)
            return
        runner._deliver(key, gen, result, error)


_RUNNERS: Dict[int, "weakref.ReferenceType[TaskRunner]"] = {}
_KEEP: Dict[int, Callable[[], Any]] = {}
_TOKENS = itertools.count(1)
_BRIDGE: Optional[_TaskBridge] = None


def _task_bridge() -> _TaskBridge:
    global _BRIDGE
    if _BRIDGE is not None:
        try:
            _BRIDGE.objectName()
        except RuntimeError:
            _BRIDGE = None
    if _BRIDGE is None:
        _BRIDGE = _TaskBridge()         # created on the GUI thread (submit is a GUI-thread call)
    return _BRIDGE


def gui_emitter(owner: QObject, signal_name: str) -> Callable[..., None]:
    """A function a worker thread can call to emit ``owner.<signal_name>`` on the GUI thread.

    Call this on the GUI thread. The worker never touches *owner* (it may be destroyed at any moment, and emitting
    a signal of a QObject while it is destroyed corrupts memory); the emit happens on the GUI thread only when the
    owner is still alive.
    """
    bridge = _task_bridge()
    ref = weakref.ref(owner)

    def emit(*args: Any) -> None:
        try:
            bridge.call.emit(ref, signal_name, args)
        except RuntimeError:
            pass

    return emit


class _TaskJob(QRunnable):
    def __init__(self, bridge: _TaskBridge, runner_id: int, key: str, gen: int, fn: Callable[[], Any]) -> None:
        super().__init__()
        self.setAutoDelete(True)
        self._bridge, self._runner_id, self._key, self._gen = bridge, runner_id, key, gen
        self._token = next(_TOKENS)
        _KEEP[self._token] = fn                 # owned by this registry until the GUI thread has the result

    def run(self) -> None:
        global _TASK_PENDING
        result, error = None, None
        fn = _KEEP.get(self._token)
        try:
            result = fn()
        except BaseException as exc:    # noqa: BLE001 - delivered to the callback, never lost
            error = "%s: %s" % (type(exc).__name__, exc)
        fn = None                       # the registry holds the last reference, released on the GUI thread
        try:
            self._bridge.done.emit(self._runner_id, self._key, self._gen, result, error, self._token)
        except RuntimeError:
            pass                        # the bridge is gone (interpreter shutdown); drop the result
        finally:
            with _TASK_LOCK:
                _TASK_PENDING -= 1


class TaskRunner(QObject):
    """Run small blocking jobs (file stats, sheet parsing, database inspection) off the GUI thread.

    ``submit(key, fn, callback)`` runs ``fn()`` on a shared two-thread pool and calls ``callback(result, error)`` on the
    GUI thread. A newer submit with the same *key* makes the older result be dropped (newest wins). The owner of the
    runner is its parent, so a result that arrives after the owner was destroyed is never delivered.
    """

    def __init__(self, parent: Optional[QObject] = None) -> None:
        super().__init__(parent)
        self._gen: Dict[str, int] = {}
        self._callbacks: Dict[Tuple[str, int], Callable[[Any, Optional[str]], None]] = {}
        self.dropped = 0
        self._id = next(_TOKENS)
        # A weakref callback (pure Python) forgets the runner; connecting a Python slot to ``destroyed`` would run
        # Python code while the object is being finalized (a crash when that happens inside garbage collection).
        _RUNNERS[self._id] = weakref.ref(self, lambda _ref, rid=self._id: _RUNNERS.pop(rid, None))

    def submit(self, key: str, fn: Callable[[], Any], callback: Callable[[Any, Optional[str]], None]) -> None:
        global _TASK_PENDING
        gen = self._gen.get(key, 0) + 1
        self._gen[key] = gen
        self._callbacks[(key, gen)] = callback
        with _TASK_LOCK:
            _TASK_PENDING += 1
        _task_pool().start(_TaskJob(_task_bridge(), self._id, key, gen, fn))

    def _deliver(self, key: Any, gen: int, result: Any, error: Any) -> None:
        callback = self._callbacks.pop((key, gen), None)
        if callback is None or gen != self._gen.get(key):
            self.dropped += 1
            return
        callback(result, error)

    def busy_keys(self) -> int:
        return len(self._callbacks)


def tasks_pending() -> int:
    with _TASK_LOCK:
        return _TASK_PENDING


def wait_for_tasks(timeout_s: float = 10.0) -> bool:
    """Process events until every :class:`TaskRunner` job has finished and been delivered (tests). True when idle."""
    end = time.monotonic() + timeout_s
    while True:
        QApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 20)
        if tasks_pending() == 0:
            QApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 20)
            QApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 20)
            return True
        if time.monotonic() > end:
            return False
        time.sleep(0.003)


# ---------------------------------------------------------------------------------------- busy overlay

_LAST: Dict[str, float] = {}
_COUNT: Dict[str, int] = {}


def last_duration(key: str) -> Optional[float]:
    """Seconds the most recent ``busy(key=...)`` block took (None when it never ran)."""
    return _LAST.get(key)


def run_count(key: str) -> int:
    return _COUNT.get(key, 0)


class LoadingOverlay(QFrame):
    """A translucent "Loading ..." panel with an indeterminate bar covering its parent widget."""

    def __init__(self, parent: QWidget) -> None:
        super().__init__(parent)
        self.setObjectName("loadingOverlay")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self.setStyleSheet("QFrame#loadingOverlay { background: rgba(20, 24, 32, 150); }")
        lay = QVBoxLayout(self)
        lay.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.label = QLabel("Loading ...")
        self.label.setObjectName("loadingText")
        self.label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.label.setStyleSheet("color: #ffffff; font-size: 15px; font-weight: 600; background: transparent;")
        self.bar = QProgressBar()
        self.bar.setRange(0, 0)
        self.bar.setTextVisible(False)
        self.bar.setFixedWidth(260)
        lay.addWidget(self.label)
        lay.addWidget(self.bar, 0, Qt.AlignmentFlag.AlignHCenter)
        self.hide()

    def show_text(self, text: str) -> None:
        self.label.setText(text)
        self.setGeometry(self.parentWidget().rect())
        self.raise_()
        self.show()


def _overlay_for(parent: Optional[QWidget]) -> Optional[LoadingOverlay]:
    if parent is None:
        return None
    overlay = getattr(parent, "_loading_overlay", None)
    if overlay is None:
        overlay = LoadingOverlay(parent)
        parent._loading_overlay = overlay      # one overlay per host widget
    return overlay


@contextmanager
def busy(label: str, parent: Optional[QWidget] = None, *, key: Optional[str] = None, heavy: bool = False,
         status: Optional[Callable[[str], None]] = None) -> Iterator[None]:
    """Wrap blocking GUI-thread work: wait cursor, and a "Loading <label> ..." overlay when the work is known
    to be heavy or the previous run of the same *key* took longer than 150 ms (self-calibrating). The cursor
    and overlay are always restored, also when the block raises."""
    key = key or label
    show = heavy or (_LAST.get(key, 0.0) * 1000.0 > OVERLAY_THRESHOLD_MS)
    text = "Loading %s ..." % label
    app = QApplication.instance()
    overlay = _overlay_for(parent) if show else None
    if app is not None:
        app.setOverrideCursor(Qt.CursorShape.WaitCursor)
    if status is not None:
        try:
            status(text)
        except Exception:       # noqa: BLE001 - a status callback must never break the work
            pass
    if overlay is not None:
        try:
            overlay.show_text(text)
        except RuntimeError:
            overlay = None
    if app is not None and (show or status is not None):
        app.processEvents(QEventLoop.ProcessEventsFlag.ExcludeUserInputEvents)
    t0 = time.perf_counter()
    try:
        yield
    finally:
        dt = time.perf_counter() - t0
        _LAST[key] = dt
        _COUNT[key] = _COUNT.get(key, 0) + 1
        if overlay is not None:
            try:
                overlay.hide()
            except RuntimeError:
                pass
        if app is not None:
            app.restoreOverrideCursor()
        (log.info if dt * 1000.0 >= OVERLAY_THRESHOLD_MS else log.debug)("loaded %s in %.3f s", label, dt)
