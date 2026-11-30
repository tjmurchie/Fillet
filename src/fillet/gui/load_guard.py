"""Supersede-safe bookkeeping for panels that load data on a QThread (W56).

Failure class this fixes (Tyler, 2026-11-26, Assembly tab): a panel's
``_refresh()`` began with ``if self._worker.isRunning(): return`` and disabled
its Refresh button until the worker's finished signal.  When a long load was
abandoned (user moved on to another taxon/tab) the worker kept running for
minutes, every later Refresh click silently did nothing, and the old result
was never shown -- "the load stopped and Refresh does nothing".

:class:`LoadSlot` replaces that pattern with a generation token:

* ``begin(worker)`` ALWAYS starts a fresh load: it asks the previous worker
  (if any) to cancel (cooperatively, via ``worker.cancel()`` when present),
  bumps the token and remembers the new worker.  The superseded worker is
  retained (strong ref) until it really stops so Qt never aborts with
  "QThread: Destroyed while thread is still running".
* ``is_current(token)`` lets the finished-callback ignore stale results
  without touching UI state, so a superseded load can never overwrite or
  stall the newest one.
* ``release(worker)`` drops the retained ref once the worker has delivered
  its (possibly stale) result.

The helper is Qt-light on purpose (plain Python + duck-typed workers) so it is
unit-testable without a display.
"""
from __future__ import annotations

from typing import Any, List, Optional

# W66: process-wide graveyard.  A QThread that is destroyed while it is still inside run() aborts the process
# ("QThread: Destroyed while thread is still running").  Per-panel retention is not enough: when the panel itself is
# collected (window closed, test finished, widget replaced) its own lists die with it and the thread with them.
_THREAD_GRAVEYARD: dict = {}


def keep_alive_until_finished(thread: Any) -> Any:
    """Hold a strong reference to *thread* until its own ``finished`` signal, independent of any widget.
    Call right after creating the (UNPARENTED) QThread and before ``start()``."""
    key = id(thread)
    _THREAD_GRAVEYARD[key] = thread
    try:
        thread.finished.connect(lambda _k=key: _THREAD_GRAVEYARD.pop(_k, None))   # key, not the thread: no ref cycle
    except Exception:
        pass
    return thread


class LoadSlot:
    def __init__(self) -> None:
        self._token: int = 0
        self._active: Optional[Any] = None
        self._retained: List[Any] = []

    @property
    def token(self) -> int:
        return self._token

    @property
    def active(self) -> Optional[Any]:
        return self._active

    def begin(self, worker: Any) -> int:
        """Register *worker* as the newest load; cancel+retain the previous one."""
        prev = self._active
        if prev is not None:
            try:
                cancel = getattr(prev, "cancel", None)
                if callable(cancel):
                    cancel()
            except Exception:
                pass
            try:
                if prev.isRunning() and prev not in self._retained:
                    self._retained.append(prev)
            except Exception:
                pass
        self._token += 1
        self._active = worker
        if worker not in self._retained:
            self._retained.append(worker)
        return self._token

    def is_current(self, token: int) -> bool:
        return token == self._token

    def release(self, worker: Any) -> None:
        """Drop the strong ref once *worker* has reported back."""
        try:
            if worker in self._retained:
                self._retained.remove(worker)
        except Exception:
            pass
        if self._active is worker:
            # keep `_active` pointing at it only while it can still be cancelled
            self._active = None

    def cancel_all(self) -> None:
        for w in list(self._retained):
            try:
                c = getattr(w, "cancel", None)
                if callable(c):
                    c()
            except Exception:
                pass
        self._token += 1  # invalidate every in-flight callback

    def retained(self) -> List[Any]:
        return list(self._retained)

    def wait_all(self, msecs: int = 3000) -> None:
        """Block briefly until retained workers stop (used on close/teardown)."""
        for w in list(self._retained):
            try:
                if w.isRunning():
                    w.wait(msecs)
            except Exception:
                pass
