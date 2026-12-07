"""Status-bar hint shown when the open .fillet has no GUI cache (1.1.1).

Without the precomputed cache (topn / damage / coverage tables or a ``.guicache`` sidecar) the Coverage, Damage and
Alignment tabs read thousands of reads' payloads live from disk, which can take a minute or more per node on a large
file on a network drive.  Files written by 1.1.1 carry the cache by default; older files or runs with
``[export] gui_cache = false`` do not.

The widget is small, dismissible (per file, per session) and never blocks the UI: the probe and the optional
build run on worker threads.  The build is the same builder as ``fillet add-gui-cache`` and writes a sidecar next to
the file, so it is offered only when that directory is writable (otherwise the hint shows the command only).
"""
from __future__ import annotations

import os
from typing import Optional, Set

from qtpy.QtCore import QThread, Signal
from qtpy.QtWidgets import QHBoxLayout, QLabel, QToolButton, QWidget

_SQLITE_MAGIC = b"SQLite format 3\x00"


def _is_sqlite(path: str) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(16) == _SQLITE_MAGIC
    except OSError:
        return False


def can_build_sidecar(path: str) -> bool:
    """True when the builder can write ``<path>.guicache`` (directory writable, or the sidecar already writable)."""
    from ..gui_cache import sidecar_path
    side = sidecar_path(path)
    try:
        if side.exists():
            return os.access(str(side), os.W_OK)
        return os.access(os.path.dirname(os.path.abspath(path)) or ".", os.W_OK)
    except OSError:
        return False


def build_command(path: str) -> str:
    q = '"' + path.replace('"', '\\"') + '"' if any(c in path for c in " \t'") else path
    return f"fillet add-gui-cache {q}"


class _ProbeWorker(QThread):
    probed = Signal(str, bool)          # path, cache_missing

    def __init__(self, path: str, parent=None) -> None:
        super().__init__(parent)
        self._path = path

    def run(self) -> None:
        missing = False
        try:
            if _is_sqlite(self._path):
                from ..gui_cache import has_gui_cache
                missing = not has_gui_cache(self._path)
        except Exception:
            missing = False             # never nag on a probe failure
        self.probed.emit(self._path, missing)


class _BuildWorker(QThread):
    progress = Signal(int, int, str)
    finished_ok = Signal(str, bool, str)   # path, success, message

    def __init__(self, path: str, parent=None) -> None:
        super().__init__(parent)
        self._path = path

    def run(self) -> None:
        msgs: list = []
        ok = False
        try:
            from ..gui_cache import BuildOptions, ensure_gui_cache, has_gui_cache
            ensure_gui_cache(self._path, ("topn", "damage", "coverage"), BuildOptions(threads=2),
                             warn=msgs.append,
                             progress=lambda d, t, n: self.progress.emit(int(d), int(t), str(n)))
            ok = has_gui_cache(self._path)
        except Exception as exc:        # ensure_gui_cache never raises; belt and braces
            msgs.append(f"{type(exc).__name__}: {exc}")
        self.finished_ok.emit(self._path, ok, "; ".join(msgs))


class GuiCacheHint(QWidget):
    """Compact hint + optional 'Build GUI cache' button + dismiss button.  Hidden unless a cache is missing."""

    cache_built = Signal(str)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self._label = QLabel()
        self._label.setStyleSheet("color: #e0b050; font-size: 8pt;")
        lay.addWidget(self._label)
        self._build_btn = QToolButton()
        self._build_btn.setText("Build GUI cache")
        self._build_btn.setStyleSheet("QToolButton { font-size: 8pt; }")
        self._build_btn.clicked.connect(self.start_build)
        lay.addWidget(self._build_btn)
        self._dismiss_btn = QToolButton()
        self._dismiss_btn.setText("✕")
        self._dismiss_btn.setToolTip("Hide this hint for this file")
        self._dismiss_btn.setStyleSheet("QToolButton { font-size: 8pt; }")
        self._dismiss_btn.clicked.connect(self.dismiss)
        lay.addWidget(self._dismiss_btn)
        self._path: Optional[str] = None
        self._dismissed: Set[str] = set()
        self._probe: Optional[_ProbeWorker] = None
        self._builder: Optional[_BuildWorker] = None
        self._retired: list = []
        self.setVisible(False)

    # -- public API ---------------------------------------------------------------
    def set_file(self, path: Optional[str]) -> None:
        """Called when a file is opened: hide, then probe in the background."""
        self._path = path
        self.setVisible(False)
        if not path or path in self._dismissed or not os.path.isfile(path):
            return
        w = _ProbeWorker(path, self)
        self._probe = w
        w.probed.connect(self._on_probed)
        w.finished.connect(lambda ww=w: self._retire(ww))
        w.start()

    def show_missing(self, path: str) -> None:
        """Show the hint for *path* now (used by the probe, and directly by tests)."""
        self._path = path
        writable = can_build_sidecar(path)
        cmd = build_command(path)
        self._label.setText("No GUI cache: node loads may be slow." + ("" if writable else f" Run: {cmd}"))
        self._label.setToolTip(
            "This file has no precomputed GUI cache, so the Coverage, Damage and Alignment tabs read reads from disk "
            f"on every node click. Build it once with:\n    {cmd}"
            + ("" if writable else "\n(the file's folder is read-only here, so it cannot be built from the viewer)"))
        self._build_btn.setVisible(writable)
        self._build_btn.setEnabled(True)
        self._build_btn.setText("Build GUI cache")
        self._dismiss_btn.setVisible(True)
        self.setVisible(True)

    def dismiss(self) -> None:
        if self._path:
            self._dismissed.add(self._path)
        self.setVisible(False)

    def start_build(self) -> None:
        if not self._path or self._builder is not None:
            return
        self._build_btn.setEnabled(False)
        self._label.setText("Building GUI cache in the background ...")
        w = _BuildWorker(self._path, self)
        self._builder = w
        w.progress.connect(self._on_progress)
        w.finished_ok.connect(self._on_built)
        w.finished.connect(lambda ww=w: self._retire(ww))
        w.start()

    # -- internals ----------------------------------------------------------------
    def _retire(self, w) -> None:
        if w is self._builder:
            self._builder = None
        if w is self._probe:
            self._probe = None
        self._retired.append(w)      # keep the Python object alive until the app closes (QThread safety)

    def _on_probed(self, path: str, missing: bool) -> None:
        if missing and path == self._path and path not in self._dismissed:
            self.show_missing(path)

    def _on_progress(self, done: int, total: int, note: str) -> None:
        pct = 100.0 * done / max(1, total)
        self._label.setText(f"Building GUI cache: {pct:.0f}%")

    def _on_built(self, path: str, ok: bool, message: str) -> None:
        if path != self._path:
            return
        if ok:
            self._label.setText("GUI cache built. Re-open the file (Reload) to use it.")
            self._build_btn.setVisible(False)
            self.cache_built.emit(path)
        else:
            self._label.setText("GUI cache could not be built." + (f" {message}" if message else ""))
            self._build_btn.setEnabled(True)
            self._build_btn.setText("Retry")
