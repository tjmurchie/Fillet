"""Background workers for the alignment window (QThread; no widgets)."""
from __future__ import annotations

import threading
from typing import Optional

from qtpy.QtCore import QThread, Signal

from ..alnview.provider import AlignmentProvider

# W66: every worker below is kept alive here from start() until its OWN ``finished`` signal, and is never parented to a
# widget.  A QThread that is destroyed while it is still inside run() aborts the whole process ("QThread: Destroyed while
# thread is still running"); that happened when a window/canvas (the parent) was closed and garbage-collected in the
# microseconds between a worker emitting its last signal and returning from run(), because the owner had already dropped
# the worker from its own list on that signal.  (Same remedy as the W60 overlay-loader graveyard.)
_LIVE_WORKERS: set = set()


class _GraveyardThread(QThread):
    def __init__(self, parent=None):
        super().__init__(None)              # never parented: widget teardown cannot delete a running thread
        self._owner_hint = parent           # kept only for debugging; no Qt ownership

    def start(self, *args):                                  # noqa: D401
        _LIVE_WORKERS.add(self)
        self.finished.connect(self._reap)
        super().start(*args)

    def _reap(self) -> None:
        _LIVE_WORKERS.discard(self)


class JobWorker(_GraveyardThread):
    """W68: runs ONE callable off the GUI thread and reports ``done(kind, token, result, error_text)``.

    Every slow thing the window used to do inside a paint or a view change (window query + lane packing, payload decodes,
    reference-letter fetches, gene lookups, read-id lookups, opening probes) goes through this class.  The caller stamps a
    generation *token*; the receiving slot drops results whose token is no longer current, and the callable receives a
    ``cancelled()`` predicate it can poll between phases so a superseded job stops early."""
    done = Signal(str, int, object, str)

    def __init__(self, kind: str, token: int, fn, is_current=None, parent=None):
        super().__init__(parent)
        self.kind, self.token, self.fn, self._is_current = kind, int(token), fn, is_current
        self._cancel = threading.Event()

    def cancel(self) -> None:
        self._cancel.set()

    def cancelled(self) -> bool:
        if self._cancel.is_set():
            return True
        try:
            return bool(self._is_current is not None and not self._is_current())
        except Exception:
            return False

    def run(self) -> None:                                   # noqa: D401
        try:
            res = self.fn(self.cancelled)
        except Exception as exc:                             # surfaced to the UI, never raised in the thread
            self.done.emit(self.kind, self.token, None, f"{type(exc).__name__}: {exc}")
            return
        self.done.emit(self.kind, self.token, res, "")


class IndexWorker(_GraveyardThread):
    """Builds/resumes the ``.alnidx`` sidecar.  Cancellable; resumable on the next run."""
    progress = Signal(int, int)        # last rowid processed, max rowid
    finishedIndex = Signal(bool)       # True = complete, False = cancelled
    failed = Signal(str)

    def __init__(self, provider: AlignmentProvider, parent=None, *, chunk: int = 500):
        super().__init__(parent)
        self.provider = provider
        self.chunk = chunk
        self._cancel = threading.Event()

    def cancel(self) -> None:
        self._cancel.set()

    def run(self) -> None:                                   # noqa: D401
        try:
            done = self.provider.ensure_index(progress=lambda a, b: self.progress.emit(int(a), int(b)),
                                              cancel=self._cancel, chunk=self.chunk)
        except Exception as exc:                             # surfaced to the UI, never raised in the thread
            self.failed.emit(f"{type(exc).__name__}: {exc}")
            return
        self.finishedIndex.emit(bool(done))


class TaxonIndexWorker(_GraveyardThread):
    """W56: lazy path -- indexes ONLY the selected taxon's (and descendants') reads into the sidecar as a partial
    index (indexed probes on read_assignment.assigned_taxid; bounded rowid-scan fallback when that index is
    missing).  Cancellable and resumable; the window renders as soon as it reports ``finishedTaxon(True)``."""
    progress = Signal(int, int)        # reads done, reads expected (or rowid, max rowid in scan fallback)
    finishedTaxon = Signal(bool)       # True = node fully covered, False = cancelled
    failed = Signal(str)

    def __init__(self, provider: AlignmentProvider, taxid, parent=None, *, chunk: int = 500):
        super().__init__(parent)
        self.provider, self.taxid, self.chunk = provider, taxid, chunk
        self._cancel = threading.Event()

    def cancel(self) -> None:
        self._cancel.set()

    def run(self) -> None:                                   # noqa: D401
        try:
            done = self.provider.ensure_taxon(self.taxid, progress=lambda a, b: self.progress.emit(int(a), int(b)),
                                              cancel=self._cancel, chunk=self.chunk)
        except Exception as exc:
            self.failed.emit(f"{type(exc).__name__}: {exc}")
            return
        self.finishedTaxon.emit(bool(done))


class StrandWorker(_GraveyardThread):
    """W44: resolves unknown read strands against the real reference (blastdbcmd fetch, up to a 5 s timeout) off the
    GUI thread.  The canvas draws the reads as 'resolving' meanwhile and swaps the result in when it arrives."""
    resolved = Signal(int, str, object)     # token, accession, rows (strand-resolved copies)

    def __init__(self, provider: AlignmentProvider, rows, accession: str, token: int, parent=None, is_current=None):
        super().__init__(parent)
        self.provider, self.rows, self.accession, self.token = provider, list(rows), accession, int(token)
        self._is_current = is_current            # W68: poll between clusters/reads; a stale pass stops early

    def run(self) -> None:
        try:
            cancel = (lambda: not self._is_current()) if self._is_current is not None else None
            out = self.provider._resolve_strands(self.rows, self.accession, cancel=cancel)
        except Exception:
            out = self.rows
        self.resolved.emit(self.token, self.accession, out)


class AnnotationFetchWorker(_GraveyardThread):
    """W61: downloads ONE GenBank record into the annotation cache.  Started only from an explicit click (after the
    user has seen the URL and the size estimate); bounded by a timeout; failures come back as readable text."""
    done = Signal(str, str, str)        # accession, path ('' on failure), error text ('' on success)

    def __init__(self, accession: str, method: str = "efetch", cache_dir=None, parent=None, *, timeout: float = 30.0,
                 opener=None):
        super().__init__(parent)
        self.accession, self.method, self.cache_dir, self.timeout, self.opener = accession, method, cache_dir, \
            timeout, opener

    def run(self) -> None:
        from ..alnview import annot
        try:
            if self.method == "flyguide":
                self._run_flyguide(annot)
            else:
                path = annot.fetch_genbank(self.accession, self.cache_dir, timeout=self.timeout, opener=self.opener)
                self.done.emit(self.accession, str(path), "")
        except Exception as exc:
            self.done.emit(self.accession, "", f"{exc}")

    def _run_flyguide(self, annot) -> None:
        import subprocess
        import tempfile
        from pathlib import Path
        cache = Path(self.cache_dir) if self.cache_dir else annot.default_annotation_cache_dir()
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="fillet_flyguide_") as out:
            cmd = annot.flyguide_fetch_command([self.accession], cache, out, annot.FLYGUIDE_SCRIPT.parent)
            res = subprocess.run(["nice", "-n", "19"] + cmd, capture_output=True, text=True,
                                 timeout=max(60.0, self.timeout * 4))
        got = annot.GenBankCacheProvider(cache).path_for(self.accession)
        if res.returncode != 0 or got is None:
            tail = (res.stderr or res.stdout or "").strip().splitlines()[-1:] or ["no output"]
            raise RuntimeError(f"FlyGuide did not produce a GenBank file for {self.accession}: {tail[0]}")
        self.done.emit(self.accession, str(got), "")


class OverviewWorker(_GraveyardThread):
    """Whole-reference depth (can take ~1 s for a 500k-read taxon, so it is off the GUI thread)."""
    ready = Signal(str, object, object)     # accession, edges, depth

    def __init__(self, provider: AlignmentProvider, taxid, accession: str, ref_len: int,
                 sample: Optional[str], scope: str, nbins: int = 700, parent=None):
        super().__init__(parent)
        self.provider, self.taxid, self.accession = provider, taxid, accession
        self.ref_len, self.sample, self.scope, self.nbins = ref_len, sample, scope, nbins

    def run(self) -> None:
        try:
            edges, depth = self.provider.depth_bins(self.taxid, self.accession, 0, self.ref_len, self.nbins,
                                                    sample=self.sample, scope=self.scope)
        except Exception:
            return
        self.ready.emit(self.accession, edges, depth)
