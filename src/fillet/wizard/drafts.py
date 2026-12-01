"""Wizard drafts (no Qt): autosaved copies of the run being set up, so work survives a crash or an accidental close.

One *session* is one wizard window. Its folder under the drafts root holds::

    manifest.json        session id, times, run name, workflow, current page, per-page stamps, state
    draft.toml           the run profile as it stands (the normal versioned profile text)
    sheet.tsv            the edited sample sheet, when it differs from its file on disk
    fossil.tsv           the edited fossil table, when it is not saved to a file
    lease.json           pid, host name and a heartbeat: tells a live window from a crashed one
    history/NNNNNN_<time>_<kind>/   snapshots of the same files (draft.toml, sheet.tsv, fossil.tsv, meta.json)

The root is ``$FILLET_DRAFTS_DIR`` when set, else ``$XDG_CONFIG_HOME/fillet/wizard_drafts`` (else ``~/.config/...``).

Rules that keep user work safe:

* every file is written atomically (temporary file in the same folder, then rename);
* history keeps the newest ``HISTORY_LIMIT`` automatic snapshots plus the newest snapshot of each page change; only
  automatic snapshots (kinds ``auto`` and ``page``) are ever pruned, and never in a session that is kept;
* saved, close, restore and recover snapshots are never pruned;
* the only thing ever deleted is a whole session folder, and only when the user chooses "Delete draft" and confirms
  (:func:`discard`): it must sit directly in the drafts folder, hold a manifest, not be a symlink and not belong to an
  open window. Deleted drafts cannot be recovered. Everything else is kept.
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import io
import json
import os
import shutil
import socket
import tempfile
import threading
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

ENV_DIR = "FILLET_DRAFTS_DIR"
HISTORY_LIMIT = 20
PRUNABLE_KINDS = ("auto", "page")
LEASE_TTL = 90.0                    # seconds a heartbeat from another computer counts as alive
SAME_HOST_TTL = 3600.0              # a heartbeat from this computer counts as alive this long while its process exists
DISCARDED = "_discarded"            # legacy: older versions moved discarded drafts here; nothing is moved there now
OPEN, CLOSED_CLEAN, CLOSED_UNSAVED = "open", "closed_clean", "closed_unsaved"

MANIFEST = "manifest.json"
PROFILE = "draft.toml"
SHEET = "sheet.tsv"
FOSSIL = "fossil.tsv"
LEASE = "lease.json"
HISTORY = "history"


# ------------------------------------------------------------------------------------------------ locations

def drafts_root() -> Path:
    env = (os.environ.get(ENV_DIR) or "").strip()
    if env:
        return Path(env).expanduser()
    base = (os.environ.get("XDG_CONFIG_HOME") or "").strip()
    home = Path(base).expanduser() if base else Path.home() / ".config"
    return home / "fillet" / "wizard_drafts"


def now_text() -> str:
    return _dt.datetime.now().replace(microsecond=0).isoformat()


def new_session_id() -> str:
    return "%s_%s" % (_dt.datetime.now().strftime("%Y%m%d-%H%M%S"), uuid.uuid4().hex[:6])


def _atomic_write(target: Path, text: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".%s." % target.name, suffix=".tmp", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _read_json(path: Path) -> Optional[Dict[str, Any]]:
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _read_text(path: Path) -> Optional[str]:
    try:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            return fh.read()
    except OSError:
        return None


# ------------------------------------------------------------------------------------------------ sheets as text

def sheet_to_text(columns: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(list(columns))
    width = len(columns)
    for row in rows:
        writer.writerow(list(row) + [""] * (width - len(row)))
    return buf.getvalue()


def sheet_from_text(text: str) -> "tuple[List[str], List[List[str]]]":
    """Columns and rows of a draft side file, every row kept exactly (including empty ones)."""
    table = [list(r) for r in csv.reader(io.StringIO(text, newline=""), delimiter="\t")]
    if not table:
        return [], []
    return table[0], table[1:]


# ------------------------------------------------------------------------------------------------ data

@dataclass
class DraftData:
    """What a session or snapshot holds."""

    profile_text: str
    sheet_text: Optional[str] = None
    fossil_text: Optional[str] = None
    meta: Dict[str, Any] = field(default_factory=dict)


@dataclass
class Snapshot:
    name: str                       # folder name under history/
    seq: int
    kind: str
    time: str
    page_key: str
    run_name: str
    path: Path


@dataclass
class DraftInfo:
    """One session as the recovery list shows it."""

    session_id: str
    path: Path
    name: str
    workflow: str
    page_key: str
    started: str
    updated: str
    state: str
    deferred: bool
    kept: bool
    n_samples: Optional[int]
    unsaved_sheet: bool
    has_sheet: bool
    has_fossil: bool
    live: bool
    manifest: Dict[str, Any]

    @property
    def crashed(self) -> bool:
        """Not live and never closed: the window or the computer went away."""
        return not self.live and self.state == OPEN

    @property
    def recoverable(self) -> bool:
        return not self.live and self.state in (OPEN, CLOSED_UNSAVED)

    @property
    def status_text(self) -> str:
        if self.live:
            return "open in another window"
        if self.state == OPEN:
            return "window closed unexpectedly"
        if self.state == CLOSED_UNSAVED:
            return "closed with unsaved changes"
        return "saved and closed"


# ------------------------------------------------------------------------------------------------ lease

def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    return True


def lease_is_live(lease: Optional[Dict[str, Any]], *, now: Optional[float] = None) -> bool:
    """True when *lease* belongs to a window that is still running (see the module text for the two clocks)."""
    if not lease:
        return False
    now = time.time() if now is None else now
    try:
        age = now - float(lease.get("heartbeat", 0))
        pid = int(lease.get("pid", 0))
    except (TypeError, ValueError):
        return False
    if age < 0:
        age = 0.0
    if lease.get("host") == socket.gethostname():
        if not (age < SAME_HOST_TTL and _pid_alive(pid)):
            return False
        recorded = str(lease.get("starttime") or "")
        if recorded:                    # a reused process id has another start time: that window is gone
            from .runctl import read_starttime
            current = read_starttime(pid)
            if current is not None and current != recorded:
                return False
        return True
    return age < LEASE_TTL


def _line_count(path: str) -> Optional[int]:
    """Rows of a delimited text file (lines minus the header), cheaply; None when unknown."""
    if not path or not path.lower().endswith((".tsv", ".csv", ".txt")):
        return None
    try:
        with open(os.path.expanduser(path), "rb") as fh:
            lines = sum(1 for line in fh if line.strip())
    except OSError:
        return None
    return max(0, lines - 1)


# ------------------------------------------------------------------------------------------------ session

def _locked(method):
    """Serialise a session method (a window writes drafts from a worker thread while the GUI thread may close it)."""
    import functools

    @functools.wraps(method)
    def run(self, *args, **kwargs):
        with self.lock:
            return method(self, *args, **kwargs)
    return run


class DraftSession:
    """The drafts of one wizard window. Creating it does not touch the disk; the first :meth:`write` does."""

    def __init__(self, root: Optional[os.PathLike] = None, session_id: Optional[str] = None) -> None:
        self.root = Path(root) if root is not None else drafts_root()
        self.session_id = session_id or new_session_id()
        self.dir = self.root / self.session_id
        self.started = now_text()
        self._pages: Dict[str, Dict[str, str]] = {}
        self._last_hash: Optional[str] = None
        self._seq = 0
        self.last_saved: Optional[str] = None
        self.lock = threading.RLock()
        existing = _read_json(self.dir / MANIFEST)
        if existing:
            self.started = str(existing.get("started") or self.started)
            pages = existing.get("pages")
            if isinstance(pages, dict):
                self._pages = {str(k): dict(v) for k, v in pages.items() if isinstance(v, dict)}
        self._seq = max([s.seq for s in self.snapshots()] + [0])
        snaps = self.snapshots()
        if snaps:
            meta = _read_json(snaps[-1].path / "meta.json") or {}
            self._last_hash = meta.get("hash")

    # ------------------------------------------------------------------ lease

    def acquire_lease(self) -> None:
        self.heartbeat()

    def heartbeat(self) -> None:
        from .runctl import read_starttime
        text = json.dumps({"session_id": self.session_id, "pid": os.getpid(), "host": socket.gethostname(),
                           "heartbeat": time.time(), "starttime": read_starttime(os.getpid()) or ""})
        _atomic_write(self.dir / LEASE, text)

    # ------------------------------------------------------------------ writing

    def visit(self, page_key: str) -> None:
        if page_key:
            self._pages.setdefault(page_key, {})["visited"] = now_text()

    def manifest(self) -> Dict[str, Any]:
        return _read_json(self.dir / MANIFEST) or {}

    def _write_manifest(self, data: Dict[str, Any]) -> None:
        _atomic_write(self.dir / MANIFEST, json.dumps(data, indent=1, sort_keys=True))

    @_locked
    def write(self, profile_text: str, *, sheet_text: Optional[str] = None, fossil_text: Optional[str] = None,
              page_key: str = "", kind: str = "auto", run_name: str = "", workflow: str = "",
              n_samples: Optional[int] = None, profile_path: Optional[str] = None, sheet_source: Optional[str] = None,
              metadata_path: str = "", unsaved_sheet: bool = False, state: str = OPEN) -> bool:
        """Store the current draft; returns True when a history snapshot was added (identical content adds none)."""
        stamp = now_text()
        if page_key:
            entry = self._pages.setdefault(page_key, {})
            entry.setdefault("visited", stamp)
            entry["saved"] = stamp
        digest = hashlib.sha256("\0".join([profile_text, sheet_text or "", fossil_text or ""]).encode("utf-8")).hexdigest()
        self.dir.mkdir(parents=True, exist_ok=True)
        # side files first, then the profile, then the manifest that points at them
        if sheet_text is not None:
            _atomic_write(self.dir / SHEET, sheet_text)
        if fossil_text is not None:
            _atomic_write(self.dir / FOSSIL, fossil_text)
        _atomic_write(self.dir / PROFILE, profile_text)
        old = self.manifest()
        data = {
            "session_id": self.session_id, "started": self.started, "updated": stamp,
            "run_name": run_name, "workflow": workflow, "page_key": page_key, "state": state,
            "pages": self._pages, "unsaved_sheet": bool(unsaved_sheet),
            "has_sheet": sheet_text is not None, "has_fossil": fossil_text is not None,
            "n_samples": n_samples, "profile_path": profile_path, "sheet_source": sheet_source,
            "metadata": metadata_path, "kept": bool(old.get("kept", False)), "deferred": bool(old.get("deferred", False)),
            "digest": digest,
        }
        self._write_manifest(data)
        self.last_saved = stamp
        self.heartbeat()
        if digest == self._last_hash and kind in PRUNABLE_KINDS:
            return False
        self._snapshot(kind, stamp, page_key, run_name, digest, profile_text, sheet_text, fossil_text)
        self._last_hash = digest
        if kind in PRUNABLE_KINDS:
            self.prune()
        return True

    @_locked
    def touch(self, page_key: str, state: str = OPEN) -> None:
        """Record a page change when the content is unchanged (manifest only)."""
        data = self.manifest()
        if not data:
            return
        stamp = now_text()
        if page_key:
            entry = self._pages.setdefault(page_key, {})
            entry.setdefault("visited", stamp)
            entry["saved"] = stamp
        data.update({"updated": stamp, "page_key": page_key or data.get("page_key", ""), "pages": self._pages, "state": state})
        self._write_manifest(data)
        self.last_saved = stamp
        self.heartbeat()

    def _snapshot(self, kind: str, stamp: str, page_key: str, run_name: str, digest: str, profile_text: str,
                  sheet_text: Optional[str], fossil_text: Optional[str]) -> Snapshot:
        self._seq += 1
        safe = "".join(c if c.isalnum() else "-" for c in stamp)
        folder = self.dir / HISTORY / ("%06d_%s_%s" % (self._seq, safe, kind))
        folder.mkdir(parents=True, exist_ok=True)
        _atomic_write(folder / PROFILE, profile_text)
        if sheet_text is not None:
            _atomic_write(folder / SHEET, sheet_text)
        if fossil_text is not None:
            _atomic_write(folder / FOSSIL, fossil_text)
        meta = {"seq": self._seq, "kind": kind, "time": stamp, "page_key": page_key, "run_name": run_name, "hash": digest,
                "has_sheet": sheet_text is not None, "has_fossil": fossil_text is not None}
        _atomic_write(folder / "meta.json", json.dumps(meta, indent=1, sort_keys=True))
        return Snapshot(folder.name, self._seq, kind, stamp, page_key, run_name, folder)

    @_locked
    def set_flag(self, flag: str, value: bool) -> None:
        """Set ``kept`` (never prune this session's history) or ``deferred`` (not offered at start-up)."""
        data = self.manifest()
        if data:
            data[flag] = bool(value)
            self._write_manifest(data)

    @_locked
    def close(self, clean: bool) -> None:
        """Mark the end of the window: ``closed_clean`` (nothing unsaved) or ``closed_unsaved`` (the draft stays recoverable)."""
        data = self.manifest()
        if not data:
            return                      # nothing was ever drafted
        data["state"] = CLOSED_CLEAN if clean else CLOSED_UNSAVED
        data["updated"] = now_text()
        self._write_manifest(data)
        try:
            (self.dir / LEASE).unlink()
        except OSError:
            pass

    # ------------------------------------------------------------------ history

    def snapshots(self) -> List[Snapshot]:
        return list_snapshots(self.dir)

    @_locked
    def prune(self) -> List[str]:
        """Drop automatic snapshots beyond the newest ``HISTORY_LIMIT``, keeping the newest of each page change.
        Nothing is pruned in a kept session. Returns the names removed."""
        if self.manifest().get("kept"):
            return []
        auto = [s for s in self.snapshots() if s.kind in PRUNABLE_KINDS]
        if len(auto) <= HISTORY_LIMIT:
            return []
        keep = {s.name for s in auto[-HISTORY_LIMIT:]}
        newest_page: Dict[str, Snapshot] = {}
        for s in auto:
            if s.kind == "page":
                newest_page[s.page_key] = s
        keep.update(s.name for s in newest_page.values())
        removed: List[str] = []
        history = (self.dir / HISTORY).resolve()
        for s in auto:
            if s.name in keep:
                continue
            target = s.path.resolve()
            if target.parent != history or s.kind not in PRUNABLE_KINDS:     # never leave the history folder
                continue
            shutil.rmtree(target, ignore_errors=True)
            removed.append(s.name)
        return removed

    @_locked
    def add_marker(self, kind: str, data: DraftData) -> Snapshot:
        """Add a snapshot that is never pruned (kinds ``save``, ``close``, ``restore``, ``recover``)."""
        digest = hashlib.sha256("\0".join([data.profile_text, data.sheet_text or "", data.fossil_text or ""]).encode("utf-8")).hexdigest()
        snap = self._snapshot(kind, now_text(), str(data.meta.get("page_key", "")), str(data.meta.get("run_name", "")), digest,
                              data.profile_text, data.sheet_text, data.fossil_text)
        self._last_hash = digest
        return snap

    # ------------------------------------------------------------------ reading

    def read_current(self) -> Optional[DraftData]:
        return read_session(self.dir)

    def read_snapshot(self, name: str) -> Optional[DraftData]:
        return read_snapshot(self.dir, name)


def list_snapshots(session_dir: Path) -> List[Snapshot]:
    out: List[Snapshot] = []
    hist = Path(session_dir) / HISTORY
    try:
        names = sorted(os.listdir(hist))
    except OSError:
        return out
    for name in names:
        folder = hist / name
        meta = _read_json(folder / "meta.json")
        if not meta or not (folder / PROFILE).is_file():
            continue
        out.append(Snapshot(name, int(meta.get("seq", 0)), str(meta.get("kind", "auto")), str(meta.get("time", "")),
                            str(meta.get("page_key", "")), str(meta.get("run_name", "")), folder))
    out.sort(key=lambda s: s.seq)
    return out


def _read_dir(folder: Path, meta: Dict[str, Any]) -> Optional[DraftData]:
    text = _read_text(folder / PROFILE)
    if text is None:
        return None
    sheet = _read_text(folder / SHEET) if meta.get("has_sheet") else None
    fossil = _read_text(folder / FOSSIL) if meta.get("has_fossil") else None
    return DraftData(text, sheet, fossil, dict(meta))


def read_session(session_dir: os.PathLike) -> Optional[DraftData]:
    folder = Path(session_dir)
    meta = _read_json(folder / MANIFEST)
    return _read_dir(folder, meta) if meta else None


def read_snapshot(session_dir: os.PathLike, name: str) -> Optional[DraftData]:
    if os.sep in name or name in ("", ".", ".."):
        return None
    folder = Path(session_dir) / HISTORY / name
    meta = _read_json(folder / "meta.json")
    if not meta:
        return None
    base = _read_json(Path(session_dir) / MANIFEST) or {}
    merged = dict(base)
    merged.update(meta)
    return _read_dir(folder, merged)


# ------------------------------------------------------------------------------------------------ listing

def info_for(session_dir: Path, *, now: Optional[float] = None) -> Optional[DraftInfo]:
    data = _read_json(Path(session_dir) / MANIFEST)
    if not data or not (Path(session_dir) / PROFILE).is_file():
        return None
    lease = _read_json(Path(session_dir) / LEASE)
    n = data.get("n_samples")
    if n is None and data.get("metadata"):
        n = _line_count(str(data.get("metadata")))
    return DraftInfo(
        session_id=str(data.get("session_id") or Path(session_dir).name), path=Path(session_dir),
        name=str(data.get("run_name") or ""), workflow=str(data.get("workflow") or ""),
        page_key=str(data.get("page_key") or ""), started=str(data.get("started") or ""),
        updated=str(data.get("updated") or ""), state=str(data.get("state") or OPEN),
        deferred=bool(data.get("deferred")), kept=bool(data.get("kept")),
        n_samples=n if isinstance(n, int) else None, unsaved_sheet=bool(data.get("unsaved_sheet")),
        has_sheet=bool(data.get("has_sheet")), has_fossil=bool(data.get("has_fossil")),
        live=data.get("state") == OPEN and lease_is_live(lease, now=now), manifest=data)


def list_sessions(root: Optional[os.PathLike] = None, *, include_clean: bool = False, include_live: bool = False,
                  include_deferred: bool = True, exclude: Sequence[str] = ()) -> List[DraftInfo]:
    """Sessions under *root*, newest first. By default only recoverable ones (crashed or closed with unsaved changes)."""
    base = Path(root) if root is not None else drafts_root()
    out: List[DraftInfo] = []
    try:
        names = sorted(os.listdir(base))
    except OSError:
        return out
    for name in names:
        if name.startswith((".", "_")) or name in exclude:
            continue
        folder = base / name
        if not folder.is_dir():
            continue
        info = info_for(folder)
        if info is None:
            continue
        if info.live and not include_live:
            continue
        if info.state == CLOSED_CLEAN and not include_clean:
            continue
        if info.deferred and not include_deferred:
            continue
        out.append(info)
    out.sort(key=lambda i: i.updated, reverse=True)
    return out


def recoverable(root: Optional[os.PathLike] = None, *, exclude: Sequence[str] = ()) -> List[DraftInfo]:
    """What the start-up question offers: crashed or unsaved sessions that were not set aside with Keep for later."""
    return list_sessions(root, include_deferred=False, exclude=exclude)


def set_deferred(info: DraftInfo, value: bool = True) -> None:
    data = _read_json(info.path / MANIFEST)
    if data is not None:
        data["deferred"] = bool(value)
        data["kept"] = bool(value) or bool(data.get("kept"))
        _atomic_write(info.path / MANIFEST, json.dumps(data, indent=1, sort_keys=True))


def discard(info: DraftInfo, root: Optional[os.PathLike] = None, protect: Sequence[str] = ()) -> None:
    """Delete a draft session folder for good (it cannot be recovered afterwards).

    Guards, each raising ``ValueError`` and deleting nothing: the folder must be a direct child of the drafts root
    (*root*, else the folder's own parent, which must then equal the real :func:`drafts_root`-style location given by
    the caller), must not be a symlink or start with ``.``/``_``, must hold a ``manifest.json``, and must not be
    the session of an open wizard window (a live lease, or an id in *protect*). A folder that is already gone raises
    ``FileNotFoundError`` (an ``OSError``), so callers can treat both failure kinds alike."""
    path = Path(info.path)
    base = Path(root) if root is not None else path.parent
    if path.is_symlink():
        raise ValueError("refusing to delete a symbolic link: %s" % path)
    if not path.exists():
        raise FileNotFoundError("the draft folder is already gone: %s" % path)
    if path.resolve().parent != base.resolve() or path.name.startswith((".", "_")):
        raise ValueError("refusing to delete a folder outside the drafts folder: %s" % path)
    if not (path / MANIFEST).is_file():
        raise ValueError("refusing to delete a folder that is not a draft (no %s): %s" % (MANIFEST, path))
    current = info_for(path)
    if info.session_id in protect or (current is not None and current.live):
        raise ValueError("this draft belongs to an open wizard window and cannot be deleted: %s" % path)
    shutil.rmtree(path)


def adopt(info: DraftInfo) -> DraftSession:
    """Take over an existing session (recovery): same folder and history, a new lease, state back to open."""
    session = DraftSession(info.path.parent, info.session_id)
    data = session.manifest()
    if data:
        data["state"] = OPEN
        data["deferred"] = False
        session._write_manifest(data)
    session.heartbeat()
    return session


# ------------------------------------------------------------------------------------------------ state <-> draft

def prepare_state(state: Any, *, sheet: Any = None, fossil: Any = None, page_key: str = "", kind: str = "auto",
                  unsaved: bool = False) -> Optional[Dict[str, Any]]:
    """Everything :meth:`DraftSession.write` needs for *state* (a ``WizardState``) with the edited sample *sheet* and
    fossil table (``Sheet`` objects or None), built without touching the disk; None for a read-only state (written by
    a newer Fillet), which is not drafted. Cheap enough for the GUI thread; the write can then run on a worker."""
    import copy
    from .profile import ProfileError, render_profile
    try:
        text = render_profile(copy.deepcopy(state))
    except ProfileError:
        return None
    sheet_text = sheet_to_text(sheet.columns, sheet.rows) if sheet is not None and (sheet.columns or sheet.rows) else None
    fossil_text = sheet_to_text(fossil.columns, fossil.rows) if fossil is not None and (fossil.columns or fossil.rows) else None
    options = getattr(state, "options", {}) or {}
    return {
        "profile_text": text, "sheet_text": sheet_text, "fossil_text": fossil_text, "page_key": page_key, "kind": kind,
        "run_name": str(getattr(state, "name", "") or ""), "workflow": str(getattr(state, "workflow", "") or ""),
        "n_samples": len(sheet.rows) if sheet is not None and sheet.columns else None,
        "profile_path": getattr(state, "profile_path", None),
        "sheet_source": getattr(sheet, "source", None) if sheet is not None else None,
        "metadata_path": str(options.get("metadata") or ""),
        "unsaved_sheet": unsaved or bool(sheet is not None and getattr(sheet, "edited", False)),
    }


def write_state(session: DraftSession, state: Any, **kwargs: Any) -> bool:
    """:func:`prepare_state` then :meth:`DraftSession.write`. True when a snapshot was added."""
    payload = prepare_state(state, **kwargs)
    if payload is None:
        return False
    return session.write(payload.pop("profile_text"), **payload)


def restore_state(data: DraftData) -> "tuple[Any, Any, Any]":
    """``(state, sample sheet or None, fossil table or None)`` from a draft. Raises ``ProfileError`` when the
    profile text cannot be read."""
    from . import _toml
    from .emit import Sheet
    from .profile import ProfileError, migrate, state_from_raw
    try:
        state = state_from_raw(migrate(_toml.loads(data.profile_text)))
    except _toml.TOMLDecodeError as exc:
        raise ProfileError("the draft is not valid TOML: %s" % exc) from exc
    state.profile_path = data.meta.get("profile_path") or None

    def sheet_of(text: Optional[str], source: Optional[str]) -> Any:
        if text is None:
            return None
        columns, rows = sheet_from_text(text)
        return Sheet(columns=columns, rows=rows, edited=True, source=source or None)

    return state, sheet_of(data.sheet_text, data.meta.get("sheet_source")), sheet_of(data.fossil_text, None)
