"""Local registry of the reference databases a user has (or built) on this machine.

A small, versioned, user-level JSON file (``~/.config/fillet/databases.json`` by default) that remembers
where the NT BLAST snapshots, taxonomy dumps, KrakenUniq screening databases, LAST databases and a few
supporting tables live, together with their snapshot dates and how they were registered. It lets the
launch wizard and ``fillet db`` offer consistent database choices and report date skew.

Design rules:

* standard library only (the build manifests are read with :func:`fillet.manifest.load_manifest`);
* the registry never modifies a database; ``forget`` removes the registry entry only;
* loading never raises: a missing or corrupt file gives an empty registry plus a warning;
* writes are atomic (temporary file in the same folder, then rename);
* a registry problem must never fail a build command: use :func:`register_built`, which never raises.

Location: ``$FILLET_DB_REGISTRY`` if set, else ``$XDG_CONFIG_HOME/fillet/databases.json``, else
``~/.config/fillet/databases.json``.
"""
from __future__ import annotations

import fnmatch
import json
import logging
import os
import re
import sys
import tempfile
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

from .manifest import MANIFEST_FILENAME, load_manifest

log = logging.getLogger("fillet.dbregistry")

SCHEMA_VERSION = 1
ENV_VAR = "FILLET_DB_REGISTRY"

KINDS = ("kraken", "nt_blast", "taxonomy", "last", "uniqueness_index", "regional_table", "fossil_table",
         "custom_ref", "palaeo")
HOW = ("built_by_fillet", "registered_manually", "discovered")
DATE_KEYS = ("nt_snapshot_date", "taxonomy_date", "kraken_build_date")

_ISO = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_ISO_ANYWHERE = re.compile(r"(\d{4}-\d{2}-\d{2})")
_MANIFEST_KINDS = {"nt_blastdb": "nt_blast", "krakenuniq_db": "kraken", "palaeo_db": "palaeo"}
_NT_PATTERNS = ("nt.nal", "nt.*.nhr", "nt.*.nin", "nt.nhr", "nt.nin", "nt.*.nal")


class RegistryError(Exception):
    """The registry cannot be written (newer schema, unwritable path, unknown id or kind)."""


# ----------------------------------------------------------------------------------------- location

def registry_path() -> str:
    """Where the registry file lives (environment override first, then XDG, then ``~/.config``)."""
    override = os.environ.get(ENV_VAR)
    if override:
        return os.path.abspath(os.path.expanduser(override))
    base = os.environ.get("XDG_CONFIG_HOME")
    if not base or not os.path.isabs(base):
        base = os.path.join(os.path.expanduser("~"), ".config")
    return os.path.join(base, "fillet", "databases.json")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def norm_path(path: str) -> str:
    return os.path.normpath(os.path.abspath(os.path.expanduser(str(path))))


# ------------------------------------------------------------------------------------------ entries

@dataclass
class Entry:
    """One registered database."""

    id: str
    kind: str
    path: str
    dates: Dict[str, str] = field(default_factory=dict)          # nt_snapshot_date / taxonomy_date / kraken_build_date
    date_sources: Dict[str, str] = field(default_factory=dict)   # where each date came from
    build_id: Optional[str] = None
    manifest_path: Optional[str] = None
    size_bytes: Optional[int] = None
    created_at: Optional[str] = None                             # when the database was built (manifest), if known
    registered_at: str = ""
    registered_how: str = "registered_manually"
    links: Dict[str, str] = field(default_factory=dict)          # built_from_nt, built_from_taxonomy, skew_note, ...
    notes: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return {
            "id": self.id, "kind": self.kind, "path": self.path, "dates": dict(self.dates),
            "date_sources": dict(self.date_sources), "build_id": self.build_id, "manifest_path": self.manifest_path,
            "size_bytes": self.size_bytes, "created_at": self.created_at, "registered_at": self.registered_at,
            "registered_how": self.registered_how, "links": dict(self.links), "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, raw: Any) -> "Entry":
        if not isinstance(raw, dict):
            raise ValueError("an entry must be a mapping")
        eid, kind, path = raw.get("id"), raw.get("kind"), raw.get("path")
        if not (isinstance(eid, str) and eid and isinstance(kind, str) and kind and isinstance(path, str) and path):
            raise ValueError("an entry needs id, kind and path")

        def _strmap(value: Any) -> Dict[str, str]:
            return {str(k): str(v) for k, v in value.items() if v not in (None, "")} if isinstance(value, dict) else {}

        size = raw.get("size_bytes")
        return cls(
            id=eid, kind=kind, path=path, dates=_strmap(raw.get("dates")), date_sources=_strmap(raw.get("date_sources")),
            build_id=raw.get("build_id") if isinstance(raw.get("build_id"), str) else None,
            manifest_path=raw.get("manifest_path") if isinstance(raw.get("manifest_path"), str) else None,
            size_bytes=size if isinstance(size, int) and not isinstance(size, bool) else None,
            created_at=raw.get("created_at") if isinstance(raw.get("created_at"), str) else None,
            registered_at=str(raw.get("registered_at") or ""),
            registered_how=raw.get("registered_how") if raw.get("registered_how") in HOW else "registered_manually",
            links=_strmap(raw.get("links")), notes=str(raw.get("notes") or ""),
        )

    # Convenience accessors used by the proposals and the wizard
    @property
    def nt_date(self) -> Optional[str]:
        return self.dates.get("nt_snapshot_date")

    @property
    def tax_date(self) -> Optional[str]:
        return self.dates.get("taxonomy_date")


@dataclass
class Registry:
    """The registry as loaded from disk (never raises on load; see ``warnings``)."""

    path: str
    entries: List[Entry] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    corrupt: bool = False             # the file existed but could not be read
    newer: bool = False               # written by a newer Fillet: read, but never overwritten
    schema_version: int = SCHEMA_VERSION

    def find(self, entry_id: str) -> Optional[Entry]:
        for e in self.entries:
            if e.id == entry_id:
                return e
        return None

    def find_path(self, path: str, kind: Optional[str] = None) -> Optional[Entry]:
        target = norm_path(path)
        for e in self.entries:
            if norm_path(e.path) == target and (kind is None or e.kind == kind):
                return e
        return None

    def list_entries(self, kind: Optional[str] = None) -> List[Entry]:
        return [e for e in self.entries if kind is None or e.kind == kind]


# ---------------------------------------------------------------------------------------- migration

# from-version -> function returning the mapping upgraded by one version (scaffold; no migration needed yet).
MIGRATIONS: Dict[int, Callable[[Dict[str, Any]], Dict[str, Any]]] = {}


def migrate(raw: Dict[str, Any]) -> Dict[str, Any]:
    """Upgrade *raw* to :data:`SCHEMA_VERSION` through the ordered chain in :data:`MIGRATIONS`."""
    version = raw.get("schema_version", 1)
    if not isinstance(version, int) or isinstance(version, bool):
        raise ValueError("schema_version must be an integer")
    while version < SCHEMA_VERSION:
        step = MIGRATIONS.get(version)
        if step is None:
            raise ValueError("no migration from schema version %d" % version)
        raw = step(dict(raw))
        version += 1
        raw["schema_version"] = version
    return raw


# ------------------------------------------------------------------------------------- load / save

def load(path: Optional[str] = None) -> Registry:
    """Read the registry. A missing file gives an empty registry; a corrupt one gives an empty registry
    and a warning (also logged). Never raises."""
    where = norm_path(path) if path else registry_path()
    reg = Registry(path=where)
    try:
        if not os.path.exists(where):
            return reg
        with open(where, "r", encoding="utf-8") as fh:
            raw = json.load(fh)
        if not isinstance(raw, dict):
            raise ValueError("the top level is not an object")
        version = raw.get("schema_version", 1)
        if isinstance(version, int) and not isinstance(version, bool) and version > SCHEMA_VERSION:
            reg.newer = True
            reg.schema_version = version
            reg.warnings.append("%s was written by a newer Fillet (schema %s); it is read but not changed" % (where, version))
        else:
            raw = migrate(raw)
        items = raw.get("entries", [])
        if not isinstance(items, list):
            raise ValueError("'entries' is not a list")
        seen = set()
        for i, item in enumerate(items):
            try:
                entry = Entry.from_dict(item)
            except (ValueError, TypeError) as exc:
                reg.warnings.append("entry %d skipped: %s" % (i, exc))
                continue
            if entry.id in seen:
                reg.warnings.append("duplicate id %r skipped" % entry.id)
                continue
            seen.add(entry.id)
            reg.entries.append(entry)
    except (OSError, ValueError, UnicodeDecodeError) as exc:      # json.JSONDecodeError is a ValueError
        reg = Registry(path=where, corrupt=True)
        reg.warnings.append("database registry %s could not be read (%s); starting from an empty registry" % (where, exc))
    for message in reg.warnings:
        log.warning(message)
    return reg


LOCK_TIMEOUT_S = 10.0


def _file_lock(path: str, timeout: Optional[float] = None):
    """Best-effort advisory lock around a read-modify-write (a no-op where fcntl is missing or the folder is read-only).

    Waits at most *timeout* seconds (default ``LOCK_TIMEOUT_S``) and then goes on without the lock, so it never blocks
    a command for long and never fails one."""
    class _Lock:
        def __enter__(self_inner):
            self_inner.fh = None
            try:
                import fcntl
                import time
                os.makedirs(os.path.dirname(path), exist_ok=True)
                self_inner.fh = open(path + ".lock", "a")
                deadline = time.monotonic() + (LOCK_TIMEOUT_S if timeout is None else timeout)
                while True:
                    try:
                        fcntl.flock(self_inner.fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        break
                    except BlockingIOError:
                        if time.monotonic() >= deadline:
                            self_inner.fh.close()
                            self_inner.fh = None
                            break
                        time.sleep(0.05)
            except (ImportError, OSError):
                if self_inner.fh is not None:
                    self_inner.fh.close()
                    self_inner.fh = None
            return self_inner

        def __exit__(self_inner, *exc):
            if self_inner.fh is not None:
                try:
                    self_inner.fh.close()
                except OSError:
                    pass
    return _Lock()


def _locked(fn: Callable[..., Any]) -> Callable[..., Any]:
    """Run a read-modify-write function (one that loads the registry itself and saves it) under the advisory lock, so
    two writers do not drop each other's entry. The lock is best-effort and never makes the call fail."""
    import functools

    @functools.wraps(fn)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        if kwargs.get("registry") is None and kwargs.get("save_now", True):
            where = kwargs.get("registry_file")
            with _file_lock(norm_path(where) if where else registry_path()):
                return fn(*args, **kwargs)
        return fn(*args, **kwargs)
    return wrapper


def save(reg: Registry, path: Optional[str] = None) -> str:
    """Write *reg* atomically (temporary file next to the target, then rename). Returns the path written.

    Raises :class:`RegistryError` when the file cannot be written or was written by a newer Fillet.
    A corrupt existing file is first copied to ``<file>.corrupt`` so nothing is lost.
    """
    where = norm_path(path) if path else reg.path
    if reg.newer:
        raise RegistryError("%s was written by a newer Fillet and is left unchanged" % where)
    directory = os.path.dirname(where) or "."
    payload = {"schema_version": SCHEMA_VERSION, "updated_at": _now(), "entries": [e.to_dict() for e in reg.entries]}
    text = json.dumps(payload, indent=2, sort_keys=False) + "\n"
    tmp = None
    try:
        os.makedirs(directory, exist_ok=True)
        if reg.corrupt and os.path.isfile(where):
            import shutil
            shutil.copy2(where, where + ".corrupt")
        fd, tmp = tempfile.mkstemp(prefix=".databases_", suffix=".tmp", dir=directory)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, where)
        tmp = None
    except OSError as exc:
        raise RegistryError("cannot write the database registry %s: %s" % (where, exc)) from exc
    finally:
        if tmp is not None and os.path.exists(tmp):
            try:
                os.unlink(tmp)          # our own temporary file, never a database
            except OSError:
                pass
    reg.path = where
    reg.corrupt = False
    return where


# ----------------------------------------------------------------------------------- inspection

def _folder_date(path: str) -> Optional[str]:
    name = os.path.basename(str(path).rstrip("/"))
    return name if _ISO.match(name) else None


def _date_in(text: str) -> Optional[str]:
    m = _ISO_ANYWHERE.search(text or "")
    return m.group(1) if m else None


def _isodate_from_stamp(stamp: Optional[str]) -> Optional[str]:
    return stamp[:10] if isinstance(stamp, str) and _ISO.match(stamp[:10]) else None


def _names(folder: str) -> Optional[set]:
    try:
        return set(os.listdir(folder))
    except OSError:
        return None


def _is_nt(names: Iterable[str]) -> bool:
    names = list(names)
    return any(fnmatch.filter(names, pat) for pat in _NT_PATTERNS)


def _is_kraken(names: set) -> bool:
    return ("database.kdb" in names or ("hash.k2d" in names and "taxo.k2d" in names)
            or ("taxDB" in names and "database.idx" in names))


def _is_taxonomy(names: set) -> bool:
    return "nodes.dmp" in names and "names.dmp" in names


def _last_prefix_files(prefix: str) -> List[str]:
    folder, base = os.path.split(prefix)
    names = _names(folder or ".") or set()
    return sorted(n for n in names if n.startswith(base + ".") and n.rsplit(".", 1)[-1] in
                  ("prj", "suf", "bck", "des", "sds", "ssp", "tis", "lcp", "lcs", "pos", "ois"))


def _last_is_db(prefix: str) -> bool:
    folder, base = os.path.split(prefix)
    names = _names(folder or ".") or set()
    return (base + ".prj") in names and ((base + ".suf") in names or (base + ".bck") in names)


def detect_kind(path: str) -> Optional[str]:
    """The kind of database at *path* (a folder, a nodes.dmp/names.dmp file, or a LAST prefix), or None."""
    p = norm_path(path)
    if os.path.isdir(p):
        manifest = load_manifest(p)
        if isinstance(manifest, dict) and manifest.get("artifact_type") in _MANIFEST_KINDS:
            return _MANIFEST_KINDS[manifest["artifact_type"]]
        names = _names(p)
        if names is None:
            return None
        if _is_kraken(names):
            return "kraken"
        if _is_taxonomy(names):
            return "taxonomy"
        if _is_nt(names):
            return "nt_blast"
        return None
    if os.path.basename(p) in ("nodes.dmp", "names.dmp") and os.path.isfile(p):
        return "taxonomy"
    if p.endswith(".prj") and os.path.isfile(p):
        return "last" if _last_is_db(p[:-4]) else None
    if _last_is_db(p):
        return "last"
    return None


def canonical_path(path: str, kind: str) -> str:
    """The path stored for *path*: the folder for a taxonomy file, the prefix for a LAST ``.prj`` file."""
    p = norm_path(path)
    if kind == "taxonomy" and os.path.isfile(p):
        return os.path.dirname(p)
    if kind == "last" and p.endswith(".prj"):
        return p[:-4]
    return p


def _top_level_size(folder: str) -> Optional[int]:
    total = 0
    try:
        with os.scandir(folder) as it:
            for e in it:
                try:
                    if e.is_file(follow_symlinks=False):
                        total += e.stat(follow_symlinks=False).st_size
                except OSError:
                    continue
    except OSError:
        return None
    return total or None


def _file_size(path: str) -> Optional[int]:
    try:
        return os.stat(path).st_size
    except OSError:
        return None


def inspect_path(path: str, kind: Optional[str] = None, *, compute_size: bool = True) -> Dict[str, Any]:
    """Facts about the database at *path* without changing anything: dates (manifest first, then folder
    name, then file time), build id, manifest path, size, links hints. Never runs an external tool."""
    kind = kind or detect_kind(path)
    if kind is None:
        raise RegistryError("cannot tell what kind of database %s is; give --kind" % path)
    if kind not in KINDS:
        raise RegistryError("unknown kind %r (choose from %s)" % (kind, ", ".join(KINDS)))
    p = canonical_path(path, kind)
    if not (_last_is_db(p) if kind == "last" else os.path.exists(p)):
        raise RegistryError("%s does not exist" % p)
    info: Dict[str, Any] = {"kind": kind, "path": p, "dates": {}, "date_sources": {}, "build_id": None,
                            "manifest_path": None, "size_bytes": None, "created_at": None, "links": {}}
    dates, src = info["dates"], info["date_sources"]
    manifest_dir = p if os.path.isdir(p) else os.path.dirname(p)
    manifest = load_manifest(manifest_dir) if kind in ("kraken", "nt_blast", "palaeo") else None
    if not isinstance(manifest, dict):
        manifest = None                  # a manifest that is not a JSON object (for example a list) is ignored
    if manifest and _MANIFEST_KINDS.get(manifest.get("artifact_type")) != kind:
        manifest = None
    if manifest:
        info["build_id"] = manifest.get("build_id")
        info["manifest_path"] = os.path.join(manifest_dir, MANIFEST_FILENAME)
        info["created_at"] = manifest.get("created_at")
        if isinstance(manifest.get("size_bytes"), int):
            info["size_bytes"] = manifest["size_bytes"]
    source = (manifest or {}).get("source")
    if not isinstance(source, dict):
        source = {}

    def put(key: str, value: Optional[str], where: str) -> None:
        if value and key not in dates:
            dates[key] = value
            src[key] = where

    if kind == "nt_blast":
        put("nt_snapshot_date", source.get("nt_snapshot_date"), "manifest")
        put("nt_snapshot_date", _folder_date(p), "folder_name")
    elif kind == "taxonomy":
        put("taxonomy_date", _folder_date(p), "folder_name")
        nodes = os.path.join(p, "nodes.dmp")
        if os.path.isfile(nodes):
            try:
                put("taxonomy_date", datetime.fromtimestamp(os.stat(nodes).st_mtime, tz=timezone.utc).strftime("%Y-%m-%d"),
                    "file_mtime")
            except OSError:
                pass
    elif kind == "kraken":
        put("nt_snapshot_date", source.get("nt_snapshot_date"), "manifest")
        tax = source.get("ncbi_taxonomy") or {}
        tax_path = tax.get("path") if isinstance(tax, dict) else None
        if tax_path:
            info["links"]["built_from_taxonomy_path"] = str(tax_path)
        put("taxonomy_date", _folder_date(str(tax_path)) if tax_path else None, "manifest")
        put("taxonomy_date", tax.get("version") if isinstance(tax, dict) and _ISO.match(str(tax.get("version", ""))) else None,
            "manifest")
        put("kraken_build_date", _isodate_from_stamp(info["created_at"]), "manifest")
        put("nt_snapshot_date", _date_in(os.path.basename(p)), "folder_name")
    if compute_size and info["size_bytes"] is None:
        if kind == "last":
            info["size_bytes"] = sum(_file_size(os.path.join(os.path.dirname(p), n)) or 0 for n in _last_prefix_files(p)) or None
        elif os.path.isdir(p):
            info["size_bytes"] = _top_level_size(p)
        else:
            info["size_bytes"] = _file_size(p)
    if kind == "palaeo" and manifest and os.path.isdir(p):
        for name in (manifest.get("file_fingerprints") or {}):
            if os.path.isfile(os.path.join(p, name)):
                info["path"] = os.path.join(p, name)
                break
    return info


# ----------------------------------------------------------------------------------------- ids

def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "-", text).strip("-._") or "db"


def suggest_id(kind: str, info: Dict[str, Any]) -> str:
    """A readable id such as ``nt-2026-07-20``, ``tax-2026-06-11``, ``kraken-NT2026-07-20``."""
    dates = info.get("dates") or {}
    base = os.path.basename(str(info["path"]).rstrip("/"))
    if kind == "nt_blast":
        return "nt-%s" % (dates.get("nt_snapshot_date") or _slug(base))
    if kind == "taxonomy":
        return "tax-%s" % (dates.get("taxonomy_date") or _slug(base))
    if kind == "kraken":
        return "kraken-NT%s" % dates["nt_snapshot_date"] if dates.get("nt_snapshot_date") else "kraken-%s" % _slug(base)
    short = {"last": "last", "uniqueness_index": "uidx", "regional_table": "regional", "fossil_table": "fossil",
             "custom_ref": "ref", "palaeo": "palaeo"}.get(kind, kind)
    return "%s-%s" % (short, _slug(base))


def _unique_id(reg: Registry, wanted: str, path: str) -> str:
    taken = {e.id for e in reg.entries if norm_path(e.path) != norm_path(path)}
    if wanted not in taken:
        return wanted
    n = 2
    while "%s-%d" % (wanted, n) in taken:
        n += 1
    return "%s-%d" % (wanted, n)


# ---------------------------------------------------------------------------------------- linking

SKEW_TOLERANCE_DAYS = 1


def _skewed(nt_date: str, tax_date: str) -> bool:
    """True when the NT snapshot and the taxonomy dates differ by more than the tolerance (one day: the two are normally
    fetched on neighbouring days, so a one-day gap is not a skew)."""
    if nt_date == tax_date:
        return False
    days = _days(nt_date, tax_date)
    return days is None or abs(days) > SKEW_TOLERANCE_DAYS


def taxonomy_date_of(entry: Optional[Entry]) -> Optional[str]:
    """The taxonomy date of *entry* by the one rule every page uses (the dump date: the build manifest's record or the
    file date of nodes.dmp, never the folder name alone). Falls back to the stored date when the files cannot be read."""
    if entry is None:
        return None
    try:
        from .wizard.dbstatus import registry_taxonomy_date
        return registry_taxonomy_date(entry) or entry.tax_date
    except Exception:                                    # noqa: BLE001 - a date probe must never break the registry
        return entry.tax_date


def relink(reg: Registry) -> None:
    """Fill in missing ``built_from_nt`` / ``built_from_taxonomy`` links (and the recorded skew note) of the
    Kraken entries from their dates and manifest hints. Links set by hand are kept."""
    nts = reg.list_entries("nt_blast")
    taxes = reg.list_entries("taxonomy")
    for k in reg.list_entries("kraken"):
        if "built_from_nt" not in k.links and k.nt_date:
            match = [e for e in nts if e.nt_date == k.nt_date]
            if match:
                k.links["built_from_nt"] = match[-1].id
        if "built_from_taxonomy" not in k.links:
            hint = k.links.get("built_from_taxonomy_path")
            match = [e for e in taxes if hint and norm_path(e.path) == norm_path(hint)]
            k_tax = taxonomy_date_of(k)
            if not match and k_tax:
                match = [e for e in taxes if taxonomy_date_of(e) == k_tax]
            if match:
                k.links["built_from_taxonomy"] = match[-1].id
        k_tax = taxonomy_date_of(k)
        if "skew_note" not in k.links and k.manifest_path and k.nt_date and k_tax and _skewed(k.nt_date, k_tax):
            k.links["skew_note"] = ("date skew recorded in the build manifest: taxonomy %s, NT %s"
                                    % (k_tax, k.nt_date))


# ---------------------------------------------------------------------------------------- API

@_locked
def register(path: str, kind: Optional[str] = None, *, entry_id: Optional[str] = None,
             how: str = "registered_manually", dates: Optional[Dict[str, str]] = None, build_id: Optional[str] = None,
             manifest_path: Optional[str] = None, size_bytes: Optional[int] = None, links: Optional[Dict[str, str]] = None,
             notes: Optional[str] = None, registry: Optional[Registry] = None, registry_file: Optional[str] = None,
             save_now: bool = True) -> Entry:
    """Add (or update, matched by kind and path) one database. Dates not given are derived from the manifest or
    folder name. Reads and writes the registry file unless *registry* is given. Raises :class:`RegistryError`."""
    if how not in HOW:
        raise RegistryError("registered_how must be one of %s" % ", ".join(HOW))
    reg = registry if registry is not None else load(registry_file)
    info = inspect_path(path, kind)
    kind = info["kind"]
    for key, value in (dates or {}).items():
        if key not in DATE_KEYS:
            raise RegistryError("unknown date %r (choose from %s)" % (key, ", ".join(DATE_KEYS)))
        if value:
            if not _ISO.match(str(value)):
                raise RegistryError("%s must look like YYYY-MM-DD, not %r" % (key, value))
            info["dates"][key] = str(value)
            info["date_sources"][key] = "explicit"
    existing = reg.find_path(info["path"], kind)
    if entry_id and (reg.find(entry_id) is not None) and (existing is None or existing.id != entry_id):
        raise RegistryError("the id %r is already used by another entry" % entry_id)
    if existing is None:
        entry = Entry(id=entry_id or _unique_id(reg, suggest_id(kind, info), info["path"]), kind=kind, path=info["path"],
                      registered_at=_now(), registered_how=how)
        reg.entries.append(entry)
    else:
        entry = existing
        if entry_id:
            entry.id = entry_id
        if how == "built_by_fillet" or entry.registered_how == "discovered":
            entry.registered_how = how
    entry.dates.update(info["dates"])
    entry.date_sources.update(info["date_sources"])
    entry.build_id = build_id or info["build_id"] or entry.build_id
    entry.manifest_path = manifest_path or info["manifest_path"] or entry.manifest_path
    entry.size_bytes = size_bytes if size_bytes is not None else (info["size_bytes"] if info["size_bytes"] is not None else entry.size_bytes)
    entry.created_at = info["created_at"] or entry.created_at
    for key, value in {**info["links"], **(links or {})}.items():
        if value:
            entry.links[key] = str(value)
    if notes is not None:
        entry.notes = notes
    relink(reg)
    if save_now:
        save(reg)
    return entry


@_locked
def forget(entry_id: str, *, registry: Optional[Registry] = None, registry_file: Optional[str] = None,
           save_now: bool = True) -> Entry:
    """Remove the registry entry *entry_id*. Files are never touched. Raises :class:`RegistryError` if unknown."""
    reg = registry if registry is not None else load(registry_file)
    entry = reg.find(entry_id)
    if entry is None:
        raise RegistryError("no registered database has the id %r" % entry_id)
    reg.entries.remove(entry)
    for other in reg.entries:
        for key in ("built_from_nt", "built_from_taxonomy"):
            if other.links.get(key) == entry_id:
                del other.links[key]
    if save_now:
        save(reg)
    return entry


def list_entries(kind: Optional[str] = None, *, registry: Optional[Registry] = None,
                 registry_file: Optional[str] = None) -> List[Entry]:
    reg = registry if registry is not None else load(registry_file)
    return reg.list_entries(kind)


def find(entry_id: str, *, registry: Optional[Registry] = None, registry_file: Optional[str] = None) -> Optional[Entry]:
    reg = registry if registry is not None else load(registry_file)
    return reg.find(entry_id)


# ------------------------------------------------------------------------------------------- scan

def scan(roots: Sequence[str], *, max_depth: int = 4, max_dirs: int = 20000, compute_size: bool = False) -> List[Entry]:
    """Discover databases below *roots* (read only; nothing is modified and nothing is registered).

    Recognises folders with a ``fillet_manifest.json``, NT BLAST folders (``nt.*.nhr`` / ``nt.nal``), taxonomy
    folders (``nodes.dmp`` + ``names.dmp``), Kraken folders (``database.kdb`` or ``hash.k2d``+``taxo.k2d``) and
    LAST prefixes (``<prefix>.prj`` + ``.suf``). A recognised folder is not searched further. Symbolic links to
    folders are not followed. Returned entries are ``discovered`` and linked to each other where dates allow.
    """
    found: Dict[Tuple[str, str], Entry] = {}
    visited = 0
    seen_real: set = set()

    def add(path: str, kind: Optional[str]) -> None:
        try:
            info = inspect_path(path, kind, compute_size=compute_size)
        except RegistryError:
            return
        key = (info["kind"], info["path"])
        if key in found:
            return
        found[key] = Entry(id="", kind=info["kind"], path=info["path"], dates=info["dates"], date_sources=info["date_sources"],
                           build_id=info["build_id"], manifest_path=info["manifest_path"], size_bytes=info["size_bytes"],
                           created_at=info["created_at"], registered_how="discovered", links=info["links"])

    def walk(folder: str, depth: int) -> None:
        nonlocal visited
        visited += 1
        if visited > max_dirs:
            return
        try:
            real = os.path.realpath(folder)
        except OSError:
            return
        if real in seen_real:
            return
        seen_real.add(real)
        try:
            with os.scandir(folder) as it:
                listing = list(it)
        except OSError:
            return
        names = {e.name for e in listing}
        kind = detect_kind(folder) if (MANIFEST_FILENAME in names or _is_kraken(names) or _is_taxonomy(names) or _is_nt(names)) else None
        if kind:
            add(folder, kind)
            return
        for name in sorted(n for n in names if n.endswith(".prj")):
            prefix = os.path.join(folder, name[:-4])
            if _last_is_db(prefix):
                add(prefix, "last")
        if depth >= max_depth:
            return
        for e in sorted(listing, key=lambda x: x.name):
            try:
                if e.is_dir(follow_symlinks=False):
                    walk(e.path, depth + 1)
            except OSError:
                continue

    for root in roots:
        r = norm_path(root)
        if os.path.isdir(r):
            walk(r, 0)
        elif detect_kind(r):
            add(r, None)
    entries = sorted(found.values(), key=lambda e: (e.kind, e.path))
    scratch = Registry(path="")
    for e in entries:
        e.id = _unique_id(scratch, suggest_id(e.kind, e.to_dict()), e.path)
        scratch.entries.append(e)
    relink(scratch)
    return entries


@_locked
def register_scan(found: Sequence[Entry], *, registry: Optional[Registry] = None, registry_file: Optional[str] = None,
                  save_now: bool = True) -> Tuple[List[Entry], List[Entry]]:
    """Add scan results to the registry. Returns (added, already_known); known paths are left as they are."""
    reg = registry if registry is not None else load(registry_file)
    added: List[Entry] = []
    known: List[Entry] = []
    for e in found:
        have = reg.find_path(e.path, e.kind)
        if have is not None:
            known.append(have)
            continue
        e.id = _unique_id(reg, e.id or suggest_id(e.kind, e.to_dict()), e.path)
        e.registered_at = _now()
        e.registered_how = "discovered"
        reg.entries.append(e)
        added.append(e)
    relink(reg)
    if added and save_now:
        save(reg)
    return added, known


# ------------------------------------------------------------------------------------ combinations

@dataclass
class Skew:
    """Date-skew assessment of a database set. level: ``none`` | ``info`` (recorded skew) | ``warning`` (unrecorded).
    Never an error: a skewed set can be a deliberate choice."""

    level: str = "none"
    messages: List[str] = field(default_factory=list)
    days: Optional[int] = None            # NT snapshot minus taxonomy date, when both are known

    def to_dict(self) -> Dict[str, Any]:
        return {"level": self.level, "messages": list(self.messages), "days": self.days}


@dataclass
class Combination:
    nt: Optional[Entry] = None
    taxonomy: Optional[Entry] = None
    kraken: Optional[Entry] = None
    skew: Skew = field(default_factory=Skew)

    @property
    def label(self) -> str:
        parts = []
        if self.nt:
            parts.append("NT %s" % (self.nt.nt_date or self.nt.id))
        if self.taxonomy:
            parts.append("taxonomy %s" % (taxonomy_date_of(self.taxonomy) or self.taxonomy.id))
        if self.kraken:
            parts.append("Kraken %s" % self.kraken.id)
        return ", ".join(parts)

    def to_dict(self) -> Dict[str, Any]:
        return {"nt": self.nt.id if self.nt else None, "taxonomy": self.taxonomy.id if self.taxonomy else None,
                "kraken": self.kraken.id if self.kraken else None, "skew": self.skew.to_dict(), "label": self.label}


def _days(a: str, b: str) -> Optional[int]:
    try:
        return (datetime.strptime(a, "%Y-%m-%d") - datetime.strptime(b, "%Y-%m-%d")).days
    except ValueError:
        return None


def assess_skew(nt: Optional[Entry], taxonomy: Optional[Entry], kraken: Optional[Entry] = None) -> Skew:
    """Compare the dates of a chosen set.

    * Kraken built from a different NT or taxonomy than the one chosen: warning.
    * NT and taxonomy dates differ: info when the Kraken manifest (or a skew note) records that very pair,
      otherwise a warning (unrecorded skew).
    * Missing dates: an informational note only.
    """
    skew = Skew()
    nt_d, tax_d = (nt.nt_date if nt else None), taxonomy_date_of(taxonomy)
    k_nt, k_tax = (kraken.nt_date if kraken else None), taxonomy_date_of(kraken)
    warn: List[str] = []
    info: List[str] = []
    if nt_d and tax_d:
        skew.days = _days(nt_d, tax_d)
    if kraken is not None:
        if nt_d and k_nt and nt_d != k_nt:
            warn.append("the Kraken database was built from NT %s but the NT database chosen is %s" % (k_nt, nt_d))
        if tax_d and k_tax and tax_d != k_tax:
            warn.append("the Kraken database was built with taxonomy %s but the taxonomy chosen is %s" % (k_tax, tax_d))
        if not k_nt and not k_tax:
            info.append("the Kraken database records no build dates")
    if nt_d and tax_d and _skewed(nt_d, tax_d):
        recorded = bool(kraken is not None and (kraken.links.get("skew_note") or (kraken.manifest_path and k_nt and k_tax))
                        and (not k_nt or k_nt == nt_d) and (not k_tax or k_tax == tax_d))
        text = "taxonomy %s and NT %s differ by %s day(s)" % (tax_d, nt_d, abs(skew.days) if skew.days is not None else "?")
        if recorded:
            info.append("date skew, recorded in the Kraken build manifest: " + text)
        else:
            warn.append("unrecorded date skew: " + text)
    if nt is not None and nt_d is None:
        info.append("the NT snapshot date is unknown")
    if taxonomy is not None and tax_d is None:
        info.append("the taxonomy date is unknown")
    skew.messages = warn + info
    skew.level = "warning" if warn else ("info" if info else "none")
    return skew


def _closest(entries: List[Entry], key: str, date: Optional[str]) -> Optional[Entry]:
    """The entry whose date (the one rule for taxonomy entries, else the recorded date under *key*) is the latest not after
    *date*, else the earliest one after it; with no *date*, the newest."""
    if not entries:
        return None

    def when(e: Entry) -> Optional[str]:
        return taxonomy_date_of(e) if key == "taxonomy_date" else e.dates.get(key)

    dated = [(when(e), e) for e in entries if when(e)]
    if date and dated:
        earlier = [(d, e) for d, e in dated if d <= date]
        if earlier:
            return max(earlier, key=lambda de: de[0])[1]
        return min(dated, key=lambda de: de[0])[1]
    return max(dated, key=lambda de: de[0])[1] if dated else entries[-1]


def propose_combinations(entries: Iterable[Entry]) -> List[Combination]:
    """Consistent Kraken + NT + taxonomy sets from *entries*, each with a skew assessment.

    One set per Kraken database (its NT and taxonomy found by link, then by recorded date), then one set per
    NT snapshot not already used (paired with the nearest earlier taxonomy). Sets without skew come first,
    then newer before older.
    """
    entries = list(entries)
    nts = [e for e in entries if e.kind == "nt_blast"]
    taxes = [e for e in entries if e.kind == "taxonomy"]
    krakens = [e for e in entries if e.kind == "kraken"]
    by_id = {e.id: e for e in entries}
    combos: List[Combination] = []
    used_nt: set = set()
    for k in krakens:
        nt = by_id.get(k.links.get("built_from_nt", ""))
        if nt is None and k.nt_date:
            nt = next((e for e in nts if e.nt_date == k.nt_date), None)
        tax = by_id.get(k.links.get("built_from_taxonomy", ""))
        k_tax = taxonomy_date_of(k)
        if tax is None and k_tax:
            tax = next((e for e in taxes if taxonomy_date_of(e) == k_tax), None)
        skew = assess_skew(nt, tax, k)
        if nt is None:
            skew.messages.append("no registered NT database matches the one this Kraken database was built from")
            skew.level = "warning"
        if tax is None:
            skew.messages.append("no registered taxonomy matches the one this Kraken database was built with")
            skew.level = "warning"
        combos.append(Combination(nt=nt, taxonomy=tax, kraken=k, skew=skew))
        if nt is not None:
            used_nt.add(nt.id)
    for nt in nts:
        if nt.id in used_nt:
            continue
        tax = _closest(taxes, "taxonomy_date", nt.nt_date)
        combos.append(Combination(nt=nt, taxonomy=tax, kraken=None, skew=assess_skew(nt, tax, None)))
    rank = {"none": 0, "info": 1, "warning": 2}

    def newest(c: Combination) -> str:
        return (c.nt.nt_date if c.nt and c.nt.nt_date else "") or (c.kraken.nt_date if c.kraken and c.kraken.nt_date else "")

    combos.sort(key=lambda c: newest(c), reverse=True)
    combos.sort(key=lambda c: rank[c.skew.level])
    return combos


# ------------------------------------------------------------------------------ build-command hook

def register_built(items: Sequence[Tuple[str, str]], *, out=None, err=None) -> bool:
    """Register freshly built databases; ``items`` is a list of ``(kind, path)``. Never raises.

    Prints exactly one line ``registered in <registry file>`` on success and one note on failure
    (a registry problem must never fail the build that just succeeded). Returns True when registered.
    """
    out = out if out is not None else sys.stdout
    err = err if err is not None else sys.stderr
    def note(exc: Exception) -> None:
        try:
            print("note: could not record the new database in the Fillet database registry (%s)" % exc, file=err)
        except Exception:
            pass

    where = None
    try:
        # load, add and save under the best-effort lock (bounded wait), so two builds ending together keep both entries
        with _file_lock(registry_path()):
            reg = load()
            if reg.newer:
                raise RegistryError("the registry was written by a newer Fillet")
            added = 0
            for kind, path in items:           # one by one: a problem with one item does not drop the others
                try:
                    register(path, kind, how="built_by_fillet", registry=reg, save_now=False)
                    added += 1
                except Exception as exc:        # deliberately broad: nothing here may fail the command
                    note(exc)
            if added:
                where = save(reg)
    except Exception as exc:        # deliberately broad: nothing here may fail the command
        note(exc)
        return False
    if where is None:
        return False
    try:
        print("registered in %s" % where, file=out)
    except Exception:
        pass
    _record_user_paths(items)
    return True


def _record_user_paths(items: Sequence[Tuple[str, str]]) -> None:
    """Keep the per-user paths file in step with what was just built. Never raises, never fails a build.

    A redirected registry (``FILLET_DB_REGISTRY``) means a sandboxed or test run: the user paths file is then only
    written when it is redirected too (``FILLET_USER_PATHS``)."""
    try:
        from fillet.wizard import userconfig
        if userconfig.sandboxed():
            return
        for kind, path in items:
            userconfig.record_built_database(kind, path)
    except Exception:
        pass
