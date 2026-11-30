"""Reproducibility manifest written beside a saved run profile.

``<run name>.fillet_run.manifest.json`` records what the run was built from: when and with which Fillet
(version, commit), Python and tool versions, the three databases (paths, snapshot dates, Kraken build id),
the input files (size and modification time; a sha256 only for small files), the metadata, fossil and
plausibility tables, the profile's own sha256 and the settings that differ from the defaults.

This module has no Qt and never raises out of :func:`write_run_manifest`: every problem becomes a warning
in the returned list. It reads files and, at most, asks a few tools for their version (bounded timeouts,
cached for the process). It is not :mod:`fillet.manifest`, which describes database builds.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import platform
import re
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import emit, provenance

MANIFEST_SUFFIX = ".fillet_run.manifest.json"
MANIFEST_FORMAT = 1
SMALL_FILE_BYTES = 5 * 1024 * 1024          # a sha256 is recorded only for files below this size
VERSION_TIMEOUT_S = 1.0

# Option ids of the single-file tables a run can name (checksummed when small).
TABLE_OPTIONS: Tuple[Tuple[str, str], ...] = (
    ("metadata", "metadata table"),
    ("regional-taxa", "regional taxa table"),
    ("fossil-table", "fossil table"),
    ("plausible-taxa", "plausible taxa list"),
    ("never-implausible", "never-implausible list"),
    ("captive-prone", "captive-prone list"),
    ("nt-index", "NT accession index"),
)
# Single-read-file options (a run on one library).
READ_OPTIONS: Tuple[str, ...] = ("fastq-r1", "fastq-r2", "query", "bam")
_ISO = re.compile(r"\d{4}-\d{2}-\d{2}")


def manifest_name(run_name: str) -> str:
    return "%s%s" % (emit.safe_name(run_name), MANIFEST_SUFFIX)


# ------------------------------------------------------------------------------------------------ files

def _expand(path: Any) -> str:
    return os.path.abspath(os.path.expanduser(str(path))) if path else ""


def _iso_utc(seconds: float) -> str:
    return _dt.datetime.fromtimestamp(seconds, tz=_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def describe_file(path: Any, *, small_limit: int = SMALL_FILE_BYTES) -> Dict[str, Any]:
    """``{path, exists, size_bytes, mtime_utc[, sha256]}`` for one file; the checksum only for files below *small_limit*."""
    real = _expand(path)
    out: Dict[str, Any] = {"path": real or str(path or ""), "exists": False}
    if not real:
        return out
    try:
        st = os.stat(real)
    except OSError:
        return out
    if not os.path.isfile(real):
        out["is_folder"] = os.path.isdir(real)
        return out
    out.update(exists=True, size_bytes=st.st_size, mtime_utc=_iso_utc(st.st_mtime))
    if st.st_size < small_limit:
        try:
            out["sha256"] = sha256_of(real)
        except OSError:
            pass
    else:
        out["sha256"] = None
        out["sha256_note"] = "large file: size and modification time only"
    return out


# ------------------------------------------------------------------------------------------------ versions

def _bounded_run(cmd: Sequence[str], capture_output: bool = True, text: bool = True, timeout: float = VERSION_TIMEOUT_S) -> Any:
    """``subprocess.run`` that cannot outlive *timeout*: the tool runs in its own process group, and on a timeout the whole
    group is killed (a wrapper script that leaves a child holding the output pipe cannot keep the caller waiting)."""
    import signal
    import subprocess
    proc = subprocess.Popen(list(cmd), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=text, start_new_session=True)
    try:
        stdout, stderr = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass
        try:
            proc.communicate(timeout=0.5)
        except Exception:                                    # noqa: BLE001 - give up on the pipes, never wait further
            pass
        raise
    return subprocess.CompletedProcess(list(cmd), proc.returncode, stdout, stderr)


@lru_cache(maxsize=1)
def tool_versions() -> Dict[str, str]:
    """Versions of the tools found on PATH (cached for the process; each tool is bounded to VERSION_TIMEOUT_S seconds).

    The first call asks every found tool, so the window calls :func:`prefetch_tool_versions` on a worker at start and
    the save then reads the cache."""
    try:
        from . import helpcore
        found = helpcore.detect_tools()
        out = helpcore.tool_versions(found, runner=_bounded_run, timeout=VERSION_TIMEOUT_S)
        for st in found:
            out.setdefault(st.name, "not found")
        return out
    except Exception as exc:                                  # a manifest must never break a save
        return {"error": "tool versions unavailable (%s)" % exc}


def prefetch_tool_versions() -> Dict[str, str]:
    """Fill the version cache (a process per tool, each bounded): call it from a worker thread, never the GUI thread."""
    return dict(tool_versions())


def _git_dirty(root: Path) -> str:
    """'unknown': whether the working tree has uncommitted changes cannot be told from the .git files alone."""
    return "unknown"


def fillet_facts() -> Dict[str, Any]:
    facts = provenance.static_facts()
    return {
        "version": facts.get("fillet_version", "unknown"),
        "commit": facts.get("fillet_commit", "unknown"),
        "uncommitted_changes": _git_dirty(provenance.package_root()),
        "default_config_sha256": facts.get("defaults_sha256", "unknown"),
        "catalogue_version": facts.get("catalogue_version", "unknown"),
    }


# ------------------------------------------------------------------------------------------------ databases

def database_identities(options: Mapping[str, Any]) -> Dict[str, Any]:
    """The NT, taxonomy and screening databases a run names: paths, snapshot dates and the Kraken build id."""
    from . import dbstatus
    out: Dict[str, Any] = {}
    nt = options.get("blast-db-dir")
    nodes = options.get("nodes")
    kraken = options.get("kraken-db")
    if nt:
        date, where = dbstatus.nt_snapshot(os.path.expanduser(str(nt)))
        out["nt"] = {"path": _expand(nt), "snapshot_date": date or None, "snapshot_source": where or None}
    if nodes:
        info = dbstatus.taxonomy_info(str(nodes), str(kraken or ""))
        out["taxonomy"] = {"path": _expand(nodes), "date": info.display, "dump_date": info.dump or None,
                           "dump_source": info.dump_source or None, "folder_date": info.folder or None}
    if kraken:
        summary = dbstatus.kraken_summary_for_path(os.path.expanduser(str(kraken)))
        out["kraken"] = {"path": _expand(kraken), "build_id": summary.get("build_id"),
                         "built": summary.get("built"), "nt_snapshot_date": summary.get("nt_snapshot_date"),
                         "taxonomy_version": summary.get("taxonomy_version")}
    last = options.get("last-db-prefix")
    if last:
        out["last_db_prefix"] = _expand(last)
    return out


# ------------------------------------------------------------------------------------------------ inputs

def _sheet_inputs(sheet: Any, sheet_path: Optional[str]) -> List[str]:
    from . import sheetops
    table = sheet
    if table is None and sheet_path and os.path.isfile(_expand(sheet_path)):
        try:
            table = emit.read_sheet(_expand(sheet_path))
        except Exception:
            table = None
    if table is None:
        return []
    paths: List[str] = []
    wanted = [i for i, c in enumerate(table.columns) if str(c).strip() in sheetops.PATH_COLUMNS]
    for row in table.rows:
        for i in wanted:
            if i < len(row) and str(row[i]).strip():
                paths.append(str(row[i]).strip())
    return paths


def input_files(options: Mapping[str, Any], sheet: Any = None, *, limit: int = 5000) -> List[Dict[str, Any]]:
    """Every read file the run names (single-library options and the metadata sheet's path columns), unique, with size+mtime."""
    names: List[str] = []
    for key in READ_OPTIONS:
        value = options.get(key)
        if value:
            names.extend(str(v) for v in value) if isinstance(value, (list, tuple)) else names.append(str(value))
    names.extend(_sheet_inputs(sheet, options.get("metadata")))
    seen: set = set()
    out: List[Dict[str, Any]] = []
    for name in names:
        real = _expand(name)
        if real in seen:
            continue
        seen.add(real)
        entry = describe_file(real, small_limit=SMALL_FILE_BYTES)
        out.append(entry)
        if len(out) >= limit:
            break
    return out


def table_files(options: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    out: Dict[str, Dict[str, Any]] = {}
    for key, label in TABLE_OPTIONS:
        value = options.get(key)
        if value:
            entry = describe_file(value)
            entry["role"] = label
            out[key] = entry
    return out


# ------------------------------------------------------------------------------------------------ build

def build_manifest(state: Any, profile_path: Optional[str], *, sheet: Any = None, now: Optional[_dt.datetime] = None,
                   versions: Optional[Callable[[], Mapping[str, str]]] = None) -> Tuple[Dict[str, Any], List[str]]:
    """The manifest dict for *state* and the list of warnings met while collecting it. Never raises."""
    warnings: List[str] = []
    stamp = (now or _dt.datetime.now(_dt.timezone.utc))
    if stamp.tzinfo is not None:
        stamp = stamp.astimezone(_dt.timezone.utc)
    data: Dict[str, Any] = {
        "manifest_format": MANIFEST_FORMAT,
        "created_utc": stamp.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "run_name": getattr(state, "name", ""),
        "workflow": getattr(state, "workflow", ""),
    }

    def part(key: str, make: Callable[[], Any], fallback: Any) -> None:
        try:
            data[key] = make()
        except Exception as exc:
            data[key] = fallback
            warnings.append("manifest: %s could not be recorded (%s)" % (key.replace("_", " "), exc))

    options = dict(getattr(state, "options", {}) or {})
    part("fillet", fillet_facts, {})
    part("python", lambda: {"version": platform.python_version(), "implementation": platform.python_implementation(),
                            "executable": sys.executable}, {})
    part("host", lambda: provenance.host_name(), "unknown")
    part("tool_versions", lambda: dict((versions or tool_versions)()), {})
    part("databases", lambda: database_identities(options), {})
    part("inputs", lambda: input_files(options, sheet), [])
    part("tables", lambda: table_files(options), {})
    if getattr(state, "workflow", "") in ("batch", "metagenome", "classify"):
        from . import plauscheck                      # W96: the plausibility mode, and the fallback when one was taken
        part("plausibility", lambda: plauscheck.manifest_entry(state), {})
    part("changed_options", lambda: {k: v for k, v in state.changed_options().items()}, {})
    part("changed_scoring_settings", lambda: state.changed_config(), {})
    if profile_path:
        part("profile", lambda: {"path": _expand(profile_path), "sha256": sha256_of(profile_path)}, {})
    return data, warnings


def _atomic_write(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".tmp-%d" % os.getpid())
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass


def write_run_manifest(state: Any, folder: str, profile_path: Optional[str] = None, *, sheet: Any = None,
                       now: Optional[_dt.datetime] = None,
                       versions: Optional[Callable[[], Mapping[str, str]]] = None) -> Tuple[Optional[Path], List[str]]:
    """Write the manifest into *folder*; returns ``(path or None, warnings)``. Never raises.

    An existing manifest of the same name is kept as ``<name>.1`` (a still older copy is replaced)."""
    warnings: List[str] = []
    try:
        name = emit.safe_name(getattr(state, "name", "") or "run")
        target = Path(folder) / manifest_name(name)
        if profile_path is None:
            candidate = Path(folder) / ("%s.fillet_run.toml" % name)
            profile_path = str(candidate) if candidate.is_file() else None
        data, warnings = build_manifest(state, profile_path, sheet=sheet, now=now, versions=versions)
        data["warnings"] = list(warnings)
        text = json.dumps(data, indent=2, sort_keys=False, default=str) + "\n"
        if target.exists():
            try:
                os.replace(target, target.with_name(target.name + ".1"))
            except OSError as exc:
                warnings.append("manifest: the previous manifest could not be kept (%s)" % exc)
        _atomic_write(target, text)
        return target, warnings
    except Exception as exc:
        warnings.append("manifest: not written (%s)" % exc)
        return None, warnings
