"""Provenance stamps for generated artifacts: version, commit, defaults checksum, database dates, host.

Everything here is read-only and cheap. The facts that cannot change while the program runs
(version, commit, defaults checksum, host name) are computed once and cached; database dates are
read from the build manifest sidecar or from ISO-dated folder names and cached per path set. Nothing
runs ``blastdbcmd``.
"""
from __future__ import annotations

import hashlib
import os
import re
import socket
import subprocess
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Optional

import fillet

_ISO_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_GIT_TIMEOUT_S = 2


def package_root() -> Path:
    """Folder that holds ``src/fillet`` in a source checkout (parent of ``src``)."""
    return Path(fillet.__file__).resolve().parents[2]


def _commit_from_git_files(root: Path) -> Optional[str]:
    """Short commit read straight from ``.git/HEAD`` (no process is started); None when it cannot be read this way."""
    git = root / ".git"
    try:
        if git.is_file():                         # a linked work tree: ".git" holds "gitdir: <path>"
            text = git.read_text(encoding="utf-8", errors="replace").strip()
            if not text.startswith("gitdir:"):
                return None
            git = Path(text.split(":", 1)[1].strip())
            if not git.is_absolute():
                git = root / git
        head = (git / "HEAD").read_text(encoding="utf-8", errors="replace").strip()
        if head.startswith("ref:"):
            ref = head.split(":", 1)[1].strip()
            for base in (git, _common_dir(git)):
                path = base / ref
                if path.is_file():
                    head = path.read_text(encoding="utf-8", errors="replace").strip()
                    break
            else:
                head = ""
                for base in (git, _common_dir(git)):
                    packed = base / "packed-refs"
                    if packed.is_file():
                        for line in packed.read_text(encoding="utf-8", errors="replace").splitlines():
                            parts = line.split()
                            if len(parts) == 2 and parts[1] == ref:
                                head = parts[0]
                                break
                    if head:
                        break
        return head[:7] if re.fullmatch(r"[0-9a-f]{40}", head) else None
    except OSError:
        return None


def _common_dir(git: Path) -> Path:
    try:
        text = (git / "commondir").read_text(encoding="utf-8").strip()
    except OSError:
        return git
    return (git / text).resolve()


@lru_cache(maxsize=1)
def fillet_commit() -> str:
    """Short git commit of the running source tree, or ``"unknown"`` when it is not a repository.

    Read from the ``.git`` files first (instant, independent of host load); a short ``git`` call is the fallback.
    The result is computed once per process and cached.
    """
    root = package_root()
    if not (root / "src" / "fillet").is_dir():
        return "unknown"           # not a source checkout (an installed copy may sit inside an unrelated repository)
    found = _commit_from_git_files(root)
    if found:
        return found
    try:
        proc = subprocess.run(
            ["git", "-c", "safe.directory=%s" % root, "-C", str(root), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, timeout=_GIT_TIMEOUT_S, check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    text = (proc.stdout or "").strip()
    return text if proc.returncode == 0 and re.fullmatch(r"[0-9a-f]{4,40}", text) else "unknown"


@lru_cache(maxsize=1)
def defaults_sha256() -> str:
    """sha256 of the installed ``default_config.toml``."""
    path = Path(fillet.__file__).resolve().parent / "data" / "default_config.toml"
    try:
        return hashlib.sha256(path.read_bytes()).hexdigest()
    except OSError:
        return "unknown"


@lru_cache(maxsize=1)
def host_name() -> str:
    return socket.gethostname() or "unknown"


@lru_cache(maxsize=1)
def static_facts() -> Dict[str, str]:
    """Facts that cannot change during a session."""
    from .catalogue import load_catalogue
    return {
        "fillet_version": str(getattr(fillet, "__version__", "unknown")),
        "fillet_commit": fillet_commit(),
        "defaults_sha256": defaults_sha256(),
        "catalogue_version": str(load_catalogue().meta.get("catalogue_version", "unknown")),
        "saved_by_host": host_name(),
    }


def _dated_name(path: Optional[str]) -> Optional[str]:
    """The ISO date a folder is named after (``.../2026-07-20``), else None."""
    if not path:
        return None
    name = Path(str(path).rstrip("/")).name
    return name if _ISO_DATE.match(name) else None


def _manifest(path: Optional[str]) -> Optional[Dict[str, Any]]:
    if not path:
        return None
    from fillet.manifest import load_manifest
    return load_manifest(path)


@lru_cache(maxsize=64)
def _db_dates_cached(blast_db_dir: str, nodes: str, kraken_db: str) -> Dict[str, str]:
    dates: Dict[str, str] = {}
    nt_manifest = _manifest(blast_db_dir)
    snapshot = ((nt_manifest or {}).get("source") or {}).get("nt_snapshot_date") or _dated_name(blast_db_dir)
    if snapshot:
        dates["nt_snapshot"] = str(snapshot)
    if nodes:
        from . import dbstatus
        info = dbstatus.taxonomy_info(nodes, kraken_db)         # the single source of taxonomy dates
        if info.dump or info.folder:
            dates["taxonomy"] = info.display[len("taxonomy "):]
    kraken_manifest = _manifest(kraken_db)
    if kraken_manifest and kraken_manifest.get("build_id"):
        dates["kraken_build_id"] = str(kraken_manifest["build_id"])
    return dates


def db_dates(blast_db_dir: Optional[str] = None, nodes: Optional[str] = None, kraken_db: Optional[str] = None) -> Dict[str, str]:
    """Database dates known without running any tool (manifest sidecars, then folder names)."""
    return dict(_db_dates_cached(str(blast_db_dir or ""), str(nodes or ""), str(kraken_db or "")))


DB_CHOICE_KEY = "db_choice"


def db_choice_lines(choice: Optional[Dict[str, Any]]) -> list:
    """Plain-text lines describing the databases chosen from the registry (ids and snapshot dates); [] when none.

    *choice* is ``state.provenance["db_choice"]`` as written by :func:`fillet.wizard.dbchoice.select`.
    """
    if not isinstance(choice, dict) or not choice:
        return []
    lines = []
    if choice.get("nt_id"):
        lines.append("NT database %s (snapshot %s)" % (choice["nt_id"], choice.get("nt_snapshot_date") or "date unknown"))
    if choice.get("taxonomy_id"):
        shown = str(choice.get("taxonomy_display") or "")
        if shown.startswith("taxonomy "):
            shown = shown[len("taxonomy "):]
        if " (folder " in shown and shown.endswith(")"):                 # no nested brackets inside the line below
            shown = shown.replace(" (folder ", ", folder ")[:-1]
        lines.append("Taxonomy %s (%s)" % (choice["taxonomy_id"], shown or ("dated %s" % (choice.get("taxonomy_date") or "date unknown"))))
    if choice.get("kraken_id"):
        built = ", ".join(part for part in (
            "NT %s" % choice["kraken_nt_snapshot_date"] if choice.get("kraken_nt_snapshot_date") else "",
            "taxonomy %s" % choice["kraken_taxonomy_date"] if choice.get("kraken_taxonomy_date") else "") if part)
        text = "Kraken database %s" % choice["kraken_id"]
        if built:
            text += " (built from %s)" % built
        if choice.get("kraken_build_id"):
            text += ", build %s" % choice["kraken_build_id"]
        lines.append(text)
    for key, label in (("last_id", "LAST database"), ("uniqueness_index_id", "Uniqueness index"),
                       ("regional_table_id", "Regional taxa table"), ("fossil_table_id", "Fossil table")):
        if choice.get(key):
            lines.append("%s %s" % (label, choice[key]))
    if choice.get("skew"):
        lines.append("Date check (%s): %s" % (choice.get("skew_level") or "info", choice["skew"]))
    return lines


def collect(state: Any = None) -> Dict[str, Any]:
    """The ``[provenance]`` table for *state* (database dates included when the state names databases)."""
    facts: Dict[str, Any] = dict(static_facts())
    if state is not None:
        opts = state.options
        dates = db_dates(opts.get("blast-db-dir"), opts.get("nodes"), opts.get("kraken-db"))
        if state.workflow == "prepare-databases":
            dates = db_dates(opts.get("prepare.outdir"), None, opts.get("prepare.db-dir"))
        if dates:
            facts["db_dates"] = dates
    return facts
