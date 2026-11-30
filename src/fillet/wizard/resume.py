"""``fillet wizard --resume PATH``: find out what to reopen (no Qt).

PATH may be

* a completion marker (``completion.json``) or the state folder that holds one: the marker of a plausibility build handed
  to the terminal names the saved profile or draft to restore, the page to return to and the table that was built;
* a wizard draft folder (the one with ``manifest.json`` and ``draft.toml``);
* a run profile (``*.fillet_run.toml`` or any ``.toml``).

:func:`parse` reads only small files and raises :class:`ResumeError` with a plain message when PATH is none of these.
"""
from __future__ import annotations

import errno
import json
import os
import stat
from dataclasses import dataclass
from typing import Any, Dict, Optional

from . import completion

PAGE = "plausibility"


class ResumeError(ValueError):
    pass


@dataclass
class ResumeTarget:
    kind: str                       # "marker" | "draft" | "profile"
    path: str
    profile: str = ""               # a saved profile to open
    draft: str = ""                 # a draft folder to restore (tried before the profile)
    page: str = PAGE
    table: str = ""                 # the table that was built (regional build), '' when none
    build_kind: str = ""
    status: str = ""
    name: str = ""
    registered_id: str = ""
    cache_folder: str = ""
    registry_note: str = ""

    @property
    def built_ok(self) -> bool:
        return self.status in ("", completion.STATUS_OK)

    def banner(self) -> str:
        """The line shown on the page the wizard returns to ('' when there is nothing to announce)."""
        if self.kind != "marker":
            return ""
        if not self.built_ok:
            return "The plausibility build did not finish (%s). Nothing was added to your tables." % (self.status or "unknown status")
        if self.table:
            return "Your plausibility table was built: %s" % self.table
        if self.build_kind == "samples":
            return "Your per-sample plausibility tables were built%s." % (
                (" (cache folder: %s)" % self.cache_folder) if self.cache_folder else "")
        return ""


MAX_MARKER_BYTES = 1024 * 1024


def _read_json(path: str) -> Optional[Dict[str, Any]]:
    try:
        if not os.path.isfile(path) or os.path.getsize(path) > MAX_MARKER_BYTES:
            return None
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def _from_marker(marker: Dict[str, Any], path: str) -> ResumeTarget:
    rec = marker.get("resume") if isinstance(marker.get("resume"), dict) else {}
    site = marker.get("site") if isinstance(marker.get("site"), dict) else {}
    return ResumeTarget(
        kind="marker", path=path, profile=str(rec.get("profile") or marker.get("profile") or ""),
        draft=str(rec.get("draft") or ""), page=str(rec.get("page") or PAGE), table=str(marker.get("output") or ""),
        build_kind=str(marker.get("build_kind") or ""), status=str(marker.get("status") or ""), name=str(marker.get("name") or ""),
        registered_id=str(marker.get("registered") or ""), cache_folder=str(marker.get("folder") or ""),
        registry_note=str(site.get("note") or ""))


def _kind_problem(marker: Dict[str, Any], path: str) -> Optional[str]:
    kind = str(marker.get("kind") or "")
    if kind == completion.KIND_PLAUSIBILITY:
        return None
    what = {completion.KIND_DATABASES: "a database build", completion.KIND_SITE: "a site table build"}.get(
        kind, "a '%s' marker" % kind)
    return "%s is the completion marker of %s; --resume reopens only plausibility table builds" % (path, what)


def _stat(path: str) -> "os.stat_result":
    """``os.stat`` with a plain message for a missing path, a symbolic link loop, a bad name or an unreadable path."""
    try:
        return os.stat(path)
    except FileNotFoundError:
        raise ResumeError("%s does not exist" % path)
    except OSError as exc:
        if getattr(exc, "errno", None) == errno.ELOOP:
            raise ResumeError("%s is part of a symbolic link loop" % path)
        raise ResumeError("%s cannot be read (%s)" % (path, exc.strerror or exc))
    except ValueError:
        raise ResumeError("the path is not usable")


def parse(path: str) -> ResumeTarget:
    """Work out what *path* is. Raises :class:`ResumeError` when it cannot be used.

    Only regular files and folders are opened (never a FIFO, device or socket), a file over :data:`MAX_MARKER_BYTES`
    is not read, and a folder is checked for named files and never listed."""
    text = str(path or "")
    if not text.strip():
        raise ResumeError("(no path) does not exist")
    try:
        path = os.path.abspath(os.path.expanduser(text))
    except ValueError:
        raise ResumeError("the path is not usable")
    info = _stat(path)
    if stat.S_ISDIR(info.st_mode):
        marker = completion.read_marker(path)
        if marker is not None:
            problem = _kind_problem(marker, os.path.join(path, completion.MARKER_NAME))
            if problem:
                raise ResumeError(problem)
            return _from_marker(marker, os.path.join(path, completion.MARKER_NAME))
        if os.path.isfile(os.path.join(path, "manifest.json")) and os.path.isfile(os.path.join(path, "draft.toml")):
            return ResumeTarget(kind="draft", path=path, draft=path)
        raise ResumeError("%s holds no completion marker (completion.json) and is not a wizard draft folder" % path)
    if not stat.S_ISREG(info.st_mode):
        raise ResumeError("%s is not a regular file or a state or draft folder" % path)
    if path.endswith(".toml"):
        return ResumeTarget(kind="profile", path=path, profile=path)
    if info.st_size > MAX_MARKER_BYTES:
        raise ResumeError("%s is too large to be a completion marker (over %d KB)" % (path, MAX_MARKER_BYTES // 1024))
    data = _read_json(path)
    if data is not None and data.get("kind") and data.get("status"):
        problem = _kind_problem(data, path)
        if problem:
            raise ResumeError(problem)
        return _from_marker(data, path)
    raise ResumeError("%s is not a completion marker, a wizard draft or a run profile (.toml)" % path)
