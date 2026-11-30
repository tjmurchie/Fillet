"""Completion markers of detached database builds (no Qt).

A generated database-preparation script runs detached and may finish days after the wizard window was closed. When it
ends, it calls ``python -m fillet.wizard.completion write ...``, which

* writes ``completion.json`` into the run state folder: kind, status, finish time, the databases it built (kind, folder,
  snapshot dates) and whether the per-user paths file was updated;
* when the build succeeded and this is a real (not sandboxed) run, stores the built databases in the per-user paths file
  (:func:`fillet.wizard.userconfig.record_built_database`).

The wizard reads the markers of recorded launches (``launched_runs.json``, see :mod:`fillet.wizard.monitor`) at start-up
and on the Databases and Pre-setup pages, and shows the ones it has not shown before. Writing never raises: a marker
problem must not turn a finished build into a failed one.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

MARKER_NAME = "completion.json"
SEEN_NAME = "completions_seen.json"
VERSION = 1
STATUS_OK, STATUS_FAILED, STATUS_INTERRUPTED = "ok", "failed", "interrupted"
# marker kind of the database chain; the site-table chain uses "prepare-site"
KIND_DATABASES, KIND_SITE = "prepare-databases", "prepare-site"
# a plausibility table build handed to the terminal (see fillet.wizard.plaushandoff)
KIND_PLAUSIBILITY = "plausibility"
PART_KIND = {"nt": "nt_blast", "taxonomy": "taxonomy", "kraken": "kraken"}


def marker_path(state_dir: str) -> Path:
    return Path(state_dir) / MARKER_NAME


def _now_iso() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def status_for_exit(code: int) -> str:
    if code == 0:
        return STATUS_OK
    return STATUS_INTERRUPTED if code in (130, 143) else STATUS_FAILED


# ------------------------------------------------------------------------------------------------ resolving built folders

def _newest_child(folder: str, marker_file: str) -> str:
    """The newest sub-folder of *folder* that holds *marker_file* (an automatically named build goes into one)."""
    best, best_time = "", -1.0
    try:
        with os.scandir(folder) as it:
            for e in it:
                try:
                    probe = os.path.join(e.path, marker_file)
                    if e.is_dir() and os.path.isfile(probe):
                        t = os.stat(probe).st_mtime
                        if t > best_time:
                            best, best_time = e.path, t
                except OSError:
                    continue
    except OSError:
        return ""
    return best


def expected_kraken_name(blast_dir: str, prefix: str, suffix: str) -> str:
    """The folder name an automatically named screening-database build gets (the same function the build uses); '' on failure."""
    try:
        from fillet.manifest import generate_kraken_db_name, get_nt_snapshot_date
        return str(generate_kraken_db_name(get_nt_snapshot_date(blast_dir), prefix, suffix) or "")
    except Exception:                                   # noqa: BLE001
        return ""


def resolve_built(part: str, folder: str, expected_name: str = "") -> str:
    """The folder that holds the built database of *part* (``nt`` | ``taxonomy`` | ``kraken``), or '' when none is there.

    *expected_name* is the exact sub-folder an automatically named screening-database build creates; when it is given
    only that folder counts, never a newer or older neighbour."""
    from . import dbstatus
    folder = os.path.expanduser(folder or "")
    if not folder or not os.path.isdir(folder):
        return ""
    if part == "kraken" and expected_name:
        exact = os.path.join(folder, expected_name)
        return exact if os.path.isfile(os.path.join(exact, dbstatus.MANIFEST_FILENAME)) else ""
    if part == "taxonomy":
        if os.path.isfile(os.path.join(folder, "nodes.dmp")) and os.path.isfile(os.path.join(folder, "names.dmp")):
            return folder
        return _newest_child(folder, "nodes.dmp")
    if part == "kraken":
        if os.path.isfile(os.path.join(folder, dbstatus.MANIFEST_FILENAME)):
            return folder
        return _newest_child(folder, dbstatus.MANIFEST_FILENAME)
    if part == "nt":
        try:
            return folder if dbstatus.R._is_nt(dbstatus._scan_top(folder)) else ""
        except OSError:
            return ""
    return ""


def built_item(part: str, path: str) -> Dict[str, str]:
    """``{kind, part, path, snapshot, taxonomy_date, kraken_nt_snapshot}`` for one built folder (dates when known)."""
    from . import dbstatus
    item = {"part": part, "kind": PART_KIND[part], "path": path}
    if part == "nt":
        date, _where = dbstatus.nt_snapshot(path)
        if date:
            item["snapshot"] = date
    elif part == "taxonomy":
        info = dbstatus.taxonomy_info(path)
        if info.best:
            item["taxonomy_date"] = info.best
    else:
        manifest = dbstatus.read_manifest(path) or {}
        source = manifest.get("source") if isinstance(manifest.get("source"), dict) else {}
        if source.get("nt_snapshot_date"):
            item["kraken_nt_snapshot"] = str(source["nt_snapshot_date"])
        built = dbstatus._date_text(manifest.get("created_at"))
        if built:
            item["built"] = built
    return item


# ------------------------------------------------------------------------------------------------ writing

def _atomic_json(target: Path, data: Mapping[str, Any]) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".completion.", suffix=".tmp", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=1)
        os.replace(tmp, str(target))
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def write_marker(state_dir: str, *, kind: str, status: str, exit_code: int = 0, name: str = "",
                 built: Sequence[Mapping[str, str]] = (), remember: bool = True, finished: Optional[str] = None,
                 extra: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    """Write the marker and, for a successful real run, store the built databases in the per-user paths file.

    *extra* adds further keys to the marker (a plausibility build records its table, site and resume record there).
    Returns the marker dict (with ``paths_file`` set to what happened). Never raises."""
    marker: Dict[str, Any] = {"version": VERSION, "kind": kind, "status": status, "exit_code": int(exit_code), "name": name,
                              "finished": finished or _now_iso(), "built": [dict(b) for b in built], "paths_file": ""}
    for key, value in (extra or {}).items():
        marker.setdefault(key, value)
    try:
        from . import userconfig
        if remember and status == STATUS_OK and marker["built"]:
            if userconfig.sandboxed():
                marker["paths_file"] = "not updated (sandboxed run)"
            else:
                results = [userconfig.record_built_database(str(b.get("kind")), str(b.get("path"))) for b in marker["built"]
                           if b.get("kind") in userconfig.KIND_KEYS]
                if results and all(ok for ok, _msg in results):
                    marker["paths_file"] = "updated: %s" % results[-1][1]
                elif results:
                    marker["paths_file"] = "not updated: %s" % next(msg for ok, msg in results if not ok)
        elif status != STATUS_OK:
            marker["paths_file"] = "not updated (the build did not finish)"
    except Exception as exc:                    # noqa: BLE001 - never fail a finished build
        marker["paths_file"] = "not updated (%s)" % exc
    try:
        _atomic_json(marker_path(state_dir), marker)
    except Exception:                           # noqa: BLE001
        pass
    return marker


# ------------------------------------------------------------------------------------------------ reading

def read_marker(state_dir: str) -> Optional[Dict[str, Any]]:
    try:
        mp = marker_path(state_dir)
        if not mp.is_file() or mp.stat().st_size > 1024 * 1024:
            return None
        data = json.loads(mp.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict) or not data.get("kind") or not data.get("status"):
        return None
    data["state_dir"] = str(state_dir)
    if not isinstance(data.get("built"), list):
        data["built"] = []
    return data


def seen_path() -> Path:
    from . import monitor
    return monitor.records_path().with_name(SEEN_NAME)


def _seen_key(marker: Mapping[str, Any]) -> str:
    return "%s|%s" % (marker.get("state_dir", ""), marker.get("finished", ""))


def _seen() -> List[str]:
    try:
        data = json.loads(seen_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    items = data.get("seen") if isinstance(data, dict) else None
    return [str(x) for x in items] if isinstance(items, list) else []


def mark_seen(marker: Mapping[str, Any]) -> bool:
    """Remember that the user has been told about this marker. Never raises."""
    try:
        items = _seen()
        key = _seen_key(marker)
        if key not in items:
            items.append(key)
        _atomic_json(seen_path(), {"seen": items[-300:]})
        return True
    except Exception:                           # noqa: BLE001
        return False


def scan_markers(records: Optional[List[Dict[str, Any]]] = None, *, include_seen: bool = False,
                 extra_state_dirs: Sequence[str] = ()) -> List[Dict[str, Any]]:
    """Markers of the recorded launches (newest first), by default only those not yet shown to the user."""
    from . import monitor
    if records is None:
        try:
            records = monitor.list_runs(60)
        except Exception:                       # noqa: BLE001
            records = []
    dirs = [str(r.get("state_dir")) for r in records if r.get("state_dir")] + [str(d) for d in extra_state_dirs]
    seen = set() if include_seen else set(_seen())
    out: List[Dict[str, Any]] = []
    done = set()
    for d in dirs:
        if d in done:
            continue
        done.add(d)
        marker = read_marker(d)
        if marker is None:
            continue
        if not include_seen and _seen_key(marker) in seen:
            continue
        out.append(marker)
    out.sort(key=lambda m: str(m.get("finished") or ""), reverse=True)
    return out


def marker_text(marker: Mapping[str, Any]) -> str:
    """One plain-text line about a finished build."""
    kind = {KIND_DATABASES: "Database build", KIND_PLAUSIBILITY: "Plausibility table build"}.get(marker.get("kind"), "Site table build")
    name = " '%s'" % marker["name"] if marker.get("name") else ""
    when = str(marker.get("finished") or "")[:16].replace("T", " ")
    status = {"ok": "finished", "failed": "failed", "interrupted": "was interrupted"}.get(str(marker.get("status")), "ended")
    bits = []
    for b in marker.get("built") or []:
        label = {"nt": "NT", "taxonomy": "taxonomy", "kraken": "screening database"}.get(b.get("part"), b.get("kind", ""))
        date = b.get("snapshot") or b.get("taxonomy_date") or b.get("kraken_nt_snapshot") or ""
        bits.append("%s %s" % (label, date) if date else label)
    return "%s%s %s%s%s" % (kind, name, status, (" on " + when) if when else "", (" (" + ", ".join(bits) + ")") if bits else "")


# ------------------------------------------------------------------------------------------------ command line

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m fillet.wizard.completion",
                                 description="Write the completion marker of a finished database preparation chain.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("write", help="write completion.json into a state folder")
    w.add_argument("--state-dir", required=True)
    w.add_argument("--kind", default=KIND_DATABASES)
    w.add_argument("--name", default="")
    w.add_argument("--exit-code", type=int, default=0)
    w.add_argument("--nt", default="")
    w.add_argument("--taxonomy", default="")
    w.add_argument("--kraken", default="")
    w.add_argument("--site-table", default="")
    w.add_argument("--kraken-blast-dir", default="", help="NT folder of an automatically named screening-database build")
    w.add_argument("--kraken-prefix", default="")
    w.add_argument("--kraken-suffix", default="")
    w.add_argument("--no-remember", action="store_true", help="do not update the per-user paths file")
    args = ap.parse_args(list(argv) if argv is not None else None)
    built: List[Dict[str, str]] = []
    if args.exit_code == 0:
        for part, folder in (("taxonomy", args.taxonomy), ("nt", args.nt), ("kraken", args.kraken)):
            expected = ""
            if part == "kraken" and args.kraken_blast_dir and folder:
                expected = expected_kraken_name(args.kraken_blast_dir, args.kraken_prefix, args.kraken_suffix)
                if not expected:
                    print("Note: the expected screening-database folder name could not be worked out, so it was not recorded.",
                          file=sys.stderr)
                    continue
            real = resolve_built(part, folder, expected) if folder else ""
            if real:
                built.append(built_item(part, real))
    if args.site_table and args.exit_code == 0 and os.path.isfile(args.site_table):
        built.append({"part": "site", "kind": "site_table", "path": args.site_table})
    marker = write_marker(args.state_dir, kind=args.kind, status=status_for_exit(args.exit_code), exit_code=args.exit_code,
                          name=args.name, built=built, remember=not args.no_remember)
    print("completion marker written: %s (%s)" % (marker_path(args.state_dir), marker.get("paths_file") or "paths file not involved"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
