"""``fillet db``: list, register, forget and scan the local database registry (see :mod:`fillet.dbregistry`).

Nothing here changes a database: ``forget`` removes only the registry entry and ``scan`` only reads folders.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Any, Dict, List, Sequence

from . import dbregistry as R


def add_parser(sub: "argparse._SubParsersAction") -> None:
    """Add the ``db`` subcommand (called once from ``fillet.cli.build_parser``)."""
    db = sub.add_parser(
        "db",
        help="List, register, forget or scan the local database registry (NT, taxonomy, Kraken, LAST databases).",
        description="The registry (default ~/.config/fillet/databases.json; override with $FILLET_DB_REGISTRY) remembers "
                    "where your databases are and which snapshot dates they carry. These commands never change a "
                    "database; 'forget' removes only the registry entry.",
    )
    ds = db.add_subparsers(dest="db_cmd", metavar="{list,register,forget,scan}")
    ds.required = True

    lst = ds.add_parser("list", help="Print the registered databases with their snapshot dates.")
    lst.add_argument("--kind", choices=R.KINDS, default=None, help="Only this kind of database.")
    lst.add_argument("--json", action="store_true", help="Print JSON instead of a table.")

    reg = ds.add_parser("register", help="Add a database to the registry (dates are read from its manifest or folder name).")
    reg.add_argument("path", metavar="PATH", help="Database folder (a LAST database: its prefix; a table: the file).")
    reg.add_argument("--kind", choices=R.KINDS, default=None, help="Kind of database (detected from the folder when omitted).")
    reg.add_argument("--id", dest="entry_id", default=None, metavar="ID", help="Registry id (default: made from kind and date).")
    reg.add_argument("--nt-snapshot-date", default=None, metavar="YYYY-MM-DD", help="NT snapshot date, overriding the detected one.")
    reg.add_argument("--taxonomy-date", default=None, metavar="YYYY-MM-DD", help="Taxonomy date, overriding the detected one.")
    reg.add_argument("--kraken-build-date", default=None, metavar="YYYY-MM-DD", help="Kraken build date, overriding the detected one.")
    reg.add_argument("--notes", default=None, help="Free-text note stored with the entry.")
    reg.add_argument("--skew-note", default=None, help="Record that a date difference between the databases it was built from is intended.")
    reg.add_argument("--link-nt", default=None, metavar="ID", help="Registry id of the NT database a Kraken database was built from.")
    reg.add_argument("--link-taxonomy", default=None, metavar="ID", help="Registry id of the taxonomy a Kraken database was built with.")

    fg = ds.add_parser("forget", help="Remove one entry from the registry (the files are never touched).")
    fg.add_argument("id", metavar="ID", help="Registry id (see 'fillet db list').")

    sc = ds.add_parser("scan", help="Look for databases below one or more folders (read only unless --register).")
    sc.add_argument("roots", nargs="+", metavar="ROOT", help="Folders to search.")
    sc.add_argument("--register", action="store_true", help="Add what was found (and is not yet known) to the registry.")
    sc.add_argument("--max-depth", type=int, default=4, metavar="N", help="How many folder levels to descend (default: 4).")
    sc.add_argument("--json", action="store_true", help="Print JSON instead of a table.")


def _size(n: Any) -> str:
    if not isinstance(n, int):
        return "-"
    value = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024 or unit == "TB":
            return "%d %s" % (value, unit) if unit == "B" else "%.1f %s" % (value, unit)
        value /= 1024
    return "-"


def format_table(entries: Sequence[R.Entry], status: Dict[str, str] = None) -> str:
    """A fixed-width table: id, kind, snapshot dates, how registered, size, path."""
    head = ["ID", "KIND", "NT", "TAXONOMY", "KRAKEN BUILT", "HOW", "SIZE", "PATH"]
    if status:
        head.insert(1, "STATUS")
    rows: List[List[str]] = [head]
    for e in entries:
        miss = "" if os.path.exists(e.path if e.kind != "last" else e.path + ".prj") else "  [missing]"
        row = [e.id, e.kind, e.dates.get("nt_snapshot_date", "-"), e.dates.get("taxonomy_date", "-"),
               e.dates.get("kraken_build_date", "-"), e.registered_how, _size(e.size_bytes), e.path + miss]
        if status:
            row.insert(1, status.get(e.id, ""))
        rows.append(row)
    widths = [max(len(r[i]) for r in rows) for i in range(len(head))]
    return "\n".join("  ".join(c.ljust(widths[i]) for i, c in enumerate(r)).rstrip() for r in rows)


def run_db(args: argparse.Namespace) -> int:
    cmd = args.db_cmd
    if cmd == "list":
        reg = R.load()
        for w in reg.warnings:
            print("warning: %s" % w, file=sys.stderr)
        entries = reg.list_entries(args.kind)
        if args.json:
            print(json.dumps([e.to_dict() for e in entries], indent=2))
        elif not entries:
            print("No databases registered in %s" % reg.path)
        else:
            print("Registry: %s" % reg.path)
            print(format_table(entries))
            for e in entries:
                if e.links.get("skew_note"):
                    print("  %s: %s" % (e.id, e.links["skew_note"]))
        return 0
    if cmd == "register":
        dates = {k: v for k, v in (("nt_snapshot_date", args.nt_snapshot_date), ("taxonomy_date", args.taxonomy_date),
                                   ("kraken_build_date", args.kraken_build_date)) if v}
        links = {k: v for k, v in (("skew_note", args.skew_note), ("built_from_nt", args.link_nt),
                                   ("built_from_taxonomy", args.link_taxonomy)) if v}
        known = R.load()
        for flag, key, kind in (("--link-nt", "built_from_nt", "nt_blast"), ("--link-taxonomy", "built_from_taxonomy", "taxonomy")):
            wanted = links.get(key)
            if not wanted:
                continue
            target = known.find(wanted)
            if target is None or target.kind != kind:
                what = "is not in the registry" if target is None else "is a %s entry, not a %s one" % (target.kind, kind)
                print("Error: %s %s %s (see 'fillet db list')" % (flag, wanted, what), file=sys.stderr)
                return 1
        try:
            entry = R.register(args.path, args.kind, entry_id=args.entry_id, dates=dates, links=links, notes=args.notes)
        except R.RegistryError as exc:
            print("Error: %s" % exc, file=sys.stderr)
            return 1
        print("registered %s (%s) in %s" % (entry.id, entry.kind, R.registry_path()))
        return 0
    if cmd == "forget":
        try:
            entry = R.forget(args.id)
        except R.RegistryError as exc:
            print("Error: %s" % exc, file=sys.stderr)
            return 1
        print("forgot %s (%s); the files at %s were not touched" % (entry.id, entry.kind, entry.path))
        return 0
    if cmd == "scan":
        found = R.scan(args.roots, max_depth=args.max_depth)
        reg = R.load()
        known = {e.id: ("known" if reg.find_path(e.path, e.kind) else "new") for e in found}
        if args.register:
            try:
                added, _ = R.register_scan(found)       # loads, adds and saves under the registry lock
            except R.RegistryError as exc:
                print("Error: %s" % exc, file=sys.stderr)
                return 1
            added_paths = {(e.path, e.kind) for e in added}
            known = {e.id: ("registered" if (e.path, e.kind) in added_paths else "known") for e in found}
            reg = R.load()
        if args.json:
            print(json.dumps([dict(e.to_dict(), status=known.get(e.id)) for e in found], indent=2))
        elif not found:
            print("No databases found.")
        else:
            print(format_table(found, known))
            if args.register:
                if added_paths:
                    print("registered in %s" % reg.path)
                else:
                    print("nothing new to register (every database found is already in the registry)")
            else:
                print("(read only: nothing was registered; add --register to record these)")
        return 0
    return 2
