"""Locate the NT BLAST database used to look up reference letters / read strands (W61).

Resolution order (first one that exists wins):

1. an explicit choice (the window's ``alignment/blastdb`` QSettings value, passed in by the GUI layer),
2. environment variable ``FILLET_NT_BLASTDB``,
3. the database recorded in the ``.fillet`` file itself (``pipeline_params``: ``blast_db_dir`` /
   ``blast_db`` / ``nt_blast_db`` ... any ``stage=classify`` key with blast + db in its name),

There is no built-in default location: when none of these resolves, :func:`detect_blast_db` returns
``DbChoice(None, "none")`` and callers show :data:`NO_DB_MESSAGE` (reference letters / strands are then simply
unavailable; nothing crashes).

A "BLAST database prefix" is the path without the volume/extension suffix (``.../2026-07-20/nt``).  A directory
is accepted and mapped to ``<dir>/nt`` (or the single ``*.nin``/``*.nal`` prefix found in it).  Existence is
checked by the presence of a ``<prefix>.nal`` alias or ``<prefix>.NNN.nin`` / ``<prefix>.nin`` volume file; no
sequence data is read.
"""
from __future__ import annotations

import glob
import os
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

ENV_VAR = "FILLET_NT_BLASTDB"
SETTINGS_KEY = "alignment/blastdb"
NO_DB_MESSAGE = ("No NT BLAST database is configured. Set the FILLET_NT_BLASTDB environment variable to the "
                 "database prefix (e.g. /path/to/blastdb/nt) or choose it via 'Reference database...' in the "
                 "alignment window.")


@dataclass(frozen=True)
class DbChoice:
    path: Optional[str]          # BLAST db prefix, or None
    source: str                  # 'settings' | 'env' | 'file' | 'none'


def db_prefix_exists(prefix: str) -> bool:
    if not prefix:
        return False
    try:
        if os.path.isfile(prefix + ".nal") or os.path.isfile(prefix + ".nin"):
            return True
        return bool(glob.glob(prefix + ".*.nin"))
    except OSError:
        return False


def normalise_db_path(p: str) -> Optional[str]:
    """Directory or prefix -> BLAST db prefix (existing), else None."""
    if not p:
        return None
    p = os.path.expanduser(str(p).strip())
    if db_prefix_exists(p):
        return p
    if os.path.isdir(p):
        cand = os.path.join(p, "nt")
        if db_prefix_exists(cand):
            return cand
        try:
            found = sorted(glob.glob(os.path.join(p, "*.nal")))
            if found:
                return found[0][:-4]
            vols = sorted(glob.glob(os.path.join(p, "*.nin")))
            if vols:
                stem = os.path.basename(vols[0])[:-4]
                return os.path.join(p, stem.split(".")[0])
        except OSError:
            return None
    return None


def db_from_fillet_file(fillet_path: str | Path, con=None, lock=None) -> Optional[str]:
    """DB path recorded in ``pipeline_params`` (one query on a tiny table; read-only, never builds anything).

    *con* (and *lock*) reuse an already-open connection (zip-wrapped files); otherwise the file is opened
    read-only and immutable."""
    sql = ("SELECT stage, param_key, param_value FROM pipeline_params "
           "WHERE param_key LIKE '%blast%' OR param_key LIKE '%nt_db%'")
    try:
        if con is not None:
            if lock is not None:
                with lock:
                    rows = con.execute(sql).fetchall()
            else:
                rows = con.execute(sql).fetchall()
        else:
            uri = f"file:{Path(str(fillet_path)).as_posix()}?mode=ro&immutable=1"
            c2 = sqlite3.connect(uri, uri=True, timeout=5)
            try:
                rows = c2.execute(sql).fetchall()
            finally:
                c2.close()
    except Exception:
        return None
    for _stage, key, val in sorted(rows, key=lambda r: (r[0] != "classify", r[1] != "blast_db_dir")):
        if val:
            got = normalise_db_path(str(val))
            if got:
                return got
    return None


def detect_blast_db(fillet_path: Optional[str | Path] = None, explicit: Optional[str] = None, *,
                    con=None, lock=None) -> DbChoice:
    """First existing database in the documented order (see module docstring)."""
    if explicit:
        got = normalise_db_path(explicit)
        if got:
            return DbChoice(got, "settings")
    env = os.environ.get(ENV_VAR)
    if env:
        got = normalise_db_path(env)
        if got:
            return DbChoice(got, "env")
    if fillet_path or con is not None:
        got = db_from_fillet_file(fillet_path or "", con, lock)
        if got:
            return DbChoice(got, "file")
    return DbChoice(None, "none")
