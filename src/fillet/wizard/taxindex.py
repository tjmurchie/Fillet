"""The fossil page's taxon lookup, built out of process and cached on disk.

Reading the full NCBI ``nodes.dmp`` / ``names.dmp`` in Python takes about half a minute and more than 2 GB of memory. Doing that
in a thread of the wizard process starves the window (the thread holds the GIL in long stretches), so the build runs in a
**subprocess** (``python -m fillet.wizard.taxindex build NODES NAMES OUT``) that streams the two files into a small SQLite file.
The wizard only opens that file read-only and answers each query with an indexed SQL lookup: the window never parses the
taxonomy, memory stays small, and the second session (and every later run on the same taxonomy) opens instantly.

The cache lives in ``$FILLET_TAXINDEX_CACHE``, else ``$XDG_CACHE_HOME/fillet/taxindex``, else ``~/.cache/fillet/taxindex``, as
``<sha1 of the file paths, sizes and modification times>.sqlite``; a changed taxonomy gives a new key, and older files of the
same taxonomy folder are pruned (the newest :data:`KEEP_PER_FOLDER` stay). Files are written under a temporary name and moved
into place atomically, so a crashed or concurrent build never leaves a half-written index.

Under pytest the default is the in-process path (``FILLET_TAXINDEX_MODE=inprocess``) and a throw-away cache folder, so tests
never touch the user's cache; set ``FILLET_TAXINDEX_MODE=process`` (and ``FILLET_TAXINDEX_CACHE``) to exercise this module.
"""
from __future__ import annotations

import functools
import hashlib
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

SCHEMA_VERSION = 2
KEEP_PER_FOLDER = 2
BUILD_TIMEOUT_S = 1800
SYNONYM_CLASSES = ("synonym", "genbank synonym", "common name")      # as fillet.taxonomy.Taxonomy.from_ncbi(load_synonyms=True)
_PREFIX_END = "\U0010ffff"
_TEST_CACHE: Optional[str] = None


# ------------------------------------------------------------------------------------------------ where and how

def mode() -> str:
    """``process`` (the wizard default) or ``inprocess`` (the old in-memory parse; the default under pytest)."""
    forced = os.environ.get("FILLET_TAXINDEX_MODE", "").strip().lower()
    if forced in ("process", "inprocess"):
        return forced
    return "inprocess" if os.environ.get("PYTEST_CURRENT_TEST") else "process"


def cache_dir() -> Path:
    global _TEST_CACHE
    explicit = os.environ.get("FILLET_TAXINDEX_CACHE", "").strip()
    if explicit:
        return Path(explicit).expanduser()
    if os.environ.get("PYTEST_CURRENT_TEST"):                   # never the user's cache from a test run
        if _TEST_CACHE is None:
            _TEST_CACHE = tempfile.mkdtemp(prefix="fillet_taxindex_test_")
        return Path(_TEST_CACHE)
    base = os.environ.get("XDG_CACHE_HOME", "").strip() or os.path.join(os.path.expanduser("~"), ".cache")
    return Path(base) / "fillet" / "taxindex"


def _stamp(path: str) -> str:
    try:
        st = os.stat(path)
    except OSError:
        return "missing"
    return "%d:%d" % (st.st_size, st.st_mtime_ns)


def merged_path(nodes: str) -> str:
    return os.path.join(os.path.dirname(os.path.abspath(nodes)), "merged.dmp")


def cache_key(nodes: str, names: str) -> str:
    """Stable key of this taxonomy: schema version, absolute paths, sizes and modification times (merged.dmp included)."""
    from .fossiltable import LOOKUP_RANKS
    parts = [str(SCHEMA_VERSION), ",".join(LOOKUP_RANKS)]          # the stored lookup-rank flags depend on this list
    for p in (nodes, names, merged_path(nodes)):
        parts += [os.path.abspath(p), _stamp(p)]
    return hashlib.sha1("\n".join(parts).encode("utf-8")).hexdigest()[:24]


def db_path(nodes: str, names: str, cache: Optional[Path] = None) -> Path:
    folder_tag = hashlib.sha1(os.path.dirname(os.path.abspath(nodes)).encode("utf-8")).hexdigest()[:8]
    return (cache or cache_dir()) / ("%s_%s.sqlite" % (folder_tag, cache_key(nodes, names)))


def is_valid(path: Path) -> bool:
    """True when *path* is a finished index of this schema version."""
    try:
        if not path.is_file():
            return False
        con = sqlite3.connect("file:%s?mode=ro" % path, uri=True)
        try:
            row = con.execute("SELECT value FROM meta WHERE key='schema'").fetchone()
            done = con.execute("SELECT value FROM meta WHERE key='complete'").fetchone()
        finally:
            con.close()
        return bool(row and row[0] == str(SCHEMA_VERSION) and done and done[0] == "1")
    except sqlite3.Error:
        return False


def _prune(path: Path) -> None:
    """Keep the newest :data:`KEEP_PER_FOLDER` indexes of the same taxonomy folder (same filename prefix)."""
    prefix = path.name.split("_", 1)[0] + "_"
    try:
        siblings = sorted((p for p in path.parent.glob(prefix + "*.sqlite") if p != path), key=lambda p: p.stat().st_mtime, reverse=True)
    except OSError:
        return
    for old in siblings[max(0, KEEP_PER_FOLDER - 1):]:
        try:
            old.unlink()
        except OSError:
            pass


def ensure_db(nodes: str, names: str, *, cache: Optional[Path] = None, timeout: float = BUILD_TIMEOUT_S) -> Path:
    """Path of the index of *nodes*/*names*, building it in a subprocess when the cache has none. Raises ``RuntimeError``."""
    out = db_path(nodes, names, cache)
    if is_valid(out):
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-m", "fillet.wizard.taxindex", "build", os.path.abspath(nodes), os.path.abspath(names), str(out)]
    nice = shutil.which("nice")
    if nice:
        cmd = [nice, "-n", "5"] + cmd                         # the window stays responsive on a busy machine
    env = dict(os.environ)
    src_root = str(Path(__file__).resolve().parents[2])      # the folder that holds the ``fillet`` package
    env["PYTHONPATH"] = os.pathsep.join([src_root] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env, check=False)
    except (OSError, subprocess.SubprocessError) as exc:
        raise RuntimeError("could not start the taxonomy index build: %s" % exc)
    if proc.returncode != 0 or not is_valid(out):
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-3:]
        raise RuntimeError("the taxonomy index build failed (exit %s): %s" % (proc.returncode, " | ".join(tail) or "no message"))
    _prune(out)
    return out


# ------------------------------------------------------------------------------------------------ the builder (subprocess)

def _split(line: str) -> List[str]:
    return [p.strip() for p in line.split("|")]


def build(nodes: str, names: str, out_path: str) -> int:
    """Stream *nodes* and *names* into a new SQLite index at *out_path* (atomic). Returns the number of taxa.

    Holds one dict of the nodes (taxid -> parent, rank) and one of the scientific names at a time: about a third of the
    memory the full in-process Taxonomy needs, and none of it in the wizard window's process.
    """
    from fillet.taxonomy import _strip_authority

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name("%s.building-%d" % (out.name, os.getpid()))
    if tmp.exists():
        tmp.unlink()
    con = sqlite3.connect(str(tmp))
    try:
        con.executescript(
            "PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=FILE;"
            "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);"
            "CREATE TABLE taxa(taxid TEXT PRIMARY KEY, parent TEXT, rank TEXT, name TEXT) WITHOUT ROWID;"   # one B-tree probe per taxon
            "CREATE TABLE sci(key TEXT, taxid TEXT, lk INTEGER, rank TEXT);"   # lk: 1 when the taxon's rank is a lookup rank
            "CREATE TABLE syn(key TEXT, taxid TEXT, lk INTEGER, rank TEXT);"
            "CREATE TABLE auth(key TEXT, taxid TEXT);"
            "CREATE TABLE merged(old TEXT, new TEXT);")
        nodes_map: Dict[str, Tuple[str, str]] = {}
        with open(nodes, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split(line)
                if len(parts) < 3:
                    continue
                nodes_map[parts[0]] = (parts[1], sys.intern(parts[2]))
        sci_name: Dict[str, str] = {}
        syn: Set[Tuple[str, str]] = set()
        auth: Set[Tuple[str, str]] = set()
        with open(names, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split(line)
                if len(parts) < 4:
                    continue
                taxid, name, name_class = parts[0], parts[1], parts[3]
                if taxid not in nodes_map:
                    continue
                if name_class == "scientific name":
                    sci_name[taxid] = name
                elif name_class in SYNONYM_CLASSES:
                    syn.add((name.lower(), taxid))
                    stripped = _strip_authority(name)
                    if stripped:
                        auth.add((stripped, taxid))
        from .fossiltable import LOOKUP_RANKS
        lookup = frozenset(LOOKUP_RANKS)
        batch = 200000
        rows: List[Tuple[str, str, str, str]] = []
        sci_rows: List[Tuple[str, str, int, str]] = []
        for taxid in sorted(nodes_map):                     # sorted: a WITHOUT ROWID table fills fastest in key order
            parent, rank = nodes_map[taxid]
            name = sci_name.get(taxid, taxid)
            rows.append((taxid, parent, rank, name))
            if name and name != taxid:
                sci_rows.append((name.lower(), taxid, 1 if rank in lookup else 0, rank))
            if len(rows) >= batch:
                con.executemany("INSERT INTO taxa VALUES (?,?,?,?)", rows)
                con.executemany("INSERT INTO sci VALUES (?,?,?,?)", sci_rows)
                rows, sci_rows = [], []
        con.executemany("INSERT INTO taxa VALUES (?,?,?,?)", rows)
        con.executemany("INSERT INTO sci VALUES (?,?,?,?)", sci_rows)
        con.executemany("INSERT INTO syn VALUES (?,?,?,?)",
                        [(k, t, 1 if nodes_map[t][1] in lookup else 0, nodes_map[t][1]) for k, t in sorted(syn)])
        con.executemany("INSERT INTO auth VALUES (?,?)", sorted(auth))
        count = len(nodes_map)
        del nodes_map, sci_name, syn, auth
        merged = merged_path(nodes)
        if os.path.isfile(merged):
            mrows = []
            with open(merged, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    parts = _split(line)
                    if len(parts) >= 2 and parts[0] and parts[1]:
                        mrows.append((parts[0], parts[1]))
            con.executemany("INSERT INTO merged VALUES (?,?)", mrows)
        con.executescript(
            "CREATE INDEX sci_key ON sci(key);"
            "CREATE INDEX syn_key ON syn(key);"
            "CREATE INDEX sci_lk ON sci(key, taxid, rank) WHERE lk=1;"     # the prefix search reads only this covering index
            "CREATE INDEX syn_lk ON syn(key, taxid, rank) WHERE lk=1;"
            "CREATE INDEX auth_key ON auth(key, taxid);"
            "CREATE INDEX merged_old ON merged(old);")
        con.executemany("INSERT INTO meta VALUES (?,?)", [
            ("schema", str(SCHEMA_VERSION)), ("nodes", os.path.abspath(nodes)), ("names", os.path.abspath(names)),
            ("taxa", str(count)), ("built", time.strftime("%Y-%m-%d %H:%M:%S")), ("complete", "1")])
        con.commit()
    except BaseException:
        con.close()
        try:
            tmp.unlink()
        except OSError:
            pass
        raise
    con.close()
    os.replace(str(tmp), str(out))
    return count


# ------------------------------------------------------------------------------------------------ the reader (wizard)

class DbTaxonomy:
    """Read-only view of an index file with the small part of the ``Taxonomy`` API the lookup uses.

    Safe to share between threads (one connection, one lock); every query is an indexed lookup.
    """

    def __init__(self, path: Path) -> None:
        self.path = str(path)
        self._lock = threading.Lock()
        self._con = sqlite3.connect("file:%s?mode=ro" % path, uri=True, check_same_thread=False)
        self._rank_hint: Dict[str, str] = {}
        try:
            self._con.execute("PRAGMA mmap_size=1073741824")      # read the file through the page cache's mapping
            self._con.execute("PRAGMA cache_size=-65536")
        except sqlite3.Error:
            pass
        self._row = functools.lru_cache(maxsize=200000)(self._row_uncached)

    def close(self) -> None:
        with self._lock:
            self._con.close()

    def _query(self, sql: str, args: Sequence[Any] = ()) -> List[Tuple[Any, ...]]:
        with self._lock:
            return self._con.execute(sql, tuple(args)).fetchall()

    def _row_uncached(self, taxid: str) -> Optional[Tuple[str, str, str]]:
        rows = self._query("SELECT parent, rank, name FROM taxa WHERE taxid=?", (taxid,))
        return rows[0] if rows else None

    def _resolve(self, taxid: str) -> str:
        """Follow merged.dmp as ``Taxonomy._resolve`` does."""
        if self._row(taxid) is not None:
            return taxid
        seen = {taxid}
        cur = taxid
        while self._row(cur) is None:
            nxt = self._query("SELECT new FROM merged WHERE old=? LIMIT 1", (cur,))
            if not nxt or nxt[0][0] in seen:
                break
            seen.add(nxt[0][0])
            cur = nxt[0][0]
        return cur

    def exists(self, taxid: Any) -> bool:
        return taxid is not None and self._row(self._resolve(str(taxid))) is not None

    def name(self, taxid: Any) -> str:
        if taxid is None:
            return "unclassified"
        row = self._row(self._resolve(str(taxid)))
        return row[2] if row else str(taxid)

    def rank(self, taxid: Any) -> str:
        hinted = self._rank_hint.get(str(taxid)) if taxid is not None else None
        if hinted is not None:
            return hinted
        row = self._row(self._resolve(str(taxid))) if taxid is not None else None
        return row[1] if row else "no rank"

    def lineage(self, taxid: Any) -> List[str]:
        """Root first, *taxid* last (like ``Taxonomy.lineage``); empty for an unknown taxid."""
        if taxid is None:
            return []
        cur = self._resolve(str(taxid))
        out: List[str] = []
        seen: Set[str] = set()
        while cur not in seen:
            row = self._row(cur)
            if row is None:
                break
            seen.add(cur)
            out.append(cur)
            if row[0] == cur:
                break
            cur = row[0]
        out.reverse()
        return out

    def knows(self, text: str) -> bool:
        """What ``Taxonomy.name_to_taxid`` finds: a taxid of the taxonomy, a scientific name or synonym (an ambiguous name is
        still known), or a synonym-with-authority that maps to exactly one taxid."""
        key = text.strip().lower()
        if not key:
            return True
        if key.isdigit():
            return self.exists(key)
        if self._query("SELECT 1 FROM sci WHERE key=? LIMIT 1", (key,)) or self._query("SELECT 1 FROM syn WHERE key=? LIMIT 1", (key,)):
            return True
        return len(self._query("SELECT DISTINCT taxid FROM auth WHERE key=? LIMIT 2", (key,))) == 1

    def scientific_ids(self, name_lower: str) -> List[str]:
        """Taxids of the lookup-rank taxa whose scientific name (lower case) is *name_lower*."""
        rows = self._query("SELECT taxid FROM sci WHERE key=? AND lk=1 ORDER BY taxid", (name_lower,))
        return [r[0] for r in rows]

    def prefix_entries(self, key: str, budget: int) -> List[Tuple[str, str, str]]:
        """(key, taxid, via) of the lookup-rank names that start with *key*, in key order; scientific before synonyms inside
        one key, at most *budget* of each kind (enough for the first *budget* of both together). Reads only the partial
        indexes ``sci_lk`` and ``syn_lk``, so a one-letter prefix costs a few milliseconds."""
        out: List[Tuple[str, str, str]] = []
        for table, via in (("sci", "scientific"), ("syn", "common name")):
            rows = self._query("SELECT key, taxid, rank FROM %s WHERE key>=? AND key<? AND lk=1 ORDER BY key, taxid LIMIT ?" % table,
                               (key, key + _PREFIX_END, budget))
            for _k, tid, rank in rows:
                self._rank_hint[tid] = rank                      # the ranks of the candidates need no further lookups
            out += [(k, tid, via) for k, tid, _rank in rows]
        out.sort(key=lambda e: (e[0], 0 if e[2] == "scientific" else 1, e[1]))
        return out


def open_index(nodes: str, names: str, *, cache: Optional[Path] = None) -> DbTaxonomy:
    """The index of the taxonomy files (built in a subprocess when the cache has none). Raises ``RuntimeError``."""
    return DbTaxonomy(ensure_db(nodes, names, cache=cache))


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) == 4 and args[0] == "build":
        count = build(args[1], args[2], args[3])
        print("indexed %d taxa into %s" % (count, args[3]))
        return 0
    sys.stderr.write("usage: python -m fillet.wizard.taxindex build NODES NAMES OUT\n")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
