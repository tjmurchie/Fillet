"""Lazy sidecar alignment index (``<file>.fillet.alnidx``).

One compact SQLite row per indexed (read, hit): enough to draw boxes, depth and
mismatch ticks and to window with SQL, without parsing payload JSON.  Per read
we index the best hit, the top ``max_hits`` hits by bitscore and every hit whose
taxid equals the read's assigned taxid.  Full payloads (letters, other hits) are
fetched on demand by ``read_assignment`` rowid (column ``rid``).

The build is resumable (progress is committed per chunk with the last source
rowid) and cancellable (a ``threading.Event`` checked between chunks).  A
signature of the source file (size, mtime, max rowid) invalidates a stale index.

Row cost is about 45-60 B (integers + 3 B per mismatch event) plus the index.
"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import threading
from pathlib import Path
from typing import Callable, Iterable, Optional

from .alignment import decode_hit, hit_strand, pack_events

SCHEMA_VERSION = "1"

_DDL = """
CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS acc(id INTEGER PRIMARY KEY, name TEXT UNIQUE, slen INTEGER);
CREATE TABLE IF NOT EXISTS samp(id INTEGER PRIMARY KEY, name TEXT UNIQUE);
CREATE TABLE IF NOT EXISTS aln(
  id INTEGER PRIMARY KEY,
  rid INTEGER NOT NULL,      -- read_assignment rowid
  hidx INTEGER NOT NULL,     -- index into payload hits list
  htaxid INTEGER,            -- taxid of the hit's subject
  ataxid INTEGER,            -- read's assigned taxid
  acc INTEGER NOT NULL,
  sstart INTEGER NOT NULL,
  send INTEGER NOT NULL,
  strand INTEGER NOT NULL,   -- +1 / -1 / 0 unknown
  rlen INTEGER,
  qs INTEGER, qe INTEGER,
  nmm INTEGER, ngap INTEGER,
  pident REAL, bits REAL, post REAL,
  best INTEGER NOT NULL,
  samp INTEGER,
  mm BLOB
);
-- W56 coverage manifest of a PARTIAL (lazy, per-taxon) index.  One row per read-assigned taxid that has been
-- (or is being) indexed.  A read (rid, ataxid) is indexed iff cov has ataxid and rid <= last_rid; done=1 means
-- every read assigned to that taxid is indexed.  A sidecar with meta complete=1 covers everything.
CREATE TABLE IF NOT EXISTS cov(
  ataxid INTEGER PRIMARY KEY,
  last_rid INTEGER NOT NULL,
  done INTEGER NOT NULL DEFAULT 0,
  n_reads INTEGER NOT NULL DEFAULT 0
);
"""
_INDEX = "CREATE INDEX IF NOT EXISTS idx_aln_win ON aln(htaxid, acc, sstart, send)"


def default_sidecar_path(fillet_path: str | Path) -> Path:
    """Next to the file when its directory is writable, else a user cache dir."""
    p = Path(fillet_path)
    beside = p.with_name(p.name + ".alnidx")
    if beside.exists() or os.access(p.parent, os.W_OK):
        return beside
    h = hashlib.sha1(str(p.resolve()).encode()).hexdigest()[:16]
    base = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "fillet" / "alnidx"
    return base / f"{p.name}.{h}.alnidx"


def source_signature(fillet_path: str | Path, max_rowid: int) -> str:
    st = os.stat(fillet_path)
    return f"{st.st_size}:{st.st_mtime_ns}:{max_rowid}"


def _int_or_none(x) -> Optional[int]:
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def _select_hits(hits: list, assigned: Optional[int], max_hits: int) -> list[int]:
    keep: list[int] = []
    if hits:
        keep.append(0)
    ranked = sorted(range(len(hits)), key=lambda i: -(hits[i].get("bitscore") or 0))
    for i in ranked:
        if len(keep) >= max_hits:
            break
        if i not in keep:
            keep.append(i)
    if assigned is not None:
        for i, h in enumerate(hits):
            if i not in keep and _int_or_none(h.get("taxid")) == assigned:
                keep.append(i)
    return sorted(keep)


def rows_for_payload(rid: int, payload: dict, assigned: Optional[int], samp: int,
                     acc_id: Callable[[str, Optional[int]], int], max_hits: int = 4) -> list[tuple]:
    hits = payload.get("hits") or []
    out: list[tuple] = []
    best_bits = payload.get("best_bitscore")
    for i in _select_hits(hits, assigned, max_hits):
        h = hits[i]
        if h.get("sstart") is None or h.get("send") is None or not h.get("subject_id"):
            continue
        st = hit_strand(h)
        ar = decode_hit(h, st)
        if ar is None:
            start, end = (int(h["sstart"]), int(h["send"]))
            start, end = min(start, end), max(start, end)
            mm = b""
            nmm = h.get("mismatch") or 0
            ngap = 0
        else:
            start, end = ar.start, ar.end
            mm = pack_events(ar.events, start)
            nmm, ngap = ar.n_mismatch, ar.n_gap
        acc = str(h["subject_id"]).split("|")[0]
        out.append((
            rid, i, _int_or_none(h.get("taxid")), assigned,
            acc_id(acc, _int_or_none(h.get("slen"))),
            start, end, st, _int_or_none(payload.get("read_len")) or h.get("qlen"),
            h.get("qstart"), h.get("qend"), nmm, ngap,
            h.get("pident"), h.get("bitscore"), payload.get("posterior"),
            1 if (i == 0) else 0, samp, mm,
        ))
    return out


class SidecarBuilder:
    """Build/resume the index from a source connection (read-only use)."""

    def __init__(self, src_con: sqlite3.Connection, src_lock: threading.Lock, fillet_path: str | Path,
                 sidecar_path: str | Path, *, chunk: int = 2000, max_hits: int = 4):
        self.src = src_con
        self.src_lock = src_lock
        self.fillet_path = str(fillet_path)
        self.path = Path(sidecar_path)
        self.chunk = chunk
        self.max_hits = max_hits

    def _source_max_rowid(self) -> int:
        with self.src_lock:
            r = self.src.execute("SELECT max(rowid) FROM read_assignment").fetchone()
        return int(r[0] or 0)

    # -- shared session helpers (W56) ------------------------------------------------------------
    def _open(self) -> tuple[sqlite3.Connection, dict, int]:
        """Open the sidecar, creating/resetting it when the signature/schema/max_hits changed."""
        max_rowid = self._source_max_rowid()
        sig = source_signature(self.fillet_path, max_rowid)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(str(self.path), timeout=60)
        con.executescript(_DDL)
        meta = dict(con.execute("SELECT key,value FROM meta").fetchall())
        if meta.get("signature") != sig or meta.get("schema") != SCHEMA_VERSION \
                or meta.get("max_hits") != str(self.max_hits):
            if meta:
                con.executescript("DROP TABLE aln; DROP TABLE acc; DROP TABLE samp; DROP TABLE cov; DELETE FROM meta;")
                con.executescript(_DDL)
            con.executemany("INSERT OR REPLACE INTO meta VALUES(?,?)", [
                ("signature", sig), ("schema", SCHEMA_VERSION), ("max_hits", str(self.max_hits)),
                ("last_rid", "0"), ("complete", "0"), ("max_span", "0"),
            ])
            con.commit()
            meta = dict(con.execute("SELECT key,value FROM meta").fetchall())
        return con, meta, max_rowid

    class _Session:
        """acc/samp caches + batch insert shared by the full and the per-taxon builds."""

        def __init__(self, con: sqlite3.Connection, max_hits: int, max_span: int):
            self.con, self.max_hits, self.max_span = con, max_hits, max_span
            self.acc_cache = {n: i for i, n in con.execute("SELECT id,name FROM acc")}
            self.samp_cache = {n: i for i, n in con.execute("SELECT id,name FROM samp")}
            self.acc_slen: dict[int, int] = {}

        def acc_id(self, name: str, slen: Optional[int]) -> int:
            i = self.acc_cache.get(name)
            if i is None:
                i = self.con.execute("INSERT INTO acc(name, slen) VALUES(?,?)", (name, slen)).lastrowid
                self.acc_cache[name] = i
            if slen and self.acc_slen.get(i) != slen:
                self.acc_slen[i] = slen
            return i

        def add_rows(self, rows: Iterable[tuple]) -> int:
            """rows: (rid, assigned_taxid, sample_id, payload_json).  Returns index rows inserted."""
            batch: list[tuple] = []
            for rid, atx, sname, pj in rows:
                assigned = _int_or_none(atx)
                sname = sname or ""
                sid = self.samp_cache.get(sname)
                if sid is None:
                    sid = self.con.execute("INSERT INTO samp(name) VALUES(?)", (sname,)).lastrowid
                    self.samp_cache[sname] = sid
                try:
                    payload = json.loads(pj)
                except (TypeError, ValueError):
                    continue
                batch.extend(rows_for_payload(rid, payload, assigned, sid, self.acc_id, self.max_hits))
            if batch:
                self.con.executemany(
                    "INSERT INTO aln(rid,hidx,htaxid,ataxid,acc,sstart,send,strand,rlen,qs,qe,nmm,ngap,"
                    "pident,bits,post,best,samp,mm) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", batch)
                self.max_span = max(self.max_span, max(b[6] - b[5] + 1 for b in batch))
            return len(batch)

        def flush_meta(self, **extra) -> None:
            for i, sl in self.acc_slen.items():
                self.con.execute("UPDATE acc SET slen=? WHERE id=? AND (slen IS NULL OR slen<?)", (sl, i, sl))
            self.acc_slen.clear()
            self.con.execute("INSERT OR REPLACE INTO meta VALUES('max_span', ?)", (str(self.max_span),))
            for k, v in extra.items():
                self.con.execute("INSERT OR REPLACE INTO meta VALUES(?, ?)", (k, str(v)))

    def _fetch_payload_rows(self, rids: list[int]) -> list[tuple]:
        out: list[tuple] = []
        for i in range(0, len(rids), 900):
            part = rids[i:i + 900]
            ph = ",".join("?" for _ in part)
            with self.src_lock:
                out.extend(self.src.execute(
                    f"SELECT rowid, assigned_taxid, sample_id, payload_json FROM read_assignment "
                    f"WHERE rowid IN ({ph}) ORDER BY rowid", part).fetchall())
        return out

    def has_taxid_index(self) -> bool:
        """True when read_assignment has an index led by assigned_taxid (the lazy per-taxon path needs it)."""
        with self.src_lock:
            for _seq, name, *_rest in self.src.execute("PRAGMA index_list(read_assignment)").fetchall():
                cols = self.src.execute(f"PRAGMA index_info('{name}')").fetchall()
                if cols and cols[0][2] == "assigned_taxid":
                    return True
        return False

    def count_reads(self, taxids: Iterable[int]) -> int:
        """Number of reads assigned to *taxids* (index-only count when the taxid index exists)."""
        ids = [str(int(t)) for t in taxids]
        total = 0
        with self.src_lock:
            for i in range(0, len(ids), 900):
                part = ids[i:i + 900]
                ph = ",".join("?" for _ in part)
                total += self.src.execute(
                    f"SELECT count(*) FROM read_assignment WHERE assigned_taxid IN ({ph})", part).fetchone()[0]
        return int(total)

    def _present_taxids(self, taxids: list[int]) -> list[int]:
        """Subset of *taxids* that can have directly assigned reads, via the (tiny) ``summary`` table when the
        file has one -- avoids one probe per descendant taxid for big clades.  Falls back to all of them."""
        try:
            with self.src_lock:
                have = {_int_or_none(r[0]) for r in self.src.execute("SELECT DISTINCT taxid FROM summary")}
        except sqlite3.DatabaseError:
            return taxids
        if not have:
            return taxids
        return [t for t in taxids if t in have]

    # -- lazy per-taxon (partial) index ----------------------------------------------------------
    def build_taxa(self, taxids: Iterable[int], progress: Optional[Callable[[int, int], None]] = None,
                   cancel: Optional[threading.Event] = None, *, use_taxid_index: Optional[bool] = None) -> bool:
        """Index only the reads assigned to *taxids* (and record them in the ``cov`` manifest).

        Fast path (``assigned_taxid`` index present): one indexed range probe per taxid, in rowid order, so the
        cost is proportional to the node, not the file.  Fallback (no taxid index): a bounded progressive
        rowid-chunk scan that copies only the matching reads' payloads (progress = scanned rowid / max rowid;
        the manifest marks the taxa done only when the scan finishes, partial rows are kept and resumable).
        Returns True when every taxid is covered, False if cancelled.  Idempotent and resumable.
        """
        want = sorted({int(t) for t in taxids})
        con, meta, max_rowid = self._open()
        try:
            if meta.get("complete") == "1" or not want:
                return True
            cur = {r[0]: (r[1], r[2]) for r in con.execute("SELECT ataxid,last_rid,done FROM cov")}
            done = {t for t, (_l, d) in cur.items() if d}
            todo = [t for t in want if t not in done]
            if not todo:
                self._ensure_win_index(con)
                return True
            sess = self._Session(con, self.max_hits, int(meta.get("max_span", 0)))
            present = set(self._present_taxids(todo))
            for t in todo:                      # taxa with no direct reads are covered trivially
                if t not in present:
                    con.execute("INSERT OR REPLACE INTO cov VALUES(?,?,1,0)", (t, 1 << 62))
            con.commit()
            todo = [t for t in todo if t in present]
            fast = self.has_taxid_index() if use_taxid_index is None else use_taxid_index
            total = self.count_reads(todo) if fast and todo else max_rowid
            seen = 0
            if fast:
                for t in todo:
                    last = cur.get(t, (0, 0))[0]
                    n_prev = con.execute("SELECT n_reads FROM cov WHERE ataxid=?", (t,)).fetchone()
                    n_t = int(n_prev[0]) if n_prev else 0
                    while True:
                        if cancel is not None and cancel.is_set():
                            con.commit()
                            return False
                        with self.src_lock:
                            rows = self.src.execute(
                                "SELECT rowid, assigned_taxid, sample_id, payload_json FROM read_assignment "
                                "WHERE assigned_taxid=? AND rowid>? ORDER BY rowid LIMIT ?",
                                (str(t), last, self.chunk)).fetchall()
                        if not rows:
                            break
                        sess.add_rows((r[0], r[1], r[2], r[3]) for r in rows)
                        last = rows[-1][0]
                        n_t += len(rows)
                        seen += len(rows)
                        con.execute("INSERT OR REPLACE INTO cov VALUES(?,?,0,?)", (t, last, n_t))
                        sess.flush_meta()
                        con.commit()
                        if progress is not None:
                            progress(seen, max(total, seen))
                    con.execute("INSERT OR REPLACE INTO cov VALUES(?,?,1,?)", (t, 1 << 62, n_t))
                    con.commit()
            else:
                todo_set = set(todo)
                cursors = {t: cur.get(t, (0, 0))[0] for t in todo}
                n_t = {t: 0 for t in todo}
                pos = min(cursors.values()) if cursors else 0
                scan_chunk = max(self.chunk * 20, 20000)
                while True:
                    if cancel is not None and cancel.is_set():
                        con.commit()
                        return False
                    with self.src_lock:
                        rows = self.src.execute(
                            "SELECT rowid, assigned_taxid FROM read_assignment WHERE rowid>? ORDER BY rowid LIMIT ?",
                            (pos, scan_chunk)).fetchall()
                    if not rows:
                        break
                    hit = []
                    for rid, atx in rows:
                        a = _int_or_none(atx)
                        if a in todo_set and rid > cursors[a]:
                            hit.append(rid)
                    if hit:
                        sess.add_rows(self._fetch_payload_rows(hit))
                        for rid, atx in rows:
                            a = _int_or_none(atx)
                            if a in todo_set and rid > cursors[a]:
                                n_t[a] += 1
                    pos = rows[-1][0]
                    for t in todo:
                        cursors[t] = max(cursors[t], pos)
                        con.execute("INSERT OR REPLACE INTO cov VALUES(?,?,0,?)", (t, cursors[t], n_t[t]))
                    sess.flush_meta()
                    con.commit()
                    if progress is not None:
                        progress(pos, max_rowid)
                for t in todo:
                    con.execute("INSERT OR REPLACE INTO cov VALUES(?,?,1,?)", (t, 1 << 62, n_t[t]))
                con.commit()
            self._ensure_win_index(con)
            return True
        finally:
            con.close()

    @staticmethod
    def _ensure_win_index(con: sqlite3.Connection) -> None:
        con.execute(_INDEX)
        con.commit()

    def build(self, progress: Optional[Callable[[int, int], None]] = None,
              cancel: Optional[threading.Event] = None) -> bool:
        """Run (or resume) the full build, merging with any partial per-taxon index (reads already covered by the
        ``cov`` manifest are skipped).  Returns True when the index is complete."""
        con, meta, max_rowid = self._open()
        try:
            if meta.get("complete") == "1":
                return True
            last = int(meta.get("last_rid", 0))
            sess = self._Session(con, self.max_hits, int(meta.get("max_span", 0)))
            covered = {r[0]: r[1] for r in con.execute("SELECT ataxid,last_rid FROM cov")}
            # Bulk-insert speed: maintain the window index only once, at the end -- unless a partial (per-taxon)
            # index exists, in which case a viewer is probably using it right now and needs the index.
            if not covered:
                con.execute("DROP INDEX IF EXISTS idx_aln_win")
                con.commit()

            while True:
                if cancel is not None and cancel.is_set():
                    con.commit()
                    return False
                if not covered:
                    # no partial index to merge: the original single-query path (one pass, payload inline)
                    with self.src_lock:
                        rows = self.src.execute(
                            "SELECT rowid, assigned_taxid, sample_id, payload_json FROM read_assignment "
                            "WHERE rowid>? ORDER BY rowid LIMIT ?", (last, self.chunk)).fetchall()
                    if not rows:
                        break
                    last = rows[-1][0]
                    sess.add_rows((r[0], r[1], r[2], r[3]) for r in rows)
                else:
                    with self.src_lock:
                        rows = self.src.execute(
                            "SELECT rowid, assigned_taxid FROM read_assignment "
                            "WHERE rowid>? ORDER BY rowid LIMIT ?", (last, self.chunk)).fetchall()
                    if not rows:
                        break
                    last = rows[-1][0]
                    need = [rid for rid, atx in rows
                            if not (covered.get(_int_or_none(atx)) is not None and rid <= covered[_int_or_none(atx)])]
                    if need:
                        sess.add_rows(self._fetch_payload_rows(need))
                sess.flush_meta(last_rid=last)
                con.commit()
                if progress is not None:
                    progress(last, max_rowid)
            con.execute(_INDEX)
            con.execute("INSERT OR REPLACE INTO meta VALUES('complete', '1')")
            con.commit()
            return True
        finally:
            con.close()


def covered_taxa(path: str | Path) -> dict:
    """{'complete': bool, 'done': set[int], 'n_reads': int} -- the coverage manifest, read-only."""
    p = Path(path)
    if not p.exists():
        return {"complete": False, "done": set(), "n_reads": 0}
    con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
    try:
        try:
            meta = dict(con.execute("SELECT key,value FROM meta").fetchall())
            rows = con.execute("SELECT ataxid, n_reads FROM cov WHERE done=1").fetchall()
        except sqlite3.DatabaseError:
            return {"complete": False, "done": set(), "n_reads": 0}
        return {"complete": meta.get("complete") == "1", "done": {r[0] for r in rows},
                "n_reads": int(sum(r[1] for r in rows))}
    finally:
        con.close()


def open_sidecar(path: str | Path) -> sqlite3.Connection:
    con = sqlite3.connect(str(path), check_same_thread=False)
    con.execute("PRAGMA cache_size=-65536")
    return con


def sidecar_state(path: str | Path) -> dict:
    """{'exists', 'complete', 'last_rid', 'rows'} without modifying the file."""
    p = Path(path)
    if not p.exists():
        return {"exists": False, "complete": False, "last_rid": 0, "rows": 0}
    con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
    try:
        try:
            meta = dict(con.execute("SELECT key,value FROM meta").fetchall())
            rows = con.execute("SELECT count(*) FROM aln").fetchone()[0]
        except sqlite3.DatabaseError:
            return {"exists": True, "complete": False, "last_rid": 0, "rows": 0}
        return {"exists": True, "complete": meta.get("complete") == "1",
                "last_rid": int(meta.get("last_rid", 0)), "rows": rows}
    finally:
        con.close()
