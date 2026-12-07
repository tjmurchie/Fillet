"""Precomputed GUI caches stored with a .fillet file (W59).

Why
---
Some GUI panels need numbers that live only inside the per-read ``payload_json`` of a
.fillet (reference coordinates for the Assembly tab, later coverage/damage).  On a 10 GB
file that is an O(file) scan (minutes).  A *GUI cache* is a small, derived, output-only
table computed once -- at classify/export time from the in-memory hits, or afterwards by
``fillet add-gui-cache`` -- and read instantly by the panel.

Storage decision (documented, W59)
----------------------------------
* classify/export: the tables are written INTO the .fillet in the same transaction that
  writes it (``write_viewer_sqlite``; config ``[export] gui_cache_assembly``).
* existing files: ``fillet add-gui-cache`` writes a SIDECAR SQLite file ``<file>.guicache``
  next to the original (never rewrites a multi-GB original).  Readers ATTACH it read-only.
  ``--inplace`` (raw-SQLite files only) copies the same tables into the .fillet instead.
* A sidecar records a fingerprint of the file it was built from (max read rowid, number of
  summary rows, ``created_at``); a mismatching sidecar is ignored (stale) and the panel falls
  back to the lazy path.  An in-file table is always valid.
* A cache built with ``--limit-reads`` is marked ``complete=0`` and is never used by readers.

Tables
------
``gui_cache_meta(key, value)``  -- registry: ``schema_version``, ``builder_version``,
``created``, ``tables`` (JSON list of cache names present) and one ``cache:<name>`` JSON row
per cache (complete flag, parameters, source fingerprint, row count, seconds).
``assembly_candidates``         -- per (sample, taxon, reference accession); see DDL below.
``gui_topn_reads``              -- per (sample, taxon) top-500 read rowids (Alignment tab).
``gui_damage_taxon``            -- W63: per (sample, taxon) additive C->T / G->A counts, positions 1-25, + fragment lengths.
``gui_cov_ref``/``gui_cov_taxon`` -- W63: per (sample, taxon, accession) depth bins + packed intervals; per taxon read totals.
Damage/coverage numbers are additive over reads, so a node = a SUM over its own and descendant taxa (exact, all reads).

Nothing here is read by classification: the tables are display-only.
"""
from __future__ import annotations

import json
import os
import sqlite3
import threading
import time
from array import array
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Tuple

CACHE_SCHEMA_VERSION = 1
BUILDER_VERSION = "w63.1"
SIDECAR_SUFFIX = ".guicache"
MIN_COV_READS = 10          # same gate as assembly_readiness.MIN_COV_READS
MAX_ACC_PER_TAXON = 10      # accession rows kept per (sample, taxon); the primary is always kept

ASSEMBLY_TABLE = "assembly_candidates"
TOPN_TABLE = "gui_topn_reads"
TOPN_DEPTH = 500            # per (sample, taxon) rows kept: the Alignment tab's default cap
META_TABLE = "gui_cache_meta"
# per-cache on-disk format: a reader ignores (falls back to the live path) a cache whose format is newer
CACHE_FORMATS = {"assembly": 1, "topn": 1, "damage": 1, "coverage": 1, "annotations": 1}

# W63 (P1): per sample x taxon damage counts and per sample x taxon x reference coverage tables
DAMAGE_TABLE = "gui_damage_taxon"
COV_REF_TABLE = "gui_cov_ref"
COV_TAXON_TABLE = "gui_cov_taxon"
DMG_N_POS = 25              # terminal positions kept per end (the Damage panel's _N_POS)
DMG_FLD_MIN = 25            # fragment-length histogram range (the Damage panel's _FLD_MIN_LEN/_FLD_MAX_LEN)
DMG_FLD_MAX = 90
COV_SCORE_BINS = 1000       # depth bins of the coverage score (Coverage panel's _coverage_score)
COV_MAX_RECTS = 2000        # per-read rectangles drawn from a cached view (the panel's default read cap)
PAYLOAD_CACHES = ("assembly", "damage", "coverage")   # caches fed by ONE shared sequential payload pass

_META_DDL = f"CREATE TABLE IF NOT EXISTS {{s}}{META_TABLE}(key TEXT PRIMARY KEY, value TEXT NOT NULL)"

# W65 annotations cache (built by annotations_fetch from cached GenBank records; not payload-fed)
ANNOT_TABLE = "gui_annotations"
ANNOT_REC_TABLE = "gui_annotation_records"
_ANNOT_DDL = (
    f"CREATE TABLE {{s}}{ANNOT_TABLE}(accession TEXT NOT NULL, version INTEGER NOT NULL, feature_type TEXT NOT NULL, "
    "start INTEGER, end INTEGER, strand INTEGER, name TEXT, product TEXT, gene TEXT, locus_tag TEXT, note TEXT, "
    "segments TEXT)")
_ANNOT_REC_DDL = (
    f"CREATE TABLE {{s}}{ANNOT_REC_TABLE}(accession TEXT NOT NULL, version INTEGER NOT NULL, organism TEXT, "
    "length_bp INTEGER, topology TEXT, status TEXT, n_features INTEGER, PRIMARY KEY(accession, version)) WITHOUT ROWID")
_ANNOT_INDEXES = (f"CREATE INDEX {{s}}idx_gann_acc ON {ANNOT_TABLE}(accession, version, start)",)
_ANNOT_COLS = ("accession", "version", "feature_type", "start", "end", "strand", "name", "product", "gene",
               "locus_tag", "note", "segments")
_ANNOT_REC_COLS = ("accession", "version", "organism", "length_bp", "topology", "status", "n_features")
_ASSEMBLY_DDL = (
    f"CREATE TABLE {{s}}{ASSEMBLY_TABLE}("
    " sample_id TEXT NOT NULL, taxid TEXT NOT NULL, accession TEXT NOT NULL,"
    " is_primary INTEGER NOT NULL,"            # 1 = the taxon's primary reference (most reads; ties: smallest accession)
    " n_reads INTEGER NOT NULL,"               # reads assigned to the taxon whose best hit is this accession
    " n_direct INTEGER NOT NULL,"              # all reads directly assigned to the taxon in the sample (taxon-level)
    " n_cov_reads INTEGER NOT NULL,"           # of n_reads: those with usable coordinates (used for coverage)
    " ref_len INTEGER,"                        # max best_slen over those reads (NULL = no coordinates)
    " bases_ge1x INTEGER, bases_ge3x INTEGER,"
    " breadth_1x REAL, breadth_3x REAL,"       # bases / ref_len (identical floats to the live computation)
    " mean_depth REAL,"                        # aligned bases / ref_len
    " longest_gap INTEGER,"                    # longest run of zero-depth bases
    " grade TEXT NOT NULL,"                    # A/B/C/D, or '?' (no coordinates or n_direct < 10)
    " competitive INTEGER NOT NULL DEFAULT 0,"  # taxon is in a competitive-mapping genus group (panel default view)
    " genus_taxid TEXT,"
    " direct_conflicted_fraction REAL,"
    " PRIMARY KEY(sample_id, taxid, accession)) WITHOUT ROWID"
)
_ASSEMBLY_INDEXES = (
    "CREATE INDEX {s}idx_asmc_sample_primary ON " + ASSEMBLY_TABLE + "(sample_id, is_primary, grade)",
    "CREATE INDEX {s}idx_asmc_taxon ON " + ASSEMBLY_TABLE + "(taxid, sample_id)",
    "CREATE INDEX {s}idx_asmc_grade ON " + ASSEMBLY_TABLE + "(grade, sample_id, n_direct DESC)",
)
_ASSEMBLY_COLS = ("sample_id", "taxid", "accession", "is_primary", "n_reads", "n_direct", "n_cov_reads",
                  "ref_len", "bases_ge1x", "bases_ge3x", "breadth_1x", "breadth_3x", "mean_depth",
                  "longest_gap", "grade", "competitive", "genus_taxid", "direct_conflicted_fraction")


class BuildCancelled(Exception):
    """Raised when a cancel event stops a cache build."""


# ── coverage maths (numpy) ────────────────────────────────────────────────────────────

def sweep_stats(lo, hi, slen: int) -> Optional[Dict[str, Any]]:
    """Exact per-base depth statistics of 1-based inclusive intervals clipped to [1, slen].

    Returns bases_ge1x / bases_ge3x / aligned / longest_gap / n, or None when unusable.
    ``bases / slen`` equals coarse_coverage._sweep_cumulative's fractions exactly."""
    import numpy as np
    if slen is None or slen <= 0 or len(lo) == 0:
        return None
    lo = np.maximum(np.asarray(lo, dtype=np.int64), 1)
    hi = np.minimum(np.asarray(hi, dtype=np.int64), int(slen))
    keep = hi >= lo
    if not keep.any():
        return None
    lo, hi = lo[keep], hi[keep]
    n = int(lo.size)
    pos = np.concatenate([lo, hi + 1])
    delta = np.concatenate([np.ones(n, dtype=np.int64), -np.ones(n, dtype=np.int64)])
    order = np.argsort(pos, kind="stable")
    pos, delta = pos[order], delta[order]
    upos, idx = np.unique(pos, return_index=True)
    depth = np.cumsum(np.add.reduceat(delta, idx))
    seg = np.diff(upos)
    d = depth[:-1]
    b1 = int(seg[d >= 1].sum()) if seg.size else 0
    b3 = int(seg[d >= 3].sum()) if seg.size else 0
    gaps = [int(upos[0]) - 1, int(slen) + 1 - int(upos[-1])]
    if seg.size:
        zero = seg[d == 0]
        if zero.size:
            gaps.append(int(zero.max()))
    return {"bases_ge1x": b1, "bases_ge3x": b3, "aligned": int((hi - lo + 1).sum()),
            "longest_gap": max(0, max(gaps)), "n": n}


def pick_primary(counts: Dict[str, int]) -> Optional[str]:
    """Most frequent accession; ties broken by the smallest accession string (deterministic)."""
    if not counts:
        return None
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


# ── accumulation (one pass over reads) ────────────────────────────────────────────────

class AssemblyAccumulator:
    """Per (sample, taxon, accession) read counts and intervals.  Mergeable (threads)."""

    def __init__(self) -> None:
        self.direct: Dict[Tuple[str, str], int] = {}
        self.acc_n: Dict[Tuple[str, str], Dict[str, int]] = {}
        self.iv: Dict[Tuple[str, str, str], List[Any]] = {}   # key -> [array lo, array hi, slen]
        self.n_seen = 0

    def add(self, sample: str, taxid: str, acc: Optional[str], s0, s1, slen) -> None:
        self.n_seen += 1
        k = (sample, taxid)
        self.direct[k] = self.direct.get(k, 0) + 1
        if not acc:
            return
        d = self.acc_n.setdefault(k, {})
        d[acc] = d.get(acc, 0) + 1
        if s0 is None or s1 is None or not slen:
            return
        try:
            a, b, sl = int(s0), int(s1), int(slen)
        except (TypeError, ValueError):
            return
        e = self.iv.get((sample, taxid, acc))
        if e is None:
            e = self.iv[(sample, taxid, acc)] = [array("q"), array("q"), 0]
        e[0].append(min(a, b))
        e[1].append(max(a, b))
        if sl > e[2]:
            e[2] = sl

    def merge(self, other: "AssemblyAccumulator") -> None:
        self.n_seen += other.n_seen
        for k, v in other.direct.items():
            self.direct[k] = self.direct.get(k, 0) + v
        for k, d in other.acc_n.items():
            mine = self.acc_n.setdefault(k, {})
            for a, n in d.items():
                mine[a] = mine.get(a, 0) + n
        for k, e in other.iv.items():
            m = self.iv.get(k)
            if m is None:
                self.iv[k] = e
            else:
                m[0].extend(e[0])
                m[1].extend(e[1])
                if e[2] > m[2]:
                    m[2] = e[2]


def assembly_rows(acc: AssemblyAccumulator, max_acc: int = MAX_ACC_PER_TAXON) -> List[Dict[str, Any]]:
    """Rows (dicts keyed by _ASSEMBLY_COLS; competitive/genus/conflict filled in later)."""
    from .coarse_coverage import assembly_tier
    out: List[Dict[str, Any]] = []
    for (sample, taxid), counts in acc.acc_n.items():
        ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:max(1, max_acc)]
        n_direct = acc.direct.get((sample, taxid), 0)
        for rank, (accession, n_reads) in enumerate(ranked):
            e = acc.iv.get((sample, taxid, accession))
            st = sweep_stats(e[0], e[1], e[2]) if e else None
            row: Dict[str, Any] = {
                "sample_id": sample, "taxid": taxid, "accession": accession,
                "is_primary": 1 if rank == 0 else 0, "n_reads": n_reads, "n_direct": n_direct,
                "n_cov_reads": st["n"] if st else 0, "ref_len": e[2] if (e and st) else None,
                "bases_ge1x": st["bases_ge1x"] if st else None,
                "bases_ge3x": st["bases_ge3x"] if st else None,
                "breadth_1x": (st["bases_ge1x"] / e[2]) if st else None,
                "breadth_3x": (st["bases_ge3x"] / e[2]) if st else None,
                "mean_depth": (st["aligned"] / e[2]) if st else None,
                "longest_gap": st["longest_gap"] if st else None,
                "grade": "?", "competitive": 0, "genus_taxid": None,
                "direct_conflicted_fraction": None,
            }
            if st and n_direct >= MIN_COV_READS:
                row["grade"] = assembly_tier(row["breadth_1x"], row["breadth_3x"])
            out.append(row)
    return out


def _annotate_competitive(con: sqlite3.Connection, rows: List[Dict[str, Any]]) -> None:
    """Fill competitive / genus_taxid / direct_conflicted_fraction using the SAME code the panel
    runs (assembly_readiness._candidates_for_sample on the full species-level list)."""
    from . import assembly_readiness as ar
    saved_factory = con.row_factory
    con.row_factory = sqlite3.Row
    try:
        _annotate_competitive_impl(con, rows, ar)
    finally:
        con.row_factory = saved_factory


def _annotate_competitive_impl(con: sqlite3.Connection, rows: List[Dict[str, Any]], ar: Any) -> None:
    ref_mode = ar._get_ref_mode(con)
    taxon_map = ar._load_taxon_map(con)
    thr = ar._merge_thresholds(None)
    by_sample: Dict[str, Dict[str, Dict[str, Any]]] = {}
    for r in rows:
        if r["is_primary"]:
            by_sample.setdefault(r["sample_id"], {})[r["taxid"]] = r
    for sample, prim in by_sample.items():
        parsed = [(r["taxid"], json.loads(r["metrics_json"])) for r in
                  con.execute("SELECT taxid, metrics_json FROM summary WHERE sample_id=?", (sample,))]
        primary_accs = {t: r["accession"] for t, r in prim.items()}
        primary_covs = ar._covs_from_cache_rows(prim, parsed)
        cands = ar._candidates_for_sample(
            sample, parsed, taxon_map, ref_mode, thr, {}, primary_accs, primary_covs,
            species_only=True, min_tier="D")
        flagged = {c.taxon_id: (c.competitive_group.genus_taxid if c.competitive_group else None)
                   for c in cands if c.competitive_flag}
        conflict = {c.taxon_id: c.direct_conflicted_fraction for c in cands}
        for r in rows:
            if r["sample_id"] != sample:
                continue
            r["competitive"] = 1 if r["taxid"] in flagged else 0
            r["genus_taxid"] = flagged.get(r["taxid"])
            r["direct_conflicted_fraction"] = conflict.get(r["taxid"])


# ── writing ───────────────────────────────────────────────────────────────────────────

def _prefix(schema: str) -> str:
    return "" if schema in ("", "main") else f"{schema}."


def write_assembly_tables(con: sqlite3.Connection, rows: List[Dict[str, Any]], *, schema: str = "main",
                          source: Optional[Dict[str, Any]] = None, params: Optional[Dict[str, Any]] = None,
                          complete: bool = True, partial_limit: Optional[int] = None,
                          seconds: float = 0.0) -> None:
    """Create (replacing) assembly_candidates + register it in gui_cache_meta.  The caller owns the
    transaction (commit/rollback); this never touches any other table."""
    s = _prefix(schema)
    con.execute(f"DROP TABLE IF EXISTS {s}{ASSEMBLY_TABLE}")
    con.execute(_ASSEMBLY_DDL.format(s=s))
    con.executemany(
        f"INSERT INTO {s}{ASSEMBLY_TABLE}({','.join(_ASSEMBLY_COLS)}) VALUES({','.join('?' * len(_ASSEMBLY_COLS))})",
        [tuple(r[c] for c in _ASSEMBLY_COLS) for r in rows])
    for ddl in _ASSEMBLY_INDEXES:
        con.execute(ddl.format(s=s))
    register_cache(con, "assembly", schema=schema, source=source, complete=complete, n_rows=len(rows),
                   params=dict(params or {"min_cov_reads": MIN_COV_READS, "max_acc_per_taxon": MAX_ACC_PER_TAXON},
                               partial_limit=partial_limit),
                   seconds=seconds)


def register_cache(con: sqlite3.Connection, name: str, *, schema: str = "main",
                   source: Optional[Dict[str, Any]] = None, complete: bool = True, n_rows: int = 0,
                   params: Optional[Dict[str, Any]] = None, seconds: float = 0.0) -> None:
    """Record a cache in gui_cache_meta (the registry future caches also use)."""
    s = _prefix(schema)
    con.execute(_META_DDL.format(s=s))
    now = time.strftime("%Y-%m-%d %H:%M:%S")
    info = {"complete": 1 if complete else 0, "rows": int(n_rows), "params": params or {},
            "source": source or {}, "created": now, "seconds": round(float(seconds), 3),
            "builder_version": BUILDER_VERSION, "format": CACHE_FORMATS.get(name, 1)}
    con.execute(f"INSERT OR REPLACE INTO {s}{META_TABLE}(key,value) VALUES(?,?)",
                (f"cache:{name}", json.dumps(info, sort_keys=True)))
    names = sorted({k[6:] for (k,) in con.execute(f"SELECT key FROM {s}{META_TABLE} WHERE key LIKE 'cache:%'")})
    for k, v in (("schema_version", str(CACHE_SCHEMA_VERSION)), ("builder_version", BUILDER_VERSION),
                 ("created", now), ("tables", json.dumps(names))):
        con.execute(f"INSERT OR REPLACE INTO {s}{META_TABLE}(key,value) VALUES(?,?)", (k, v))


def fingerprint(con: sqlite3.Connection) -> Dict[str, Any]:
    """Cheap identity of the source file: max read rowid, summary rows, created_at (survives copies)."""
    def one(sql: str) -> Any:
        try:
            r = con.execute(sql).fetchone()
            return r[0] if r else None
        except sqlite3.Error:
            return None
    return {"max_rowid": one("SELECT max(rowid) FROM read_assignment"),
            "n_summary": one("SELECT count(*) FROM summary"),
            "created_at": one("SELECT value FROM meta WHERE key='created_at'"),
            "schema_version": one("SELECT value FROM meta WHERE key='schema_version'")}


def build_assembly_from_assignments(con: sqlite3.Connection, assignments: Iterable[Any], *,
                                    max_acc: int = MAX_ACC_PER_TAXON) -> int:
    """Classify-time hook: build and write the table from in-memory ReadAssignments (no payload
    re-decode).  Runs inside the caller's transaction.  Returns the row count."""
    t0 = time.time()
    acc = AssemblyAccumulator()
    for a in assignments:
        t = a.assigned_taxid
        if not t or t == "0":
            continue
        acc.add(str(a.sample_id), str(t), getattr(a, "best_subject_id", None) or "",
                getattr(a, "best_sstart", None), getattr(a, "best_send", None), getattr(a, "best_slen", None))
    rows = assembly_rows(acc, max_acc)
    _annotate_competitive(con, rows)
    write_assembly_tables(con, rows, source=fingerprint(con), seconds=time.time() - t0)
    return len(rows)


# ── topn: per (sample, taxon) top-N read rowids for the Alignment tab (W59/W58 P0) ────────

_TOPN_DDL = (
    f"CREATE TABLE {{s}}{TOPN_TABLE}("
    " sample_id TEXT NOT NULL, taxid TEXT NOT NULL, rk INTEGER NOT NULL,"     # rk 1..TOPN_DEPTH
    " read_rowid INTEGER NOT NULL,"                                         # read_assignment rowid
    " posterior REAL,"                                                       # NULL = not a number
    " PRIMARY KEY(sample_id, taxid, rk)) WITHOUT ROWID"
)
_TOPN_COLS = ("sample_id", "taxid", "rk", "read_rowid", "posterior")


class TopnAccumulator:
    """Top-``depth`` reads per (sample, taxon).  Rank key = (posterior DESC, read rowid ASC), i.e. exactly
    the order of ``idx_read_taxid_post(assigned_taxid, posterior DESC)`` (rowid is the implicit last index
    column).  Posterior ties are therefore broken by file order; the live query breaks them by read length --
    only membership at a tie boundary can differ, and the Alignment panel re-sorts the fetched rows with the
    live key (posterior, read_len) so the displayed order is the same."""

    def __init__(self, depth: int = TOPN_DEPTH) -> None:
        self.depth = depth
        self.heaps: Dict[Tuple[str, str], List[Tuple[float, int, Optional[float]]]] = {}

    @staticmethod
    def _key(posterior: Any) -> float:
        try:
            p = float(posterior)
        except (TypeError, ValueError):
            return -1e300
        return -1e300 if p != p else p

    def add(self, sample: str, taxid: str, rowid: int, posterior: Any) -> None:
        import heapq
        h = self.heaps.setdefault((sample, taxid), [])
        item = (self._key(posterior), -int(rowid), None if posterior is None or posterior != posterior else float(posterior))
        if len(h) < self.depth:
            heapq.heappush(h, item)
        elif item > h[0]:
            heapq.heapreplace(h, item)

    def rows(self) -> List[Dict[str, Any]]:
        out: List[Dict[str, Any]] = []
        for (sample, taxid), h in self.heaps.items():
            for rk, (_k, nrow, post) in enumerate(sorted(h, reverse=True), start=1):
                out.append({"sample_id": sample, "taxid": taxid, "rk": rk, "read_rowid": -nrow, "posterior": post})
        return out


def write_topn_tables(con: sqlite3.Connection, rows: List[Dict[str, Any]], *, schema: str = "main",
                      source: Optional[Dict[str, Any]] = None, complete: bool = True,
                      seconds: float = 0.0, params: Optional[Dict[str, Any]] = None) -> None:
    s = _prefix(schema)
    con.execute(f"DROP TABLE IF EXISTS {s}{TOPN_TABLE}")
    con.execute(_TOPN_DDL.format(s=s))
    con.executemany(f"INSERT INTO {s}{TOPN_TABLE}({','.join(_TOPN_COLS)}) VALUES(?,?,?,?,?)",
                    [tuple(r[c] for c in _TOPN_COLS) for r in rows])
    con.execute(f"CREATE INDEX {s}idx_topn_taxid ON {TOPN_TABLE}(taxid, posterior DESC, read_rowid)")
    register_cache(con, "topn", schema=schema, source=source, complete=complete, n_rows=len(rows),
                   params=dict(params or {}, depth=TOPN_DEPTH, tie_break="posterior desc, rowid asc"), seconds=seconds)


def build_topn_from_assignments(con: sqlite3.Connection, assignments: Iterable[Any]) -> int:
    """Classify-time hook.  rowid == 1-based insertion index (the read_assignment table is created empty
    and filled in order by write_viewer_sqlite); verified against the table before anything is written."""
    t0 = time.time()
    acc = TopnAccumulator()
    n = 0
    for i, a in enumerate(assignments, start=1):
        n = i
        t = a.assigned_taxid
        if t and t != "0":
            acc.add(str(a.sample_id), str(t), i, a.posterior)
    mx = con.execute("SELECT max(rowid) FROM read_assignment").fetchone()[0]
    if (mx or 0) != n:
        raise RuntimeError(f"read_assignment rowids do not match insertion order (max rowid {mx}, reads {n})")
    write_topn_tables(con, acc.rows(), source=fingerprint(con), seconds=time.time() - t0)
    return len(acc.heaps)


# ── damage (W63 P1): per sample x taxon additive per-position counts + fragment-length histogram ─────

_DAMAGE_DDL = (
    f"CREATE TABLE {{s}}{DAMAGE_TABLE}("
    " sample_id TEXT NOT NULL, taxid TEXT NOT NULL,"
    " n_reads INTEGER NOT NULL,"       # reads assigned directly to the taxon (the panel's total_reads)
    " n_aln INTEGER NOT NULL,"         # of those: reads that contribute to the per-position counts (compute_damage_pattern n_reads)
    " counts BLOB NOT NULL,"           # 4 x DMG_N_POS little-endian int64: C->T hits, ref-C obs (5' pos 1..N); G->A hits, ref-G obs (3' pos 1..N)
    " fld BLOB NOT NULL,"              # int64 per length DMG_FLD_MIN..DMG_FLD_MAX: reads of that length
    " PRIMARY KEY(sample_id, taxid)) WITHOUT ROWID"
)
_DAMAGE_COLS = ("sample_id", "taxid", "n_reads", "n_aln", "counts", "fld")
_DAMAGE_INDEXES = (f"CREATE INDEX {{s}}idx_gdmg_taxid ON {DAMAGE_TABLE}(taxid, sample_id)",)


def _i8(values) -> bytes:
    import numpy as np
    return np.asarray(list(values), dtype="<i8").tobytes()


def _from_i8(blob: bytes):
    import numpy as np
    return np.frombuffer(blob, dtype="<i8")


def read_length_for_fld(read_len: Any, read_sequence: Any, hits: Iterable[Any]) -> int:
    """The Damage panel's fragment-length rule: read_len, else len(read sequence), else len(first hit's qseq)."""
    rl = int(read_len or 0)
    if rl == 0:
        seq = read_sequence or ""
        if not seq:
            for hit in (hits or []):
                seq = hit.get("qseq") or ""
                if seq:
                    break
        rl = len(seq)
    return rl


def first_alignment(hits: Iterable[Any]) -> Optional[Tuple[str, str]]:
    """The (qseq, sseq) the Damage panel uses for a read: first hit with both strings (extended columns preferred)."""
    for hit in (hits or []):
        q = hit.get("qseq_ext") or hit.get("qseq") or ""
        s = hit.get("sseq_ext") or hit.get("sseq") or ""
        if q and s:
            return q, s
    return None


class DamageAccumulator:
    """Per (sample, taxon) additive damage counts.  Uses ``compute_damage_pattern`` itself (one read at a time) so the
    cached numbers cannot drift from the live Damage panel: a single read's rates are 0.0/1.0 with the observation
    counts as denominators, so hit counts are recovered exactly as ``round(rate * denominator)``."""

    def __init__(self, n_pos: int = DMG_N_POS, fld_min: int = DMG_FLD_MIN, fld_max: int = DMG_FLD_MAX) -> None:
        self.n_pos, self.fld_min, self.fld_max = n_pos, fld_min, fld_max
        self.d: Dict[Tuple[str, str], Dict[str, Any]] = {}

    def _slot(self, sample: str, taxid: str) -> Dict[str, Any]:
        e = self.d.get((sample, taxid))
        if e is None:
            n = self.n_pos
            e = self.d[(sample, taxid)] = {"n": 0, "aln": 0, "ct_c": [0] * n, "ct_d": [0] * n, "ga_c": [0] * n,
                                           "ga_d": [0] * n, "fld": {}}
        return e

    def add(self, sample: str, taxid: str, hits: Any, read_len: Any, read_sequence: Any) -> None:
        from .relic_lca import compute_damage_pattern
        e = self._slot(sample, taxid)
        e["n"] += 1
        al = first_alignment(hits)
        if al is not None:
            pat = compute_damage_pattern([al], n_pos=self.n_pos)
            if pat["n_reads"]:
                e["aln"] += pat["n_reads"]
                for i in range(self.n_pos):
                    dd, gd = pat["ct_5p_n"][i], pat["ga_3p_n"][i]
                    if dd:
                        e["ct_d"][i] += dd
                        e["ct_c"][i] += int(round(pat["ct_5p"][i] * dd))
                    if gd:
                        e["ga_d"][i] += gd
                        e["ga_c"][i] += int(round(pat["ga_3p"][i] * gd))
        rl = read_length_for_fld(read_len, read_sequence, hits)
        if self.fld_min <= rl <= self.fld_max:
            e["fld"][rl] = e["fld"].get(rl, 0) + 1

    def rows(self) -> List[Dict[str, Any]]:
        out = []
        for (sample, taxid), e in sorted(self.d.items()):
            fld = [e["fld"].get(k, 0) for k in range(self.fld_min, self.fld_max + 1)]
            out.append({"sample_id": sample, "taxid": taxid, "n_reads": e["n"], "n_aln": e["aln"],
                        "counts": _i8(e["ct_c"] + e["ct_d"] + e["ga_c"] + e["ga_d"]), "fld": _i8(fld)})
        return out


def write_damage_tables(con: sqlite3.Connection, rows: List[Dict[str, Any]], *, schema: str = "main",
                        source: Optional[Dict[str, Any]] = None, complete: bool = True, seconds: float = 0.0,
                        params: Optional[Dict[str, Any]] = None) -> None:
    s = _prefix(schema)
    con.execute(f"DROP TABLE IF EXISTS {s}{DAMAGE_TABLE}")
    con.execute(_DAMAGE_DDL.format(s=s))
    con.executemany(f"INSERT INTO {s}{DAMAGE_TABLE}({','.join(_DAMAGE_COLS)}) VALUES({','.join('?' * len(_DAMAGE_COLS))})",
                    [tuple(r[c] for c in _DAMAGE_COLS) for r in rows])
    for ddl in _DAMAGE_INDEXES:
        con.execute(ddl.format(s=s))
    register_cache(con, "damage", schema=schema, source=source, complete=complete, n_rows=len(rows),
                   params=dict(params or {}, n_pos=DMG_N_POS, fld_min=DMG_FLD_MIN, fld_max=DMG_FLD_MAX,
                               rule="first hit with qseq/sseq (ext preferred); compute_damage_pattern per read"),
                   seconds=seconds)


def pattern_from_counts(n_total: int, n_aln: int, ct_c, ct_d, ga_c, ga_d, fld: Dict[int, int],
                        n_pos: int = DMG_N_POS) -> Dict[str, Any]:
    """The pattern dict the Damage panel plots, from summed counts (same keys/values as the live worker)."""
    ct_rates = [int(c) / int(d) if int(d) > 0 else 0.0 for c, d in zip(ct_c, ct_d)]
    ga_rates = [int(c) / int(d) if int(d) > 0 else 0.0 for c, d in zip(ga_c, ga_d)]
    pat: Dict[str, Any] = {"ct_5p": ct_rates, "ga_3p": ga_rates, "n_reads": int(n_aln),
                           "ct_5p_n": [int(x) for x in ct_d], "ga_3p_n": [int(x) for x in ga_d],
                           "total_reads": int(n_total)}
    fld = {int(k): int(v) for k, v in fld.items() if int(v) > 0}
    if fld:
        total_l = sum(fld.values())
        pat["fld"] = {k: fld[k] / total_l for k in sorted(fld)}
        pat["fld_mean"] = sum(k * v for k, v in fld.items()) / total_l
        pat["fld_mode"] = max(sorted(fld), key=fld.get)        # ties: shortest length (live: first-seen read order)
    else:
        pat["fld"], pat["fld_mean"], pat["fld_mode"] = {}, 0.0, 0
    return pat


def live_damage_group(reads_list: List[Dict[str, Any]], n_pos: int = DMG_N_POS,
                      fld_min: int = DMG_FLD_MIN, fld_max: int = DMG_FLD_MAX) -> Dict[str, Any]:
    """The Damage panel's LIVE computation for one group of decoded reads (moved verbatim from the panel worker so the
    panel, the cache check and the tests share one definition)."""
    from collections import Counter
    from .relic_lca import compute_damage_pattern
    alignments = []
    for r in reads_list:
        for hit in (r.get("hits") or []):
            q = hit.get("qseq_ext") or hit.get("qseq") or ""
            s = hit.get("sseq_ext") or hit.get("sseq") or ""
            if q and s:
                alignments.append((q, s))
                break
    pat = compute_damage_pattern(alignments, n_pos=n_pos)
    pat["total_reads"] = len(reads_list)
    lengths = []
    for r in reads_list:
        rl = int(r.get("read_len") or 0)
        if rl == 0:
            seq = r.get("read_sequence") or ""
            if not seq:
                for hit in (r.get("hits") or []):
                    seq = hit.get("qseq") or ""
                    if seq:
                        break
            rl = len(seq)
        lengths.append(rl)
    lengths = [l for l in lengths if fld_min <= l <= fld_max]
    if lengths:
        cnt = Counter(lengths)
        total_l = sum(cnt.values())
        pat["fld"] = {k: cnt[k] / total_l for k in sorted(cnt)}
        pat["fld_mean"] = sum(k * v for k, v in cnt.items()) / total_l
        pat["fld_mode"] = max(cnt, key=cnt.get)
    else:
        pat["fld"] = {}
        pat["fld_mean"] = 0.0
        pat["fld_mode"] = 0
    return pat


def cache_info(con: sqlite3.Connection, schema: str, name: str) -> Dict[str, Any]:
    s = _prefix(schema)
    try:
        r = con.execute(f"SELECT value FROM {s}{META_TABLE} WHERE key=?", (f"cache:{name}",)).fetchone()
        return json.loads(r[0]) if r else {}
    except (sqlite3.Error, TypeError, ValueError):
        return {}


def damage_patterns(con: sqlite3.Connection, schema: str, taxids: Iterable[str],
                    samples: Optional[List[str]], n_pos: int = DMG_N_POS, fld_min: int = DMG_FLD_MIN,
                    fld_max: int = DMG_FLD_MAX) -> Optional[List[Tuple[str, Dict[str, Any]]]]:
    """Damage-panel groups [(sample_id | "__ALL__", pattern)] for the union of ``taxids`` (callers pass a node's
    descendants too) from the cache: a SUM of the per-taxon rows (counts are additive over reads, hence over
    descendants).  ``samples`` None = every sample pooled into one "__ALL__" group (the panel's no-filter case), a
    list = one group per selected sample that has reads.  Returns None when the cache parameters do not match what
    the panel asks for (caller uses the live path)."""
    import numpy as np
    p = cache_info(con, schema, "damage").get("params") or {}
    if (p.get("n_pos"), p.get("fld_min"), p.get("fld_max")) != (n_pos, fld_min, fld_max):
        return None
    s = _prefix(schema)
    tl = [str(t) for t in taxids]
    if samples is not None and not samples:
        return []
    nf = fld_max - fld_min + 1
    acc: Dict[str, Dict[str, Any]] = {}
    for i in range(0, len(tl), 500):
        part = tl[i:i + 500]
        sql = (f"SELECT sample_id, n_reads, n_aln, counts, fld FROM {s}{DAMAGE_TABLE} "
               f"WHERE taxid IN ({','.join('?' * len(part))})")
        args: List[Any] = list(part)
        if samples is not None:
            sql += f" AND sample_id IN ({','.join('?' * len(samples))})"
            args += list(samples)
        for sid, n_total, n_aln, counts, fld in con.execute(sql, args):
            key = "__ALL__" if samples is None else str(sid)
            c = np.frombuffer(counts, dtype="<i8")
            f = np.frombuffer(fld, dtype="<i8")
            if c.size != 4 * n_pos or f.size != nf:
                raise ValueError("damage cache row has an unexpected shape")
            g = acc.get(key)
            if g is None:
                g = acc[key] = {"n": 0, "aln": 0, "c": np.zeros(4 * n_pos, dtype=np.int64),
                                "f": np.zeros(nf, dtype=np.int64)}
            g["n"] += int(n_total)
            g["aln"] += int(n_aln)
            g["c"] += c
            g["f"] += f
    out: List[Tuple[str, Dict[str, Any]]] = []
    keys = ["__ALL__"] if samples is None else sorted(k for k in acc if acc[k]["n"] > 0)
    if samples is None and "__ALL__" not in acc:
        # the live panel returns one (possibly empty) group for the unfiltered case
        acc["__ALL__"] = {"n": 0, "aln": 0, "c": np.zeros(4 * n_pos, dtype=np.int64), "f": np.zeros(nf, dtype=np.int64)}
    for k in keys:
        g = acc[k]
        c = g["c"]
        fld = {fld_min + j: int(v) for j, v in enumerate(g["f"]) if v}
        pat = pattern_from_counts(g["n"], g["aln"], c[0:n_pos], c[n_pos:2 * n_pos], c[2 * n_pos:3 * n_pos],
                                  c[3 * n_pos:4 * n_pos], fld, n_pos)
        pat["from_cache"] = True
        out.append((k, pat))
    return out


# ── coverage (W63 P1): per sample x taxon x reference depth histograms + packed intervals ──────────

_COV_REF_DDL = (
    f"CREATE TABLE {{s}}{COV_REF_TABLE}("
    " sample_id TEXT NOT NULL, taxid TEXT NOT NULL, accession TEXT NOT NULL,"
    " name TEXT, slen INTEGER NOT NULL,"
    " n_reads INTEGER NOT NULL,"       # reads of the taxon whose best hit is this accession
    " n_iv INTEGER NOT NULL,"          # of those: reads with both coordinates non-zero (the panel's interval list length)
    " n_valid INTEGER NOT NULL,"       # of those: start < end (the intervals every score/profile uses)
    " depth_z BLOB,"                   # zlib(int32 x min(slen, 1000)): the exact bin depths of the coverage score; NULL = no valid interval
    " iv_z BLOB,"                      # zlib(int32 lo[n_valid] | int32 hi[n_valid] | float32 posterior[n_valid]), arrival (rowid) order
    " PRIMARY KEY(sample_id, taxid, accession)) WITHOUT ROWID"
)
_COV_REF_COLS = ("sample_id", "taxid", "accession", "name", "slen", "n_reads", "n_iv", "n_valid", "depth_z", "iv_z")
_COV_TAXON_DDL = (
    f"CREATE TABLE {{s}}{COV_TAXON_TABLE}("
    " sample_id TEXT NOT NULL, taxid TEXT NOT NULL, n_reads INTEGER NOT NULL,"
    " PRIMARY KEY(sample_id, taxid)) WITHOUT ROWID"
)
_COV_INDEXES = (
    f"CREATE INDEX {{s}}idx_gcov_taxid ON {COV_REF_TABLE}(taxid, sample_id)",
    f"CREATE INDEX {{s}}idx_gcovt_taxid ON {COV_TAXON_TABLE}(taxid, sample_id)",
)


def depth_bins(lo, hi, slen: int):
    """The Coverage panel's ``_coverage_score`` depth array (min(slen, 1000) bins), vectorised: identical IEEE
    arithmetic (int((a / slen) * n_bins), clipped) so the integers are bit-identical to the live loop."""
    import numpy as np
    n_bins = min(int(slen), COV_SCORE_BINS)
    lo = np.asarray(lo, dtype=np.float64)
    hi = np.asarray(hi, dtype=np.float64)
    ba = np.clip(np.trunc((lo / slen) * n_bins).astype(np.int64), 0, n_bins - 1)
    bb = np.clip(np.trunc((hi / slen) * n_bins).astype(np.int64), 0, n_bins - 1)
    d = np.bincount(ba, minlength=n_bins + 1)[:n_bins + 1] - np.bincount(bb + 1, minlength=n_bins + 1)[:n_bins + 1]
    return np.cumsum(d)[:n_bins].astype(np.int64)


class _CovRef:
    __slots__ = ("name", "slen", "n_reads", "n_iv", "lo", "hi", "post")

    def __init__(self, name: str, slen: int) -> None:
        self.name, self.slen, self.n_reads, self.n_iv = name, slen, 0, 0
        self.lo, self.hi, self.post = array("i"), array("i"), array("f")


class CoverageAccumulator:
    """Per (sample, taxon, accession) read intervals in arrival order, plus per (sample, taxon) read totals.  Applies the
    Coverage panel's per-read rules: skip reads without an accession; an interval needs both coordinates non-zero
    (stored as min/max); the reference length and name are those of the first read of the accession."""

    def __init__(self) -> None:
        self.refs: Dict[Tuple[str, str, str], _CovRef] = {}
        self.totals: Dict[Tuple[str, str], int] = {}

    def add(self, sample: str, taxid: str, acc: Any, name: Any, s0: Any, s1: Any, slen: Any, posterior: Any) -> None:
        k = (sample, taxid)
        self.totals[k] = self.totals.get(k, 0) + 1
        if not acc:
            return
        key = (sample, taxid, str(acc))
        ref = self.refs.get(key)
        if ref is None:
            try:
                sl = int(slen or 0)
            except (TypeError, ValueError):
                sl = 0
            ref = self.refs[key] = _CovRef(str(name or acc), sl)
        ref.n_reads += 1
        a, b = s0 or 0, s1 or 0
        if a and b:
            ref.n_iv += 1
            try:
                a, b = int(a), int(b)
                p = float(posterior or 0)
            except (TypeError, ValueError):
                return
            if min(a, b) < max(a, b) and ref.slen != 0:
                ref.lo.append(min(a, b))
                ref.hi.append(max(a, b))
                ref.post.append(p)

    def rows(self) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
        import zlib
        import numpy as np
        refs: List[Dict[str, Any]] = []
        for (sample, taxid, acc), r in sorted(self.refs.items()):
            nv = len(r.lo)
            depth_z = iv_z = None
            if nv and r.slen > 0:
                lo = np.frombuffer(r.lo, dtype=np.int32)
                hi = np.frombuffer(r.hi, dtype=np.int32)
                depth_z = zlib.compress(depth_bins(lo, hi, r.slen).astype("<i4").tobytes(), 1)
                iv_z = zlib.compress(lo.astype("<i4").tobytes() + hi.astype("<i4").tobytes()
                                     + np.frombuffer(r.post, dtype=np.float32).astype("<f4").tobytes(), 3)
            refs.append({"sample_id": sample, "taxid": taxid, "accession": acc, "name": r.name, "slen": r.slen,
                         "n_reads": r.n_reads, "n_iv": r.n_iv, "n_valid": nv if depth_z else 0,
                         "depth_z": depth_z, "iv_z": iv_z})
        taxa = [{"sample_id": s, "taxid": t, "n_reads": n} for (s, t), n in sorted(self.totals.items())]
        return refs, taxa


def write_coverage_tables(con: sqlite3.Connection, rows: Tuple[List[Dict[str, Any]], List[Dict[str, Any]]], *,
                          schema: str = "main", source: Optional[Dict[str, Any]] = None, complete: bool = True,
                          seconds: float = 0.0, params: Optional[Dict[str, Any]] = None) -> None:
    refs, taxa = rows
    s = _prefix(schema)
    for t in (COV_REF_TABLE, COV_TAXON_TABLE):
        con.execute(f"DROP TABLE IF EXISTS {s}{t}")
    con.execute(_COV_REF_DDL.format(s=s))
    con.execute(_COV_TAXON_DDL.format(s=s))
    con.executemany(f"INSERT INTO {s}{COV_REF_TABLE}({','.join(_COV_REF_COLS)}) VALUES({','.join('?' * len(_COV_REF_COLS))})",
                    [tuple(r[c] for c in _COV_REF_COLS) for r in refs])
    con.executemany(f"INSERT INTO {s}{COV_TAXON_TABLE}(sample_id, taxid, n_reads) VALUES(?,?,?)",
                    [(r["sample_id"], r["taxid"], r["n_reads"]) for r in taxa])
    for ddl in _COV_INDEXES:
        con.execute(ddl.format(s=s))
    register_cache(con, "coverage", schema=schema, source=source, complete=complete, n_rows=len(refs),
                   params=dict(params or {}, score_bins=COV_SCORE_BINS,
                               rule="reads with an accession; interval = both coordinates non-zero; first read's slen/name"),
                   seconds=seconds)


def _unpack_iv(blob: bytes, n: int):
    import zlib
    import numpy as np
    raw = zlib.decompress(blob)
    if len(raw) != 12 * n:
        raise ValueError("coverage cache interval blob has an unexpected size")
    return (np.frombuffer(raw, dtype="<i4", count=n, offset=0).astype(np.int64),
            np.frombuffer(raw, dtype="<i4", count=n, offset=4 * n).astype(np.int64),
            np.frombuffer(raw, dtype="<f4", count=n, offset=8 * n).astype(np.float64))


def coverage_view(con: sqlite3.Connection, schema: str, taxids: Iterable[str], samples: Optional[List[str]],
                  max_subjects: int = 10, max_rects: int = COV_MAX_RECTS) -> Optional[Dict[str, Any]]:
    """The Coverage tab's default view for a node from the cache (exact over ALL reads): the same dict shape as the live
    worker ({"subjects" (top ``max_subjects`` by interval count), "all_subjects", "total_reads"}), where each subject also
    carries ``_depth1000`` (the exact bin depths of the coverage score), ``_ivs`` (lo, hi numpy arrays of every valid
    interval) and ``_prof`` (coarse_coverage.depth_profile over all of them); ``intervals`` is a deterministic, evenly
    spaced sample of at most ``max_rects`` rectangles (read ids are not cached).  ``samples``: None = every sample,
    list = those samples pooled.  Subjects without any interval are left out (as the live unfiltered path does)."""
    import numpy as np
    from .coarse_coverage import depth_profile
    import zlib
    if samples is not None and not samples:
        return {"subjects": [], "all_subjects": [], "total_reads": 0, "from_cache": True}
    s = _prefix(schema)
    tl = sorted({str(t) for t in taxids})
    sample_sql, sample_args = "", []
    if samples is not None:
        sample_sql = f" AND sample_id IN ({','.join('?' * len(samples))})"
        sample_args = list(samples)
    total = 0
    agg: Dict[str, Dict[str, Any]] = {}
    for i in range(0, len(tl), 500):
        part = tl[i:i + 500]
        ph = ",".join("?" * len(part))
        total += int(con.execute(f"SELECT COALESCE(SUM(n_reads),0) FROM {s}{COV_TAXON_TABLE} WHERE taxid IN ({ph})"
                                 + sample_sql, part + sample_args).fetchone()[0])
        for acc, name, slen, n_iv, n_valid, dz in con.execute(
                f"SELECT accession, name, slen, n_iv, n_valid, depth_z FROM {s}{COV_REF_TABLE} "
                f"WHERE taxid IN ({ph}){sample_sql}", part + sample_args):
            if n_iv <= 0:
                continue
            g = agg.get(acc)
            if g is None:
                g = agg[acc] = {"subject_id": acc, "name": name or acc, "slen": int(slen), "n_iv": 0, "n_valid": 0,
                                "_depth1000": None, "_best": -1}
            g["n_iv"] += int(n_iv)
            g["n_valid"] += int(n_valid)
            if n_iv > g["_best"]:
                g["_best"], g["name"], g["slen"] = int(n_iv), (name or acc), int(slen)
            if dz:
                d = np.frombuffer(zlib.decompress(dz), dtype="<i4").astype(np.int64)
                if g["_depth1000"] is None:
                    g["_depth1000"] = d
                elif g["_depth1000"].size == d.size:
                    g["_depth1000"] = g["_depth1000"] + d
                else:
                    raise ValueError("coverage cache: inconsistent reference length for " + str(acc))
    subs = sorted(agg.values(), key=lambda g: (-g["n_iv"], g["subject_id"]))
    top = subs[:max_subjects]
    # the intervals of the shown references only (one query for the node's taxa)
    if top:
        want = {g["subject_id"]: ([], [], []) for g in top}
        accs = list(want)
        for i in range(0, len(tl), 300):
            part = tl[i:i + 300]
            q = (f"SELECT accession, n_valid, iv_z FROM {s}{COV_REF_TABLE} WHERE taxid IN ({','.join('?' * len(part))}) "
                 f"AND accession IN ({','.join('?' * len(accs))}) AND n_valid>0{sample_sql} ORDER BY taxid, sample_id")
            for acc, nv, ivz in con.execute(q, part + accs + sample_args):
                lo, hi, po = _unpack_iv(ivz, int(nv))
                want[acc][0].append(lo)
                want[acc][1].append(hi)
                want[acc][2].append(po)
        for g in top:
            parts = want[g["subject_id"]]
            lo = np.concatenate(parts[0]) if parts[0] else np.zeros(0, dtype=np.int64)
            hi = np.concatenate(parts[1]) if parts[1] else np.zeros(0, dtype=np.int64)
            po = np.concatenate(parts[2]) if parts[2] else np.zeros(0)
            g["_ivs"] = (lo, hi)
            if lo.size:
                g["_prof"] = depth_profile(list(zip(lo.tolist(), hi.tolist())), int(g["slen"]))
                idx = np.unique(np.linspace(0, lo.size - 1, min(lo.size, max_rects)).astype(np.int64))
                g["intervals"] = [{"a": int(lo[j]), "b": int(hi[j]), "posterior": float(po[j]), "read_id": ""}
                                  for j in idx]
            else:
                g["_prof"] = None
                g["intervals"] = []
    for g in subs:
        g.setdefault("intervals", [])
        # a reference whose intervals are all unusable still counts (weight slen) in the score, with zero depth
        g["_depth1000"] = ([0] * min(int(g["slen"]), COV_SCORE_BINS) if g["_depth1000"] is None
                           else g["_depth1000"].tolist())
        g["from_cache"] = True
        g.pop("_best", None)
    return {"subjects": top, "all_subjects": subs, "total_reads": total, "from_cache": True}


def build_damage_from_assignments(con: sqlite3.Connection, assignments: Iterable[Any],
                                  acc: Optional[DamageAccumulator] = None) -> int:
    """Classify-time hook.  ``acc`` is the accumulator the export loop filled while it already had each read's decoded
    hits in memory; when absent the evidence JSON is decoded here (standalone use)."""
    t0 = time.time()
    if acc is None:
        acc = DamageAccumulator()
        for a in assignments:
            t = a.assigned_taxid
            if not t or t == "0":
                continue
            try:
                hits = json.loads(a.alignment_evidence_json or "[]")
            except Exception:
                hits = []
            acc.add(str(a.sample_id), str(t), hits, a.read_len, a.read_sequence)
    rows = acc.rows()
    write_damage_tables(con, rows, source=fingerprint(con), seconds=time.time() - t0)
    return len(rows)


def build_coverage_from_assignments(con: sqlite3.Connection, assignments: Iterable[Any],
                                    acc: Optional[CoverageAccumulator] = None) -> int:
    t0 = time.time()
    if acc is None:
        acc = CoverageAccumulator()
        for a in assignments:
            t = a.assigned_taxid
            if not t or t == "0":
                continue
            acc.add(str(a.sample_id), str(t), getattr(a, "best_subject_id", None), getattr(a, "best_hit_name", None),
                    getattr(a, "best_sstart", None), getattr(a, "best_send", None), getattr(a, "best_slen", None),
                    a.posterior)
    rows = acc.rows()
    write_coverage_tables(con, rows, source=fingerprint(con), seconds=time.time() - t0)
    return len(rows[0])


def build_gui_caches_from_assignments(con: sqlite3.Connection, assignments: Iterable[Any],
                                      which: Iterable[str] = ("assembly", "topn"),
                                      accumulators: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Classify-time entry point: build every requested cache from the in-memory reads (each under its own
    SAVEPOINT in the caller's transaction, so one failing cache never loses another or the export).
    ``accumulators`` = {"damage": DamageAccumulator, "coverage": CoverageAccumulator} filled by the export loop
    (no second decode of the evidence).  Returns {name: row/taxon count or an error string}."""
    assignments = assignments if isinstance(assignments, list) else list(assignments)
    accumulators = accumulators or {}
    out: Dict[str, Any] = {}
    fns = {"assembly": build_assembly_from_assignments, "topn": build_topn_from_assignments,
           "damage": lambda c, a: build_damage_from_assignments(c, a, accumulators.get("damage")),
           "coverage": lambda c, a: build_coverage_from_assignments(c, a, accumulators.get("coverage"))}
    for name in which:
        fn = fns.get(name)
        if fn is None:
            continue
        con.execute(f"SAVEPOINT gc_{name}")
        try:
            out[name] = fn(con, assignments)
            con.execute(f"RELEASE gc_{name}")
        except Exception as exc:
            con.execute(f"ROLLBACK TO gc_{name}")
            con.execute(f"RELEASE gc_{name}")
            out[name] = f"{type(exc).__name__}: {exc}"
    return out


# ── reading (used by assembly_readiness / the panel / ViewerDB) ───────────────────────

class CacheHandle:
    """Per-connection view of the available caches: ATTACHes the sidecar once, memoises each cache's state.
    Callers serialise access to ``con`` themselves (ViewerDB._lock)."""

    def __init__(self, con: sqlite3.Connection, db_path: str | Path) -> None:
        self.con, self.db_path = con, db_path
        self._states: Dict[str, Dict[str, Any]] = {}

    def state(self, name: str) -> Dict[str, Any]:
        st = self._states.get(name)
        if st is None:
            try:
                st = cache_state(self.con, self.db_path, name)
            except Exception as exc:     # any failure => behave as "no cache" (live path)
                st = {"state": "absent", "where": None, "schema": None, "rows": 0, "reason": f"{type(exc).__name__}: {exc}"}
            self._states[name] = st
        return st

    def has(self, name: str) -> bool:
        return self.state(name).get("state") == "present"

    def schema(self, name: str) -> Optional[str]:
        return self.state(name).get("schema")

    def forget(self) -> None:
        self._states.clear()


def topn_reads(con: sqlite3.Connection, schema: str, taxids: Iterable[str], samples: "str | List[str]",
               limit: int) -> List[int]:
    """Rowids of the top-``limit`` reads over the union of ``taxids`` (and ``samples``; "__ALL__" = every
    sample), best first by (posterior DESC, rowid ASC).  Exact: the top-N of a union lies inside the union of
    the per-taxon top-N lists."""
    s = _prefix(schema)
    tl = list(taxids)
    if not tl or limit <= 0:
        return []
    if isinstance(samples, list) and not samples:
        return []
    merged: List[Tuple[Any, int]] = []
    for i in range(0, len(tl), 900):
        part = tl[i:i + 900]
        ph = ",".join("?" for _ in part)
        sql = (f"SELECT read_rowid, posterior FROM {s}{TOPN_TABLE} WHERE taxid IN ({ph}) AND rk<=?")
        args: List[Any] = list(part) + [int(limit)]
        if isinstance(samples, list):
            sql += f" AND sample_id IN ({','.join('?' * len(samples))})"
            args += list(samples)
        elif samples and samples != "__ALL__":
            sql += " AND sample_id=?"
            args.append(samples)
        sql += " ORDER BY posterior DESC, read_rowid LIMIT ?"
        args.append(int(limit))
        merged.extend((p, rid) for rid, p in con.execute(sql, args))
    merged.sort(key=lambda t: (-(-1e300 if t[0] is None else t[0]), t[1]))
    return [rid for _p, rid in merged[:limit]]

def sidecar_path(db_path: str | Path) -> Path:
    return Path(str(db_path) + SIDECAR_SUFFIX)


def cache_state(con: sqlite3.Connection, db_path: str | Path, name: str = "assembly") -> Dict[str, Any]:
    """{'state': 'present'|'absent'|'stale'|'partial', 'where': 'main'|'sidecar'|None, 'schema': str|None,
    'rows': int, 'reason': str}.  ATTACHes the sidecar as ``gc`` (read-only) when it is the source.
    ``con`` must have been opened with uri=True."""
    def info_in(s: str) -> Optional[Dict[str, Any]]:
        try:
            r = con.execute(f"SELECT value FROM {s}.{META_TABLE} WHERE key=?", (f"cache:{name}",)).fetchone()
        except sqlite3.Error:
            return None
        if not r:
            return None
        try:
            return json.loads(r[0])
        except (TypeError, ValueError):
            return None

    main_info = info_in("main")
    if main_info and main_info.get("complete"):
        if int(main_info.get("format", 1)) > CACHE_FORMATS.get(name, 1):
            return {"state": "absent", "where": "main", "schema": None, "rows": 0,
                    "reason": "cache written in a newer format than this Fillet understands"}
        want_m = main_info.get("source") or {}
        if want_m:                      # an in-file cache is also checked: edited/extended files must not use it
            have_m = fingerprint(con)
            for k in ("max_rowid", "n_summary", "created_at"):
                if want_m.get(k) != have_m.get(k):
                    return {"state": "stale", "where": "main", "schema": None, "rows": main_info.get("rows", 0),
                            "reason": f"in-file cache source mismatch ({k}: {want_m.get(k)!r} vs {have_m.get(k)!r})"}
        return {"state": "present", "where": "main", "schema": "main", "rows": main_info.get("rows", 0), "reason": ""}
    side = sidecar_path(db_path)
    if not side.exists():
        return {"state": "absent", "where": None, "schema": None, "rows": 0, "reason": "no cache in file or sidecar"}
    try:
        # plain path (not a file: URI): works whether or not the connection enabled URI filenames; the readers
        # never write (ViewerDB sets query_only; the loaders only SELECT)
        con.execute("ATTACH DATABASE ? AS gc", (str(side),))
    except sqlite3.Error as exc:
        if "already in use" not in str(exc):
            return {"state": "absent", "where": "sidecar", "schema": None, "rows": 0, "reason": f"sidecar unreadable: {exc}"}
    gi = info_in("gc")
    if not gi:
        return {"state": "absent", "where": "sidecar", "schema": None, "rows": 0, "reason": f"sidecar has no {name} cache"}
    if int(gi.get("format", 1)) > CACHE_FORMATS.get(name, 1):
        return {"state": "absent", "where": "sidecar", "schema": None, "rows": 0,
                "reason": "cache written in a newer format than this Fillet understands"}
    if not gi.get("complete"):
        return {"state": "partial", "where": "sidecar", "schema": None, "rows": gi.get("rows", 0),
                "reason": "sidecar was built with --limit-reads (partial)"}
    want = gi.get("source") or {}
    have = fingerprint(con)
    for k in ("max_rowid", "n_summary", "created_at"):
        if want.get(k) != have.get(k):
            return {"state": "stale", "where": "sidecar", "schema": None, "rows": gi.get("rows", 0),
                    "reason": f"sidecar source mismatch ({k}: {want.get(k)!r} vs {have.get(k)!r})"}
    return {"state": "present", "where": "sidecar", "schema": "gc", "rows": gi.get("rows", 0), "reason": ""}


def cached_primary_rows(con: sqlite3.Connection, schema: str, sample_id: str,
                        taxids: Optional[Iterable[str]] = None, limit: Optional[int] = None,
                        offset: int = 0, grade: Optional[str] = None) -> Dict[str, Dict[str, Any]]:
    """{taxid: row dict} of the primary-accession rows of one sample (indexed; optional paging/grade)."""
    s = _prefix(schema)
    sql = (f"SELECT {','.join(_ASSEMBLY_COLS)} FROM {s}{ASSEMBLY_TABLE} WHERE sample_id=? AND is_primary=1")
    args: List[Any] = [sample_id]
    if grade:
        sql += " AND grade=?"
        args.append(grade)
    tl = list(taxids) if taxids is not None else None
    if tl is not None:
        sql += f" AND taxid IN ({','.join('?' * len(tl))})"
        args.extend(tl)
    sql += " ORDER BY n_direct DESC, taxid"
    if limit is not None:
        sql += " LIMIT ? OFFSET ?"
        args.extend([int(limit), int(offset)])
    return {r[1]: dict(zip(_ASSEMBLY_COLS, r)) for r in con.execute(sql, args)}


# ── building from an existing .fillet (the add-gui-cache tool) ────────────────────────

@dataclass
class BuildOptions:
    sample: Optional[str] = None
    threads: int = 4
    limit_reads: Optional[int] = None
    force: bool = False
    dry_run: bool = False
    inplace: bool = False
    out: Optional[str] = None       # explicit sidecar path (default <file>.guicache)
    chunks: int = 64


@dataclass
class BuildReport:
    cache: str
    status: str                      # built | skipped | dry-run | refused | error
    message: str = ""
    rows: int = 0
    reads_scanned: int = 0
    seconds: float = 0.0
    out_path: str = ""
    extra: Dict[str, Any] = field(default_factory=dict)


def _open_ro(path: str, uri_extra: str = "") -> sqlite3.Connection:
    import urllib.parse as _up
    con = sqlite3.connect("file:" + _up.quote(path, safe="/:@") + "?mode=ro" + uri_extra, uri=True,
                          check_same_thread=False)
    return con


def writer_active(path: str | Path) -> Optional[str]:
    """Reason string when another writer seems to have the file open (hot journal / WAL), else None."""
    for suffix in ("-journal", "-wal"):
        p = Path(str(path) + suffix)
        try:
            if p.exists() and p.stat().st_size > 0:
                return f"{p.name} exists (another process is writing this file)"
        except OSError:
            pass
    return None


class _ConnPool:
    """One read-only connection per worker thread, reused across chunks (opening a connection on NFS costs
    ~0.3 s: measured 64 per-chunk opens = 20 s on a 1% slice)."""

    def __init__(self, path: str, cancel: threading.Event) -> None:
        self.path, self.cancel = path, cancel
        self._local = threading.local()
        self._all: List[sqlite3.Connection] = []
        self._lock = threading.Lock()

    def get(self) -> sqlite3.Connection:
        con = getattr(self._local, "con", None)
        if con is None:
            con = _open_ro(self.path)
            con.execute("PRAGMA query_only=1")
            con.set_progress_handler(lambda: 1 if self.cancel.is_set() else 0, 20000)
            self._local.con = con
            with self._lock:
                self._all.append(con)
        return con

    def close(self) -> None:
        for c in self._all:
            try:
                c.close()
            except sqlite3.Error:
                pass


def _scan_chunk(path: str, lo: int, hi: int, sample: Optional[str], has_col: bool,
                cancel: threading.Event, pool: Optional[_ConnPool] = None) -> AssemblyAccumulator:
    own = pool is None
    con = _open_ro(path) if own else pool.get()
    try:
        if own:
            con.execute("PRAGMA query_only=1")
            con.set_progress_handler(lambda: 1 if cancel.is_set() else 0, 20000)
        acc_expr = "best_subject_id" if has_col else "json_extract(payload_json,'$.best_subject_id')"
        sql = (f"SELECT sample_id, assigned_taxid, {acc_expr}, "
               "json_extract(payload_json,'$.best_sstart','$.best_send','$.best_slen') "
               "FROM read_assignment WHERE rowid BETWEEN ? AND ? AND assigned_taxid != '0'")
        args: List[Any] = [lo, hi]
        if sample:
            sql += " AND sample_id=?"
            args.append(sample)
        acc = AssemblyAccumulator()
        loads = json.loads
        try:
            for sid, tid, a, coords in con.execute(sql, args):
                try:
                    s0, s1, sl = loads(coords) if coords else (None, None, None)
                except (TypeError, ValueError):
                    s0 = s1 = sl = None
                acc.add(sid, tid, a, s0, s1, sl)
        except sqlite3.OperationalError:
            if cancel.is_set():
                raise BuildCancelled()
            raise
        return acc
    finally:
        if own:
            con.close()


def _lock_is_stale(lock: str) -> bool:
    try:
        pid = int(Path(lock).read_text().strip() or "0")
    except (OSError, ValueError):
        return True
    if pid <= 0:
        return True
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return True
    except PermissionError:
        return False
    return False


def _existing_state(path: str, name: str, fp: Dict[str, Any]) -> str:
    """State of cache ``name`` inside the SQLite file at ``path`` (a sidecar or, for --inplace, the .fillet
    itself): absent | partial | stale | present."""
    if not Path(path).exists():
        return "absent"
    try:
        c = _open_ro(path)
        try:
            r = c.execute(f"SELECT value FROM {META_TABLE} WHERE key=?", (f"cache:{name}",)).fetchone()
        finally:
            c.close()
        info = json.loads(r[0]) if r else {}
    except (sqlite3.Error, ValueError):
        return "absent"
    if not info:
        return "absent"
    if not info.get("complete"):
        return "partial"
    src = info.get("source") or {}
    return "present" if all(src.get(k) == fp.get(k) for k in ("max_rowid", "n_summary", "created_at")) else "stale"


# per-cache table specs: (table, DDL, index DDLs, columns)
_TABLE_SPECS: Dict[str, Tuple[str, str, Tuple[str, ...], Tuple[str, ...]]] = {
    "assembly": (ASSEMBLY_TABLE, _ASSEMBLY_DDL, tuple(_ASSEMBLY_INDEXES), _ASSEMBLY_COLS),
    "topn": (TOPN_TABLE, _TOPN_DDL,
             (f"CREATE INDEX {{s}}idx_topn_taxid ON {TOPN_TABLE}(taxid, posterior DESC, read_rowid)",), _TOPN_COLS),
    "damage": (DAMAGE_TABLE, _DAMAGE_DDL, tuple(_DAMAGE_INDEXES), _DAMAGE_COLS),
    "coverage": (COV_REF_TABLE, _COV_REF_DDL, (_COV_INDEXES[0],), _COV_REF_COLS),
    "annotations": (ANNOT_TABLE, _ANNOT_DDL, tuple(_ANNOT_INDEXES), _ANNOT_COLS),
}
# further tables of a cache that owns more than one (installed together with its first table)
_EXTRA_TABLE_SPECS: Dict[str, List[Tuple[str, str, Tuple[str, ...], Tuple[str, ...]]]] = {
    "coverage": [(COV_TAXON_TABLE, _COV_TAXON_DDL, (_COV_INDEXES[1],), ("sample_id", "taxid", "n_reads"))],
    "annotations": [(ANNOT_REC_TABLE, _ANNOT_REC_DDL, (), _ANNOT_REC_COLS)],
}


def _install_cache(dest: str, tmp: str, name: str) -> None:
    """Copy cache ``name``'s tables + its registry rows from the temp file into ``dest`` (a sidecar, created
    if missing, or the .fillet for --inplace) in ONE transaction.  Other tables/caches are never touched, so a
    cancelled or failed install leaves ``dest`` exactly as it was."""
    specs = [_TABLE_SPECS[name]] + list(_EXTRA_TABLE_SPECS.get(name, []))
    con = sqlite3.connect(dest, timeout=2.0, isolation_level=None)
    try:
        con.execute("ATTACH DATABASE ? AS gc", (tmp,))
        con.execute("BEGIN IMMEDIATE")       # fails fast if another writer holds the file
        try:
            for table, ddl, idxs, cols in specs:
                con.execute(f"DROP TABLE IF EXISTS main.{table}")
                con.execute(ddl.format(s="main."))
                con.execute(f"INSERT INTO main.{table}({','.join(cols)}) SELECT {','.join(cols)} FROM gc.{table}")
                for d in idxs:
                    con.execute(d.format(s="main."))
            con.execute(_META_DDL.format(s="main."))
            for k, v in con.execute(f"SELECT key, value FROM gc.{META_TABLE}").fetchall():
                if k in ("tables", "created") or (k.startswith("cache:") and k != f"cache:{name}"):
                    continue
                con.execute(f"INSERT OR REPLACE INTO main.{META_TABLE}(key,value) VALUES(?,?)", (k, v))
            names = sorted({k[6:] for (k,) in con.execute(
                f"SELECT key FROM main.{META_TABLE} WHERE key LIKE 'cache:%'")})
            con.execute(f"INSERT OR REPLACE INTO main.{META_TABLE}(key,value) VALUES('tables',?)", (json.dumps(names),))
            con.execute("COMMIT")
        except BaseException:
            con.execute("ROLLBACK")
            raise
    finally:
        con.close()


def _build_common(name: "str | List[str]", db_path: str, opts: BuildOptions,
                  progress: Optional[Callable[[int, int, str], None]],
                  cancel: Optional[threading.Event],
                  scan: Callable[..., Tuple[Callable[..., None], int, int, Dict[str, Any]]]) -> BuildReport:
    """Shared driver: safety checks (file exists, no other writer, builder lock), zip extraction, skip/force/
    dry-run, then ``scan(work, ctx)`` -> (writer, n_rows, reads_scanned, extra).  ``writer(wcon, fp, complete,
    seconds)`` fills a temp SQLite file which is installed into the sidecar / the file in one transaction.
    ``name`` may be a list (W63): the caches still missing are produced by ONE scan (ctx["names"]) and each is
    installed in its own transaction."""
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    names = [name] if isinstance(name, str) else list(name)
    name = "+".join(names)
    t0 = time.time()
    cancel = cancel or threading.Event()
    orig = str(db_path)
    if not Path(orig).exists():
        return BuildReport(name, "error", f"file not found: {orig}")
    why = writer_active(orig)
    if why:
        return BuildReport(name, "refused", why)
    cleanup: Optional[Callable[[], None]] = None
    work = orig
    if _detect_fillet_fmt(orig) == "zip":
        if opts.inplace:
            return BuildReport(name, "refused", "--inplace is not supported for zip-container files; use the sidecar")
        work, cleanup = _extract_db_from_zip(orig)
    out_path = opts.out or str(sidecar_path(orig))
    dest = orig if opts.inplace else out_path
    lock = out_path + ".lock"
    lock_fd = None
    try:
        con = _open_ro(work)
        try:
            if not con.execute("SELECT 1 FROM sqlite_master WHERE name='read_assignment'").fetchone():
                return BuildReport(name, "error", "no read_assignment table (not a .fillet?)")
            cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)")}
            lo_r, hi_r = con.execute("SELECT min(rowid), max(rowid) FROM read_assignment").fetchone()
            fp = fingerprint(con)
        finally:
            con.close()
        states = {n: _existing_state(dest, n, fp) for n in names}
        if not opts.inplace:
            for n in names:      # a valid in-file cache (written at classify time) needs no sidecar
                if states[n] != "present" and _existing_state(orig, n, fp) == "present":
                    states[n] = "present"
        existing = states[names[0]] if len(names) == 1 else ",".join(f"{n}={st}" for n, st in states.items())
        if lo_r is None:
            return BuildReport(name, "skipped", "no reads in file")
        todo = [n for n in names if states[n] != "present" or opts.force or opts.limit_reads]
        if not todo:
            return BuildReport(name, "skipped", "a valid cache already exists (use --force to rebuild)", out_path=dest)
        if todo != names:
            name = "+".join(todo)
        top = hi_r if not opts.limit_reads else min(hi_r, lo_r + int(opts.limit_reads) - 1)
        n_span = top - lo_r + 1
        if opts.dry_run:
            return BuildReport(name, "dry-run",
                               f"would scan read_assignment rowids {lo_r}..{top} ({n_span:,} rows) with "
                               f"{max(1, opts.threads)} thread(s) and write {dest}{' (in place)' if opts.inplace else ''}",
                               reads_scanned=n_span, out_path=dest, extra={"existing": existing, "max_rowid": hi_r})
        if opts.inplace and writer_active(orig):
            return BuildReport(name, "refused", "file is being written by another process")
        try:
            lock_fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(lock_fd, str(os.getpid()).encode())
        except FileExistsError:
            if _lock_is_stale(lock):
                os.unlink(lock)
                lock_fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(lock_fd, str(os.getpid()).encode())
            else:
                return BuildReport(name, "refused", f"another builder holds {lock}")
        ctx = {"cols": cols, "lo": lo_r, "top": top, "n_span": n_span, "fp": fp, "opts": opts,
               "progress": progress, "cancel": cancel, "names": todo}
        try:
            writer, n_rows, scanned, extra = scan(work, ctx)
        except BuildCancelled:
            cancel.set()
            return BuildReport(name, "error", "cancelled", seconds=time.time() - t0)
        partial = bool(opts.limit_reads) or bool(opts.sample)
        tmp = out_path + f".tmp{os.getpid()}"
        for p in (tmp, tmp + "-journal"):
            if os.path.exists(p):
                os.unlink(p)
        wcon = sqlite3.connect(tmp)
        try:
            wcon.execute("PRAGMA journal_mode=OFF")
            writer(wcon, fp, not partial, time.time() - t0)
            wcon.commit()
        finally:
            wcon.close()
        try:
            if partial and opts.inplace:
                dest = out_path          # a partial cache is never written into the .fillet
            for n_ in todo:
                _install_cache(dest, tmp, n_)
        finally:
            for p in (tmp, tmp + "-journal"):
                if os.path.exists(p):
                    os.unlink(p)
        extra = dict(extra, partial=partial)
        return BuildReport(name, "built", f"{n_rows:,} rows", rows=n_rows, reads_scanned=scanned,
                           seconds=time.time() - t0, out_path=dest, extra=extra)
    finally:
        if lock_fd is not None:
            try:
                os.close(lock_fd)
                os.unlink(lock)
            except OSError:
                pass
        if cleanup:
            cleanup()


def _scan_assembly(work: str, ctx: Dict[str, Any]):
    opts: BuildOptions = ctx["opts"]
    cancel: threading.Event = ctx["cancel"]
    progress = ctx["progress"]
    lo_r, top, n_span = ctx["lo"], ctx["top"], ctx["n_span"]
    has_col = "best_subject_id" in ctx["cols"]
    n_chunks = max(1, min(int(opts.chunks), n_span))
    step = -(-n_span // n_chunks)
    ranges = [(lo_r + i * step, min(top, lo_r + (i + 1) * step - 1)) for i in range(n_chunks)
              if lo_r + i * step <= top]
    total = AssemblyAccumulator()
    done_rows = 0
    pool = _ConnPool(work, cancel)

    def job(rg: Tuple[int, int]) -> AssemblyAccumulator:
        if cancel.is_set():
            raise BuildCancelled()
        return _scan_chunk(work, rg[0], rg[1], opts.sample, has_col, cancel, pool)

    try:
        with ThreadPoolExecutor(max_workers=max(1, int(opts.threads))) as ex:
            for part, rg in zip(ex.map(job, ranges), ranges):   # ordered -> deterministic merge
                total.merge(part)
                done_rows += rg[1] - rg[0] + 1
                if progress:
                    progress(done_rows, n_span, "scanning reads")
    finally:
        pool.close()
    if progress:
        progress(n_span, n_span, "computing coverage")
    rows = assembly_rows(total)
    src = _open_ro(work)
    try:
        _annotate_competitive(src, rows)          # competitive flags from the SOURCE file's summary/taxon tables
    finally:
        src.close()

    def writer(wcon: sqlite3.Connection, fp: Dict[str, Any], complete: bool, seconds: float) -> None:
        write_assembly_tables(wcon, rows, source=fp, params={
            "min_cov_reads": MIN_COV_READS, "max_acc_per_taxon": MAX_ACC_PER_TAXON, "sample": opts.sample},
            complete=complete, partial_limit=opts.limit_reads, seconds=seconds)

    return writer, len(rows), done_rows, {"ranges": len(ranges)}


def build_assembly_from_file(db_path: str, opts: BuildOptions,
                             progress: Optional[Callable[[int, int, str], None]] = None,
                             cancel: Optional[threading.Event] = None) -> BuildReport:
    """One sequential, rowid-ordered pass over read_assignment (``opts.threads`` rowid ranges scanned by
    threads that each reuse ONE read-only connection; memory = 16 bytes per aligned read).  The result is
    written to a temp file and installed into the sidecar (or the .fillet, --inplace) in one transaction."""
    return _build_common("assembly", db_path, opts, progress, cancel, _scan_assembly)


def _topn_taxids(con: sqlite3.Connection) -> List[str]:
    return [r[0] for r in con.execute("SELECT taxid FROM taxon ORDER BY taxid") if r[0] and r[0] != "0"]


def _scan_topn(work: str, ctx: Dict[str, Any]):
    """Index-only: for each (taxon, sample) walk idx_read_taxid_post in index order and keep the first 500
    (the index order IS the cache's rank key).  No payload page is read for single-sample files."""
    opts: BuildOptions = ctx["opts"]
    cancel: threading.Event = ctx["cancel"]
    progress = ctx["progress"]
    con = _open_ro(work)
    con.set_progress_handler(lambda: 1 if cancel.is_set() else 0, 20000)
    rows: List[Dict[str, Any]] = []
    try:
        taxids = _topn_taxids(con)
        try:
            r = con.execute("SELECT value FROM meta WHERE key='samples'").fetchone()
            samples = [str(s) for s in json.loads(r[0])] if r else []
        except (sqlite3.Error, ValueError):
            samples = []
        if opts.sample:
            samples = [opts.sample]
        multi = len(samples) != 1
        only = samples[0] if len(samples) == 1 else None
        lo_r, top = ctx["lo"], ctx["top"]
        bounded = bool(opts.limit_reads)
        for i, tid in enumerate(taxids):
            if cancel.is_set():
                raise BuildCancelled()
            try:
                if not multi:
                    sql = ("SELECT rowid, posterior FROM read_assignment WHERE assigned_taxid=? "
                           + ("AND rowid BETWEEN ? AND ? " if bounded else "")
                           + "ORDER BY posterior DESC, rowid LIMIT ?")
                    args: List[Any] = [tid] + ([lo_r, top] if bounded else []) + [TOPN_DEPTH]
                    got = [(only, rid, p) for rid, p in con.execute(sql, args)]
                else:
                    got = []
                    for smp in samples:
                        sql = ("SELECT rowid, posterior FROM read_assignment WHERE assigned_taxid=? AND +sample_id=? "
                               + ("AND rowid BETWEEN ? AND ? " if bounded else "")
                               + "ORDER BY posterior DESC, rowid LIMIT ?")
                        args = [tid, smp] + ([lo_r, top] if bounded else []) + [TOPN_DEPTH]
                        got.extend((smp, rid, p) for rid, p in con.execute(sql, args))
            except sqlite3.OperationalError:
                if cancel.is_set():
                    raise BuildCancelled()
                raise
            per: Dict[str, int] = {}
            for smp, rid, p in got:
                per[smp] = per.get(smp, 0) + 1
                rows.append({"sample_id": smp, "taxid": tid, "rk": per[smp], "read_rowid": rid, "posterior": p})
            if progress and (i % 20 == 0 or i + 1 == len(taxids)):
                progress(i + 1, len(taxids), "ranking reads per taxon")
    finally:
        con.close()

    def writer(wcon: sqlite3.Connection, fp: Dict[str, Any], complete: bool, seconds: float) -> None:
        write_topn_tables(wcon, rows, source=fp, complete=complete, seconds=seconds,
                          params={"sample": opts.sample, "partial_limit": opts.limit_reads})

    return writer, len(rows), len(taxids), {"index_only": True}


def build_topn_from_file(db_path: str, opts: BuildOptions,
                         progress: Optional[Callable[[int, int, str], None]] = None,
                         cancel: Optional[threading.Event] = None) -> BuildReport:
    """Top-500-per-(sample, taxon) rowid lists from idx_read_taxid_post alone (index-only; ~30-70 s on a 10 GB
    file per W58).  Multi-sample files cost a table lookup per walked row (sample_id is not in the index)."""
    return _build_common("topn", db_path, opts, progress, cancel, _scan_topn)


def _scan_payload_caches(work: str, ctx: Dict[str, Any]):
    """ONE sequential, rowid-ordered pass that decodes each payload once and feeds every requested accumulator
    (assembly, damage, coverage).  Reads windows of rowids (never a COUNT(*), never an unbounded fetch) so progress,
    cancel and --limit-reads work; the rowid scan is forced (NOT INDEXED) so no secondary index is walked."""
    opts: BuildOptions = ctx["opts"]
    cancel: threading.Event = ctx["cancel"]
    progress = ctx["progress"]
    names: List[str] = ctx["names"]
    lo_r, top, n_span = ctx["lo"], ctx["top"], ctx["n_span"]
    asm = AssemblyAccumulator() if "assembly" in names else None
    dmg = DamageAccumulator() if "damage" in names else None
    cov = CoverageAccumulator() if "coverage" in names else None
    con = _open_ro(work)
    con.execute("PRAGMA query_only=1")
    con.set_progress_handler(lambda: 1 if cancel.is_set() else 0, 20000)
    loads = json.loads
    window = 5000
    done = 0
    scanned_rows = 0
    try:
        pos = lo_r
        while pos <= top:
            hi = min(top, pos + window - 1)
            sql = ("SELECT sample_id, assigned_taxid, payload_json FROM read_assignment NOT INDEXED "
                   "WHERE rowid BETWEEN ? AND ? AND assigned_taxid != '0'")
            args: List[Any] = [pos, hi]
            if opts.sample:
                sql += " AND sample_id=?"
                args.append(opts.sample)
            try:
                rows = con.execute(sql + " ORDER BY rowid", args).fetchall()
            except sqlite3.OperationalError:
                if cancel.is_set():
                    raise BuildCancelled()
                raise
            for sid, tid, pj in rows:
                try:
                    p = loads(pj or "{}")
                except (TypeError, ValueError):
                    p = {}
                if asm is not None:
                    asm.add(sid, tid, p.get("best_subject_id") or "", p.get("best_sstart"), p.get("best_send"),
                            p.get("best_slen"))
                hits = p.get("hits") or []
                if dmg is not None:
                    dmg.add(sid, tid, hits, p.get("read_len"), p.get("read_sequence"))
                if cov is not None:
                    cov.add(sid, tid, p.get("best_subject_id"), p.get("best_hit_name"), p.get("best_sstart"),
                            p.get("best_send"), p.get("best_slen"), p.get("posterior"))
            scanned_rows += len(rows)
            done = hi - lo_r + 1
            pos = hi + 1
            if progress:
                progress(done, n_span, "scanning reads (" + "+".join(names) + ")")
            if cancel.is_set():
                raise BuildCancelled()
    finally:
        con.close()
    if progress:
        progress(n_span, n_span, "computing caches")
    asm_rows = None
    if asm is not None:
        asm_rows = assembly_rows(asm)
        src = _open_ro(work)
        try:
            _annotate_competitive(src, asm_rows)
        finally:
            src.close()
    dmg_rows = dmg.rows() if dmg is not None else None
    cov_rows = cov.rows() if cov is not None else None

    def writer(wcon: sqlite3.Connection, fp: Dict[str, Any], complete: bool, seconds: float) -> None:
        pr = {"sample": opts.sample, "partial_limit": opts.limit_reads}
        if asm_rows is not None:
            write_assembly_tables(wcon, asm_rows, source=fp, params={
                "min_cov_reads": MIN_COV_READS, "max_acc_per_taxon": MAX_ACC_PER_TAXON, "sample": opts.sample},
                complete=complete, partial_limit=opts.limit_reads, seconds=seconds)
        if dmg_rows is not None:
            write_damage_tables(wcon, dmg_rows, source=fp, complete=complete, seconds=seconds, params=pr)
        if cov_rows is not None:
            write_coverage_tables(wcon, cov_rows, source=fp, complete=complete, seconds=seconds, params=pr)

    n_rows = (len(asm_rows) if asm_rows is not None else 0) + (len(dmg_rows) if dmg_rows is not None else 0) \
        + (len(cov_rows[0]) if cov_rows is not None else 0)
    return writer, n_rows, scanned_rows, {"single_pass": True, "caches": list(names)}


def build_damage_from_file(db_path: str, opts: BuildOptions,
                           progress: Optional[Callable[[int, int, str], None]] = None,
                           cancel: Optional[threading.Event] = None) -> BuildReport:
    """Damage cache alone (one sequential pass; use ``build_caches`` to share the pass with assembly/coverage)."""
    return _build_common("damage", db_path, opts, progress, cancel, _scan_payload_caches)


def build_coverage_from_file(db_path: str, opts: BuildOptions,
                             progress: Optional[Callable[[int, int, str], None]] = None,
                             cancel: Optional[threading.Event] = None) -> BuildReport:
    """Coverage cache alone (one sequential pass; use ``build_caches`` to share the pass)."""
    return _build_common("coverage", db_path, opts, progress, cancel, _scan_payload_caches)


def build_caches(db_path: str, names: Iterable[str], opts: BuildOptions,
                 progress: Optional[Callable[[int, int, str], None]] = None,
                 cancel: Optional[threading.Event] = None) -> List[BuildReport]:
    """Build the requested caches with as few passes as possible: every payload-fed cache (assembly, damage,
    coverage) that is still missing comes out of ONE sequential rowid-ordered pass (each payload decoded once);
    ``topn`` is index-only and runs separately.  ``assembly`` alone keeps its threaded scanner."""
    names = list(dict.fromkeys(names))
    payload = [n for n in names if n in PAYLOAD_CACHES]
    reports: List[BuildReport] = []
    if payload == ["assembly"]:
        reports.append(build_assembly_from_file(db_path, opts, progress, cancel))
    elif payload:
        reports.append(_build_common(payload, db_path, opts, progress, cancel, _scan_payload_caches))
    if "topn" in names:
        reports.append(build_topn_from_file(db_path, opts, progress, cancel))
    if "annotations" in names:
        reports.append(build_annotations_from_file(db_path, opts, progress, cancel))
    return reports


def build_annotations_from_file(db_path: str, opts: BuildOptions,
                                progress: Optional[Callable[[int, int, str], None]] = None,
                                cancel: Optional[threading.Event] = None) -> BuildReport:
    """W65: the ``annotations`` cache (gene features of the file's reference accessions) from the GenBank records that
    are already in the annotation cache directory; does NOT touch the network (``fillet fetch-annotations`` does)."""
    from .annotations_fetch import build_annotations_table
    return build_annotations_table(db_path, opts, progress, cancel)


def check_annotations_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None, seed: int = 0) -> Dict[str, Any]:
    from .annotations_fetch import check_annotations_cache as _chk
    return _chk(db_path, n_taxa, sample, seed)


# ── verification ──────────────────────────────────────────────────────────────────────

def _pick_taxa(stats: List[Tuple[str, str, int]], n_taxa: int, seed: int) -> List[Tuple[str, str, int]]:
    import random
    stats = sorted(stats, key=lambda r: -r[2])
    pick = stats[: max(1, n_taxa // 2)]
    rest = stats[len(pick):]
    random.Random(seed).shuffle(rest)
    return pick + rest[: max(0, n_taxa - len(pick))]


def check_damage_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None, seed: int = 0) -> Dict[str, Any]:
    """Compare cached per-(sample, taxon) damage rows with the live computation (per-taxon indexed query + json.loads +
    the Damage panel's own ``live_damage_group``) on the busiest taxa plus a random sample.  A real-file run reads
    every payload of the chosen taxa, so keep n_taxa small on a multi-GB file."""
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    cleanup = None
    work = str(db_path)
    if _detect_fillet_fmt(work) == "zip":
        work, cleanup = _extract_db_from_zip(work)
    try:
        import urllib.parse as _up
        con = sqlite3.connect("file:" + _up.quote(work, safe="/:@") + "?mode=ro", uri=True)
        try:
            state = cache_state(con, db_path, "damage")
            if state["state"] != "present":
                return {"ok": False, "checked": 0, "mismatches": [], "state": state}
            s = _prefix(state["schema"])
            stats = [(t, smp, n) for smp, t, n in con.execute(f"SELECT sample_id, taxid, n_reads FROM {s}{DAMAGE_TABLE}")]
            if sample:
                stats = [r for r in stats if r[1] == sample]
            mism: List[str] = []
            pick = _pick_taxa(stats, n_taxa, seed)
            for tid, smp, _n in pick:
                row = con.execute(f"SELECT n_reads, n_aln, counts, fld FROM {s}{DAMAGE_TABLE} WHERE sample_id=? AND taxid=?",
                                  (smp, tid)).fetchone()
                reads = [json.loads(pj or "{}") for (pj,) in con.execute(
                    "SELECT payload_json FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?", (tid, smp))]
                live = live_damage_group(reads)
                got = damage_patterns(con, state["schema"], [tid], [smp])
                if not got:
                    mism.append(f"{tid}/{smp}: cache returned no pattern")
                    continue
                pat = got[0][1]
                for k in ("ct_5p", "ga_3p", "ct_5p_n", "ga_3p_n", "n_reads", "total_reads", "fld", "fld_mean"):
                    if pat[k] != live[k]:
                        mism.append(f"{tid}/{smp}: {k} differs between cache and live")
                        break
                else:
                    # fld_mode ties are order dependent in the live path: only compare when the maximum is unique
                    fl = live["fld"]
                    if fl and sorted(fl.values())[-1:] != sorted(fl.values())[-2:-1] and pat["fld_mode"] != live["fld_mode"]:
                        mism.append(f"{tid}/{smp}: fld_mode differs")
            return {"ok": not mism, "checked": len(pick), "mismatches": mism, "state": state}
        finally:
            con.close()
    finally:
        if cleanup:
            cleanup()


def _live_cov_subjects(reads: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    """The Coverage panel's live per-reference aggregation (as in _CovWorker), plus the exact score depth array."""
    subjects: Dict[str, Dict[str, Any]] = {}
    for r in reads:
        sid = r.get("best_subject_id") or ""
        if not sid:
            continue
        sj = subjects.get(sid)
        if sj is None:
            sj = subjects[sid] = {"subject_id": sid, "name": r.get("best_hit_name") or sid,
                                  "slen": r.get("best_slen") or 0, "intervals": []}
        a = r.get("best_sstart") or 0
        b = r.get("best_send") or 0
        if a and b:
            sj["intervals"].append({"a": int(min(a, b)), "b": int(max(a, b)), "posterior": float(r.get("posterior") or 0)})
    for sj in subjects.values():
        slen = int(sj.get("slen") or 0)
        depth: List[int] = []
        if slen > 0:
            n_bins = min(slen, COV_SCORE_BINS)
            depth = [0] * n_bins
            for iv in sj["intervals"]:
                a, b = iv["a"], iv["b"]
                if a >= b:
                    continue
                bi_a = max(0, min(n_bins - 1, int((a / slen) * n_bins)))
                bi_b = max(0, min(n_bins - 1, int((b / slen) * n_bins)))
                for bi in range(bi_a, bi_b + 1):
                    depth[bi] += 1
        sj["_depth1000"] = depth
    return subjects


def check_coverage_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None, seed: int = 0) -> Dict[str, Any]:
    """Compare cached per-(sample, taxon, reference) coverage rows (depth bins, counts, intervals) with the live
    aggregation of the Coverage panel on the busiest taxa plus a random sample (per-taxon indexed queries)."""
    import zlib
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    cleanup = None
    work = str(db_path)
    if _detect_fillet_fmt(work) == "zip":
        work, cleanup = _extract_db_from_zip(work)
    try:
        import urllib.parse as _up
        con = sqlite3.connect("file:" + _up.quote(work, safe="/:@") + "?mode=ro", uri=True)
        try:
            state = cache_state(con, db_path, "coverage")
            if state["state"] != "present":
                return {"ok": False, "checked": 0, "mismatches": [], "state": state}
            s = _prefix(state["schema"])
            stats = [(t, smp, n) for smp, t, n in con.execute(f"SELECT sample_id, taxid, n_reads FROM {s}{COV_TAXON_TABLE}")]
            if sample:
                stats = [r for r in stats if r[1] == sample]
            mism: List[str] = []
            pick = _pick_taxa(stats, n_taxa, seed)
            for tid, smp, n_tot in pick:
                reads = [json.loads(pj or "{}") for (pj,) in con.execute(
                    "SELECT payload_json FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?", (tid, smp))]
                if len(reads) != n_tot:
                    mism.append(f"{tid}/{smp}: {n_tot} cached reads vs {len(reads)} live")
                live = _live_cov_subjects(reads)
                cached = {r[0]: r for r in con.execute(
                    f"SELECT accession, slen, n_reads, n_iv, n_valid, depth_z, iv_z FROM {s}{COV_REF_TABLE} "
                    "WHERE sample_id=? AND taxid=?", (smp, tid))}
                if set(cached) != set(live):
                    mism.append(f"{tid}/{smp}: reference sets differ (cache {len(cached)} vs live {len(live)})")
                    continue
                for acc, sj in live.items():
                    _a, slen, n_reads_c, n_iv, n_valid, dz, ivz = cached[acc]
                    valid = [iv for iv in sj["intervals"] if iv["a"] < iv["b"]] if int(sj["slen"] or 0) > 0 else []
                    if (slen, n_iv, n_valid) != (int(sj["slen"] or 0), len(sj["intervals"]), len(valid)):
                        mism.append(f"{tid}/{smp}/{acc}: counts/slen differ")
                        continue
                    depth = [] if not dz else list(__import__("numpy").frombuffer(zlib.decompress(dz), dtype="<i4"))
                    want = sj["_depth1000"] if valid else []
                    if [int(x) for x in depth] != want:
                        mism.append(f"{tid}/{smp}/{acc}: depth bins differ")
                    if ivz:
                        lo, hi, _po = _unpack_iv(ivz, int(n_valid))
                        if sorted(zip(lo.tolist(), hi.tolist())) != sorted((iv["a"], iv["b"]) for iv in valid):
                            mism.append(f"{tid}/{smp}/{acc}: intervals differ")
            return {"ok": not mism, "checked": len(pick), "mismatches": mism, "state": state}
        finally:
            con.close()
    finally:
        if cleanup:
            cleanup()


def check_topn_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None, seed: int = 0) -> Dict[str, Any]:
    """Compare cached top-N lists with the live index walk on top taxa + a random sample."""
    import random
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    cleanup = None
    work = str(db_path)
    if _detect_fillet_fmt(work) == "zip":
        work, cleanup = _extract_db_from_zip(work)
    try:
        import urllib.parse as _up
        con = sqlite3.connect("file:" + _up.quote(work, safe="/:@") + "?mode=ro", uri=True)
        try:
            state = cache_state(con, db_path, "topn")
            if state["state"] != "present":
                return {"ok": False, "checked": 0, "mismatches": [], "state": state}
            s = _prefix(state["schema"])
            stats = con.execute(
                f"SELECT taxid, sample_id, count(*) FROM {s}{TOPN_TABLE} GROUP BY taxid, sample_id").fetchall()
            if sample:
                stats = [r for r in stats if r[1] == sample]
            stats.sort(key=lambda r: -r[2])
            pick = stats[: max(1, n_taxa // 2)]
            rest = stats[len(pick):]
            random.Random(seed).shuffle(rest)
            pick += rest[: max(0, n_taxa - len(pick))]
            mism: List[str] = []
            for tid, smp, _n in pick:
                cached = [r[0] for r in con.execute(
                    f"SELECT read_rowid FROM {s}{TOPN_TABLE} WHERE taxid=? AND sample_id=? ORDER BY rk", (tid, smp))]
                live = [r[0] for r in con.execute(
                    "SELECT rowid FROM read_assignment WHERE assigned_taxid=? AND +sample_id=? "
                    "ORDER BY posterior DESC, rowid LIMIT ?", (tid, smp, TOPN_DEPTH))]
                if cached != live:
                    first = next((i + 1 for i, (a, b) in enumerate(zip(cached, live)) if a != b),
                                 min(len(cached), len(live)) + 1)
                    mism.append(f"{tid}/{smp}: cached top-{len(cached)} differs from the live index order "
                                f"(first difference at rank {first})")
            return {"ok": not mism, "checked": len(pick), "mismatches": mism, "state": state}
        finally:
            con.close()
    finally:
        if cleanup:
            cleanup()


def check_assembly_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None,
                         seed: int = 0) -> Dict[str, Any]:
    """Compare cached primary rows with an INDEPENDENT live computation (per-taxon indexed queries,
    json.loads of each payload, coarse_coverage._sweep_cumulative) on the top taxa by reads plus a
    random sample.  Returns {'ok': bool, 'checked': n, 'mismatches': [...], 'state': ...}."""
    import random
    from .coarse_coverage import _sweep_cumulative
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    cleanup = None
    work = str(db_path)
    if _detect_fillet_fmt(work) == "zip":
        work, cleanup = _extract_db_from_zip(work)
    try:
        import urllib.parse as _up
        con = sqlite3.connect("file:" + _up.quote(work, safe="/:@") + "?mode=ro", uri=True)
        try:
            state = cache_state(con, db_path)
            if state["state"] != "present":
                return {"ok": False, "checked": 0, "mismatches": [], "state": state}
            if sample is None:
                r = con.execute("SELECT DISTINCT sample_id FROM summary LIMIT 1").fetchone()
                sample = r[0] if r else None
            prim = cached_primary_rows(con, state["schema"], sample)
            keys = sorted(prim, key=lambda t: -prim[t]["n_direct"])
            pick = keys[: max(1, n_taxa // 2)]
            rest = keys[len(pick):]
            random.Random(seed).shuffle(rest)
            pick += rest[: max(0, n_taxa - len(pick))]
            cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)")}
            acc_expr = "best_subject_id" if "best_subject_id" in cols else "json_extract(payload_json,'$.best_subject_id')"
            mism: List[str] = []
            for tid in pick:
                row = prim[tid]
                counts: Dict[str, int] = {}
                for (a,) in con.execute(
                        f"SELECT {acc_expr} FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?", (tid, sample)):
                    if a:
                        counts[a] = counts.get(a, 0) + 1
                live_acc = pick_primary(counts)
                if live_acc != row["accession"]:
                    mism.append(f"{tid}: primary {row['accession']!r} (cache) vs {live_acc!r} (live)")
                    continue
                if counts.get(live_acc) != row["n_reads"]:
                    mism.append(f"{tid}: n_reads {row['n_reads']} vs {counts.get(live_acc)}")
                ivs, slen = [], 0
                for (pj,) in con.execute(
                        "SELECT payload_json FROM read_assignment WHERE assigned_taxid=? AND +sample_id=?", (tid, sample)):
                    try:
                        p = json.loads(pj or "{}")
                    except (TypeError, ValueError):
                        continue
                    if p.get("best_subject_id") != live_acc:
                        continue
                    a, b, sl = p.get("best_sstart"), p.get("best_send"), p.get("best_slen")
                    if a is None or b is None or not sl:
                        continue
                    ivs.append((min(int(a), int(b)), max(int(a), int(b))))
                    slen = max(slen, int(sl))
                if not ivs:
                    if row["ref_len"] is not None:
                        mism.append(f"{tid}: cache has coverage but live has no coordinates")
                    continue
                cum = _sweep_cumulative(ivs, slen, (1, 3))
                if row["ref_len"] != slen or row["breadth_1x"] != cum[1] or row["breadth_3x"] != cum[3]:
                    mism.append(f"{tid}: coverage cache ({row['ref_len']}, {row['breadth_1x']}, {row['breadth_3x']}) "
                                f"vs live ({slen}, {cum[1]}, {cum[3]})")
            return {"ok": not mism, "checked": len(pick), "mismatches": mism, "state": state, "sample": sample}
        finally:
            con.close()
    finally:
        if cleanup:
            cleanup()


# ── registry (add new GUI caches here) ────────────────────────────────────────────────

@dataclass
class CacheSpec:
    name: str
    description: str
    tables: Tuple[str, ...]
    build: Callable[..., BuildReport]
    check: Callable[..., Dict[str, Any]]


REGISTRY: Dict[str, CacheSpec] = {
    "assembly": CacheSpec(
        "assembly", "Assembly tab: per taxon/reference coverage + readiness grade (display only).",
        (ASSEMBLY_TABLE,), build_assembly_from_file, check_assembly_cache),
    "topn": CacheSpec(
        "topn", "Alignment tab: top-500 read rowids per sample x taxon (index-only build).",
        (TOPN_TABLE,), build_topn_from_file, check_topn_cache),
    "damage": CacheSpec(
        "damage", "Damage tab: per sample x taxon C->T / G->A counts (positions 1-25) + fragment-length histogram, "
                  "summed over any node's taxa (exact, all reads).",
        (DAMAGE_TABLE,), build_damage_from_file, check_damage_cache),
    "coverage": CacheSpec(
        "coverage", "Coverage tab: per sample x taxon x reference depth bins (coverage score), read counts and packed "
                    "intervals (exact, all reads).",
        (COV_REF_TABLE, COV_TAXON_TABLE), build_coverage_from_file, check_coverage_cache),
    "annotations": CacheSpec(
        "annotations", "Alignment window gene track + Coverage tab gene table: compact GenBank features of the "
                       "file's reference accessions (from the annotation cache; `fillet fetch-annotations` fills it).",
        (ANNOT_TABLE, ANNOT_REC_TABLE), build_annotations_from_file, check_annotations_cache),
}
# More caches: implement build_<x>_from_file(db_path, opts, progress, cancel) -> BuildReport and
# check_<x>_cache(db_path, ...), call register_cache(...) from the writer, add a CacheSpec here (and, when it is fed by
# the payloads, add the name to PAYLOAD_CACHES and an accumulator to _scan_payload_caches so it shares the ONE pass);
# `fillet add-gui-cache --only <x>` and the registry rows in gui_cache_meta then pick it up automatically.


# ── default-on policy (1.1.1) ─────────────────────────────────────────────────────────

DEFAULT_EXPORT_CACHES: Tuple[str, ...] = ("assembly", "topn", "damage", "coverage")


def export_cache_names(export_cfg: Optional[Dict[str, Any]]) -> List[str]:
    """Caches wanted for a freshly written .fillet, from the ``[export]`` table: the master switch
    ``gui_cache`` (default true; false turns every cache off) and the per-cache ``gui_cache_<name>`` keys
    (default true)."""
    cfg = export_cfg if isinstance(export_cfg, dict) else {}
    if not bool(cfg.get("gui_cache", True)):
        return []
    return [n for n in DEFAULT_EXPORT_CACHES if bool(cfg.get(f"gui_cache_{n}", True))]


def missing_caches(db_path: "str | Path", names: Optional[Iterable[str]] = None) -> List[str]:
    """Which of *names* (default: the four export caches) are not usable for *db_path* (absent, stale or
    partial).  Never raises: an unreadable file reports every name as missing."""
    names = list(names) if names is not None else list(DEFAULT_EXPORT_CACHES)
    try:
        con = _open_ro(str(db_path))
    except Exception:
        return names
    try:
        return [n for n in names if cache_state(con, db_path, n).get("state") != "present"]
    except Exception:
        return names
    finally:
        try:
            con.close()
        except Exception:
            pass


def has_gui_cache(db_path: "str | Path") -> bool:
    """True when the file carries (or has a sidecar with) the topn/damage/coverage caches that make node loads
    fast.  Used by the GUI to decide whether to show the 'slow node loads' hint."""
    return not missing_caches(db_path, ("topn", "damage", "coverage"))


def ensure_gui_cache(db_path: "str | Path", names: Optional[Iterable[str]] = None,
                     opts: Optional[BuildOptions] = None, warn: Optional[Callable[[str], None]] = None,
                     progress: Optional[Callable[[int, int, str], None]] = None,
                     cancel: Optional[threading.Event] = None) -> List[BuildReport]:
    """Build whichever of *names* are missing (sidecar, via the same builder as ``fillet add-gui-cache``).  NEVER
    raises: any failure is passed to *warn* (default: stderr) and an empty/partial report list is returned, so a
    cache problem can never fail a run."""
    import sys as _sys
    say = warn or (lambda m: print(m, file=_sys.stderr))
    try:
        want = list(names) if names is not None else list(DEFAULT_EXPORT_CACHES)
        todo = missing_caches(db_path, want)
        if not todo:
            return []
        reports = build_caches(str(db_path), todo, opts or BuildOptions(), progress, cancel)
        for r in reports:
            if r.status in ("error", "refused"):
                say(f"[Fillet] WARNING: GUI cache '{r.cache}' not built ({r.status}: {r.message}); node loads in the "
                    f"viewer may be slow. Retry with `fillet add-gui-cache {db_path}`.")
        return reports
    except Exception as exc:
        say(f"[Fillet] WARNING: GUI cache not built ({type(exc).__name__}: {exc}); node loads in the viewer may be "
            f"slow. Retry with `fillet add-gui-cache {db_path}`.")
        return []
