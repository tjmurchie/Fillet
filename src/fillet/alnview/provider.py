"""Headless data provider for the alignment viewer (no Qt).

Opens a ``.fillet`` read-only through :class:`fillet.viewer_sqlite.ViewerDB`
(zip containers handled there), builds/uses the sidecar index and serves
windowed queries.  Coordinates in this API: ``lo``/``hi`` are 0-based
half-open reference offsets; read rows carry 1-based closed ``sstart``/``send``
(forward strand), as stored.
"""
from __future__ import annotations

import json
import os
import sqlite3
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, List, NamedTuple, Optional

from .alignment import AlignedRead, decode_hit, resolve_strand, unpack_events
from .cache import LRU
from .annot import AnnotationFeature, AnnotationProvider, GenBankCacheProvider
from .readinfo import build_read_info, pick_hit_index
from .refdb import detect_blast_db
from .refseq import RefSeqProvider
from .sidecar import (SidecarBuilder, covered_taxa, default_sidecar_path, open_sidecar, sidecar_state)

_CHUNK = 900


class IndexNotReady(RuntimeError):
    """The sidecar is only partially built and does not cover the requested taxa/scope (W56)."""


class ReadRow(NamedTuple):
    aln_id: int
    rid: int            # read_assignment rowid (point lookup of the full payload)
    hidx: int
    taxid: Optional[int]
    assigned_taxid: Optional[int]
    accession: str
    sstart: int
    send: int
    strand: int         # +1/-1, 0 unknown
    read_len: Optional[int]
    qstart: Optional[int]
    qend: Optional[int]
    n_mismatch: int
    n_gap: int
    pident: Optional[float]
    bitscore: Optional[float]
    posterior: Optional[float]
    is_best: bool
    events: list        # [(forward pos, code)]


@dataclass
class RefInfo:
    accession: str
    length: Optional[int]
    n_assigned: int            # indexed hit rows whose read is assigned to the taxon set
    n_hits: int                # all indexed hit rows for the taxon set
    n_best: int
    breadth_bp: Optional[int]
    is_refseq: bool
    is_primary: bool = False


def _is_refseq(acc: str) -> bool:
    return acc[:3] in ("NC_", "NZ_", "NW_", "NG_", "NT_") or acc[:3] in ("AC_", "NS_")


class AlignmentProvider:
    def __init__(self, fillet_path: str | Path, *, sidecar_path: str | Path | None = None,
                 refseq: Optional[RefSeqProvider] = None,
                 annotations: Optional[AnnotationProvider] = None,
                 blast_db: Optional[str] = None, auto_db: bool = True):
        from ..viewer_sqlite import ViewerDB
        self.path = str(fillet_path)
        self.db = ViewerDB(fillet_path)
        self.sidecar_path = Path(sidecar_path) if sidecar_path else default_sidecar_path(fillet_path)
        if refseq is None:
            if auto_db and not os.environ.get("FILLET_ALN_NO_AUTODB"):
                # W61: settings value -> $FILLET_NT_BLASTDB -> db recorded in the file -> standard location
                choice = detect_blast_db(fillet_path, blast_db, con=self.db.con, lock=self.db._lock)
                refseq = RefSeqProvider(choice.path or "", timeout=20.0)
                refseq.blast_db = choice.path
                refseq.db_source = choice.source
            else:
                refseq = RefSeqProvider()
        self.refseq = refseq
        self._strand_tried: set = set()
        if annotations is None:
            try:                       # W65: stored annotations table first, GenBank cache directory second
                annotations = self.db.annotation_provider()
            except Exception:
                annotations = None
        self.annotations = annotations or GenBankCacheProvider()
        self._sc: Optional[sqlite3.Connection] = None
        self._sc_lock = threading.Lock()
        self._build_cancel: Optional[threading.Event] = None
        self._acc_ids: dict[str, int] = {}
        self._acc_names: dict[int, str] = {}
        self._max_span: Optional[int] = None
        self._depth_memo = LRU(32)
        self._ids_memo = LRU(64)
        self._cov: Optional[dict] = None

    # ------------------------------------------------------------------ index
    def index_state(self) -> dict:
        return sidecar_state(self.sidecar_path)

    def index_complete(self) -> bool:
        return bool(self.index_state()["complete"])

    def ensure_index(self, progress: Optional[Callable[[int, int], None]] = None,
                     cancel: Optional[threading.Event] = None, *, chunk: int = 2000,
                     max_hits: int = 4) -> bool:
        """Build or resume the sidecar.  Returns True when complete (False if cancelled)."""
        builder = SidecarBuilder(self.db.con, self.db._lock, self.path, self.sidecar_path,
                                 chunk=chunk, max_hits=max_hits)
        done = builder.build(progress=progress, cancel=cancel)
        self._reset_sidecar_handle()      # also drops the cached coverage manifest (partial progress is kept)
        return done

    # --------------------------------------------------- lazy per-taxon index (W56)
    def _builder(self, chunk: int = 500, max_hits: int = 4) -> SidecarBuilder:
        return SidecarBuilder(self.db.con, self.db._lock, self.path, self.sidecar_path, chunk=chunk,
                              max_hits=max_hits)

    def _coverage(self) -> dict:
        if self._cov is None:
            self._cov = covered_taxa(self.sidecar_path)
        return self._cov

    def taxon_ready(self, taxid: str | int, descendants: bool = True) -> bool:
        """True when the sidecar can already serve *taxid* (and its descendants): full index, or every taxon of the
        set recorded as done in the partial-index coverage manifest."""
        cov = self._coverage()
        if cov["complete"]:
            return True
        ids = self.taxon_ids(taxid, descendants)
        return bool(ids) and all(i in cov["done"] for i in ids)

    def count_node_reads(self, taxid: str | int, descendants: bool = True) -> int:
        """Reads assigned to the node (index-only count on the source's assigned_taxid index)."""
        return self._builder().count_reads(self.taxon_ids(taxid, descendants))

    def ensure_taxon(self, taxid: str | int, *, descendants: bool = True,
                     progress: Optional[Callable[[int, int], None]] = None,
                     cancel: Optional[threading.Event] = None, chunk: int = 500) -> bool:
        """Index just the reads assigned to *taxid* (+ descendants) into the sidecar (partial index) so the window
        can render immediately.  Returns True when the node is fully covered, False if cancelled."""
        ids = self.taxon_ids(taxid, descendants)
        done = self._builder(chunk=chunk).build_taxa(ids, progress=progress, cancel=cancel)
        self._reset_sidecar_handle()
        return done

    def coverage_summary(self) -> dict:
        """{'complete', 'taxa_done', 'reads_indexed'} for status text."""
        c = self._coverage()
        return {"complete": c["complete"], "taxa_done": len(c["done"]), "reads_indexed": c["n_reads"]}

    def _require_cover(self, ids: list[int], scope: str) -> None:
        cov = self._coverage()
        if cov["complete"]:
            return
        if scope != "assigned":
            raise IndexNotReady("This view (all hits on a reference) needs the whole-file index; only the selected "
                                "taxon is indexed so far.")
        missing = [i for i in ids if i not in cov["done"]]
        if missing:
            raise IndexNotReady(f"{len(missing)} taxa of this node are not indexed yet; call ensure_taxon() first.")

    def _reset_sidecar_handle(self) -> None:
        with self._sc_lock:
            if self._sc is not None:
                self._sc.close()
            self._sc = None
            self._acc_ids.clear()
            self._acc_names.clear()
            self._max_span = None
            self._cov = None

    def _sidecar_usable(self) -> bool:
        st = self.index_state()
        if not st["exists"]:
            return False
        if st["complete"]:
            return True
        return bool(self._coverage()["done"])

    def _con(self) -> sqlite3.Connection:
        if self._sc is None:
            if not self._sidecar_usable():
                raise RuntimeError("alignment index not built; call ensure_index() or ensure_taxon() first")
            self._sc = open_sidecar(self.sidecar_path)
            for i, n in self._sc.execute("SELECT id,name FROM acc"):
                self._acc_ids[n] = i
                self._acc_names[i] = n
            r = self._sc.execute("SELECT value FROM meta WHERE key='max_span'").fetchone()
            self._max_span = int(r[0]) if r else 0
        return self._sc

    def close(self) -> None:
        self._reset_sidecar_handle()
        self.db.close()

    # --------------------------------------------------------------- taxonomy
    def taxon_ids(self, taxid: str | int, descendants: bool = True) -> list[int]:
        key = (str(taxid), bool(descendants))
        memo = self._ids_memo.get(key)           # W68: one descendants() walk per node (0.9 s cold on the real file)
        if memo is not None:
            return list(memo)
        t = str(taxid)
        s = self.db.descendants(t, include_self=True) if descendants else {t}
        out = []
        for x in s:
            try:
                out.append(int(x))
            except ValueError:
                pass
        self._ids_memo.put(key, tuple(out))
        return out

    def cached_reference_preview(self, taxid: str | int, sample: Optional[str] = None) -> list[dict]:
        """W68: references of the node from the precomputed ``coverage`` GUI cache (no read payloads, no sidecar):
        [{'accession', 'length', 'n_reads', 'depth': [bin depths], 'bin_bp'}] most reads first; [] when the file has no
        usable cache (or any problem).  Lets the window choose the reference and the densest start window while the
        per-taxon index is still being built."""
        try:
            samples = None if sample in (None, "", "__ALL__") else [sample]
            view = self.db.coverage_cache_view([str(taxid)], samples)
        except Exception:
            return []
        if not view:
            return []
        out = []
        for g in view.get("all_subjects") or view.get("subjects") or []:
            d = list(g.get("_depth1000") or [])
            sl = int(g.get("slen") or 0)
            out.append({"accession": str(g.get("subject_id")), "length": sl, "n_reads": int(g.get("n_iv") or 0),
                        "depth": d, "bin_bp": (sl / len(d)) if d and sl else 0.0})
        out.sort(key=lambda r: (-r["n_reads"], r["accession"]))
        return out

    def taxon_name(self, taxid: str | int) -> Optional[str]:
        with self.db._lock:
            r = self.db.con.execute("SELECT name FROM taxon WHERE taxid=?", (str(taxid),)).fetchone()
        return r[0] if r else None

    # -------------------------------------------------------------- reference
    def _where(self, ids: list[int], scope: str, samp_id: Optional[int]) -> tuple[str, list]:
        ph = ",".join("?" for _ in ids)
        sql = f"htaxid IN ({ph})"
        params: list = list(ids)
        if scope == "assigned":
            sql += f" AND ataxid IN ({ph})"
            params += ids
        if samp_id is not None:
            sql += " AND samp=?"
            params.append(samp_id)
        return sql, params

    def _samp_id(self, sample: Optional[str]) -> Optional[int]:
        if sample in (None, "", "__ALL__"):
            return None
        con = self._con()
        r = con.execute("SELECT id FROM samp WHERE name=?", (sample,)).fetchone()
        return r[0] if r else -1

    def references_for_taxon(self, taxid: str | int, sample: Optional[str] = None, *,
                             descendants: bool = True, scope: str = "assigned",
                             n_breadth: int = 3) -> List[RefInfo]:
        """References with indexed hits for the taxon, ranked (most assigned hit rows first)."""
        con = self._con()
        ids = self.taxon_ids(taxid, descendants)
        if not ids or len(ids) > _CHUNK:
            ids = ids[:_CHUNK]
        self._require_cover(ids, scope)
        samp = self._samp_id(sample)
        where, params = self._where(ids, "any", samp)
        ph = ",".join("?" for _ in ids)
        sql = (f"SELECT acc, count(*), sum(CASE WHEN ataxid IN ({ph}) THEN 1 ELSE 0 END), sum(best) "
               f"FROM aln WHERE {where} GROUP BY acc")
        rows = con.execute(sql, ids + params).fetchall()
        refs: list[RefInfo] = []
        for acc_id, n_all, n_asg, n_best in rows:
            name = self._acc_names[acc_id]
            sl = con.execute("SELECT slen FROM acc WHERE id=?", (acc_id,)).fetchone()[0]
            refs.append(RefInfo(name, sl, int(n_asg or 0), int(n_all), int(n_best or 0), None, _is_refseq(name)))
        if scope == "assigned":
            refs = [r for r in refs if r.n_assigned > 0]
        refs.sort(key=lambda r: (-r.n_assigned, -r.n_hits, r.accession))
        if refs:
            refs[0].is_primary = True
        for r in refs[:n_breadth]:
            r.breadth_bp = self.breadth_bp(taxid, r.accession, sample, descendants=descendants, scope=scope)
        return refs

    def breadth_bp(self, taxid, accession: str, sample=None, *, descendants=True, scope="assigned") -> int:
        con = self._con()
        ids = self.taxon_ids(taxid, descendants)[:_CHUNK]
        if ids:
            self._require_cover(ids, scope)
        acc = self._acc_ids.get(accession)
        if acc is None or not ids:
            return 0
        where, params = self._where(ids, scope, self._samp_id(sample))
        total, cur_s, cur_e = 0, None, None
        for s, e in con.execute(f"SELECT sstart, send FROM aln WHERE {where} AND acc=? ORDER BY sstart",
                                params + [acc]):
            if cur_e is None or s > cur_e + 1:
                if cur_e is not None:
                    total += cur_e - cur_s + 1
                cur_s, cur_e = s, e
            elif e > cur_e:
                cur_e = e
        if cur_e is not None:
            total += cur_e - cur_s + 1
        return total

    def ref_length(self, accession: str) -> Optional[int]:
        con = self._con()
        r = con.execute("SELECT slen FROM acc WHERE name=?", (accession,)).fetchone()
        return r[0] if r else None

    # ------------------------------------------------------------------ reads
    def count_in_window(self, taxid, accession: str, lo: int, hi: int, *, sample: Optional[str] = None,
                        descendants: bool = True, scope: str = "assigned") -> int:
        """W68: number of indexed hits overlapping [lo, hi) (index-only COUNT; sizes a window before it is loaded)."""
        con = self._con()
        ids = self.taxon_ids(taxid, descendants)[:_CHUNK]
        self._require_cover(ids, scope)
        acc = self._acc_ids.get(accession)
        if acc is None or hi <= lo:
            return 0
        where, params = self._where(ids, scope, self._samp_id(sample))
        sql = (f"SELECT count(*) FROM aln WHERE {where} AND acc=? AND sstart>? AND sstart<=? AND send>?")
        params = params + [acc, lo + 1 - (self._max_span or 0) - 1, hi, lo]
        with self._sc_lock:
            return int(con.execute(sql, params).fetchone()[0])

    def reads_in_window(self, taxid, accession: str, lo: int, hi: int, *, sample: Optional[str] = None,
                        descendants: bool = True, scope: str = "assigned", limit: Optional[int] = None,
                        resolve_strands: bool = True, stride: int = 1) -> List[ReadRow]:
        """Indexed hits overlapping [lo, hi) on *accession*, ordered by start.  ``stride`` k > 1 returns a
        deterministic 1-in-k sample (rows whose id is a multiple of k; W68: huge windows are sampled, not truncated)."""
        con = self._con()
        ids = self.taxon_ids(taxid, descendants)[:_CHUNK]
        self._require_cover(ids, scope)          # before the accession lookup: an uncovered taxon must not look empty
        acc = self._acc_ids.get(accession)
        if acc is None or hi <= lo:
            return []
        where, params = self._where(ids, scope, self._samp_id(sample))
        sql = (f"SELECT id,rid,hidx,htaxid,ataxid,acc,sstart,send,strand,rlen,qs,qe,nmm,ngap,pident,bits,post,best,mm "
               f"FROM aln WHERE {where} AND acc=? AND sstart>? AND sstart<=? AND send>?"
               + (" AND (id % ?) = 0" if stride and stride > 1 else "") + " ORDER BY sstart, id")
        params = params + [acc, lo + 1 - (self._max_span or 0) - 1, hi, lo]
        if stride and stride > 1:
            params.append(int(stride))
        if limit is not None:
            sql += " LIMIT ?"
            params.append(int(limit))
        with self._sc_lock:
            raw = con.execute(sql, params).fetchall()
        rows = [ReadRow(r[0], r[1], r[2], r[3], r[4], accession, r[6], r[7], r[8], r[9], r[10], r[11], r[12],
                        r[13], r[14], r[15], r[16], bool(r[17]), unpack_events(r[18], r[6])) for r in raw]
        if resolve_strands and any(r.strand == 0 for r in rows):
            rows = self._resolve_strands(rows, accession)
        return rows

    def blast_db_status(self) -> dict:
        """{'db', 'source', 'last_error', 'ok', 'fail'} for the status bar / Reference database dialog."""
        rs = self.refseq
        return {"db": rs.blast_db, "source": getattr(rs, "db_source", "none"),
                "last_error": getattr(rs, "last_error", None), "ok": getattr(rs, "n_fetch_ok", 0),
                "fail": getattr(rs, "n_fetch_fail", 0)}

    def set_blast_db(self, prefix: Optional[str], source: str = "settings") -> None:
        self.refseq.set_blast_db(prefix, source)
        self._strand_tried.clear()

    def _resolve_strands(self, rows: List[ReadRow], accession: str, cap: int = 2000,
                         cluster_bp: int = 30_000, max_clusters: int = 8,
                         cancel: Optional[Callable[[], bool]] = None) -> List[ReadRow]:
        """Resolve unknown strands against the real reference (needs a configured blastdbcmd DB).

        The unresolved reads are clustered into reference ranges of at most *cluster_bp* and fetched with one
        ``blastdbcmd -entry ACC -range a-b`` call per cluster (at most *max_clusters* calls per pass; a failed call
        stops the pass and the reason is kept in ``refseq.last_error``).  Results are written back to the sidecar,
        so each read is resolved once; reads that match neither orientation are not retried in this session."""
        unk = sorted((r for r in rows if r.strand == 0 and r.aln_id not in self._strand_tried),
                     key=lambda r: (r.sstart, r.send))[:cap]
        if not unk or not self.refseq.blast_db:
            return rows
        clusters: list[list[ReadRow]] = []
        cur: list[ReadRow] = []
        for r in unk:
            if cur and r.send - cur[0].sstart + 1 > cluster_bp:
                clusters.append(cur)
                cur = []
            cur.append(r)
        if cur:
            clusters.append(cur)
        updates: dict[int, int] = {}
        for cl in clusters[:max_clusters]:
            if cancel is not None and cancel():        # W68: a superseded pass stops before the next subprocess/reads
                break
            wlo = min(r.sstart for r in cl) - 1
            whi = max(r.send for r in cl)
            ref = self.refseq.fetch(accession, wlo, whi)
            if ref is None:
                break
            for r in cl:
                if cancel is not None and cancel():
                    break
                self._strand_tried.add(r.aln_id)
                payload = self.read_payload(r.rid)
                if not payload:
                    continue
                hits = payload.get("hits") or []
                if r.hidx >= len(hits):
                    continue
                st = resolve_strand(hits[r.hidx], ref[r.sstart - 1 - wlo: r.send - wlo])
                if st:
                    updates[r.aln_id] = st
        if updates:
            with self._sc_lock:
                con = self._con()
                con.executemany("UPDATE aln SET strand=? WHERE id=?", [(s, i) for i, s in updates.items()])
                con.commit()
            rows = [r._replace(strand=updates.get(r.aln_id, r.strand)) for r in rows]
        return rows

    def depth_bins(self, taxid, accession: str, lo: int, hi: int, nbins: int, *, sample: Optional[str] = None,
                   descendants: bool = True, scope: str = "assigned") -> tuple[list[int], list[int]]:
        """Exact number of reads overlapping each bin.  Returns (edges, depth) with len(edges)=len(depth)+1.

        Done in SQL (index-only group-bys), so it is O(rows in window) regardless of taxon size.
        """
        con = self._con()
        self._require_cover(self.taxon_ids(taxid, descendants)[:_CHUNK], scope)
        acc = self._acc_ids.get(accession)
        if acc is None or hi <= lo or nbins <= 0:
            return [lo, hi], [0]
        memo_key = (str(taxid), accession, lo, hi, nbins, sample, descendants, scope)
        memo = self._depth_memo.get(memo_key)
        if memo is not None:
            return memo
        ids = self.taxon_ids(taxid, descendants)[:_CHUNK]
        self._require_cover(ids, scope)
        where, params = self._where(ids, scope, self._samp_id(sample))
        w = max(1, -(-(hi - lo) // nbins))
        nb = -(-(hi - lo) // w)
        base = params + [acc]
        with self._sc_lock:
            base_s = con.execute(f"SELECT count(*) FROM aln WHERE {where} AND acc=? AND sstart<=?",
                                 base + [lo]).fetchone()[0]
            base_e = con.execute(f"SELECT count(*) FROM aln WHERE {where} AND acc=? AND sstart<=? AND send<=?",
                                 base + [lo, lo]).fetchone()[0]
            cs = dict(con.execute(
                f"SELECT (sstart-1-?)/? AS b, count(*) FROM aln WHERE {where} AND acc=? AND sstart>? AND sstart<=? "
                f"GROUP BY b", [lo, w] + base + [lo, hi]).fetchall())
            ce = dict(con.execute(
                f"SELECT (send-?-1)/? AS b, count(*) FROM aln WHERE {where} AND acc=? AND sstart<=? AND send>? "
                f"AND send<=? GROUP BY b", [lo, w] + base + [hi, lo, hi]).fetchall())
        edges = [lo + k * w for k in range(nb)] + [min(hi, lo + nb * w)]
        depth = []
        starts_cum = base_s
        ends_cum = base_e
        for k in range(nb):
            starts_cum += cs.get(k, 0)           # reads with s0 < bin end
            depth.append(starts_cum - ends_cum)  # minus reads ended at/before bin start
            ends_cum += ce.get(k, 0)             # next bin's "ended" count
        self._depth_memo.put(memo_key, (edges, depth))
        return edges, depth

    # --------------------------------------------------------------- payloads
    def read_payload(self, rid: int) -> Optional[dict]:
        with self.db._lock:
            r = self.db.con.execute("SELECT payload_json FROM read_assignment WHERE rowid=?", (rid,)).fetchone()
        return json.loads(r[0]) if r else None

    def read_alignment(self, row: ReadRow) -> Optional[AlignedRead]:
        """Decode the full gapped alignment of *row* and pin its reference letters."""
        payload = self.read_payload(row.rid)
        if not payload:
            return None
        hits = payload.get("hits") or []
        if row.hidx >= len(hits):
            return None
        ar = decode_hit(hits[row.hidx], row.strand if row.strand else None)
        if ar is not None:
            self.refseq.pin(row.accession, ar)
        return ar

    def ledger_row(self, read_id: str, sample: Optional[str] = None) -> Optional[dict]:
        for table in ("final_classifications", "read_ledger"):
            if not self.db._has_table(table):
                continue
            cols = self.db._table_columns(table)
            if "read_id" not in cols:
                continue
            sql = f"SELECT * FROM {table} WHERE read_id=?"
            params: list = [read_id]
            if sample and "sample_id" in cols:
                sql += " AND sample_id=?"
                params.append(sample)
            with self.db._lock:
                cur = self.db.con.execute(sql + " LIMIT 1", params)
                row = cur.fetchone()
            if row is not None:
                return dict(zip([d[0] for d in cur.description], tuple(row)))
        return None

    def read_detail(self, row: ReadRow) -> dict:
        """Popup content for one indexed hit."""
        payload = self.read_payload(row.rid) or {}
        ar = None
        hits = payload.get("hits") or []
        if row.hidx < len(hits):
            ar = decode_hit(hits[row.hidx], row.strand if row.strand else None)
        ledger = self.ledger_row(str(payload.get("read_id", "")), payload.get("sample_id"))
        return build_read_info(payload, row.hidx, aligned=ar, ledger=ledger, source_rowid=row.rid)

    # ------------------------------------------------- reference & annotation
    def reference_window(self, accession: str, lo: int, hi: int) -> str:
        return self.refseq.window(accession, lo, hi)

    def features(self, accession: str, lo: int, hi: int) -> list[AnnotationFeature]:
        return self.annotations.features(accession, lo, hi)
