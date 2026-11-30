"""Reference annotations: pre-fetch GenBank records, store compact features, serve gene tracks (W65).

Fillet's alignment window draws a gene track and the Coverage tab can list per-gene coverage, both from the
GenBank record (FEATURES table) of each reference accession.  This module makes those annotations *ready before
the viewer asks for them*:

* ``derive_references``  -- which accessions a ``.fillet`` shows (Assembly/Coverage caches when present, else
  bounded indexed queries), ordered by importance.
* ``prefetch_annotations`` -- local sources first (the cache directory, configured local GenBank directories or
  multi-record GBFF files), then NCBI ``efetch`` (db=nuccore, rettype=gbwithparts) in small batches with polite
  rate limiting, retry/backoff, resumable atomic writes and an integrity check.  It never raises: every
  failure (offline, HTTP error, timeout, bad content) is reported in the returned :class:`FetchSummary`.
* ``build_annotations_table`` -- the ``annotations`` GUI cache (``gui_annotations`` + ``gui_annotation_records``
  in the ``<file>.guicache`` sidecar), parsed from the cached records.
* ``TableAnnotationProvider`` / ``LayeredAnnotationProvider`` -- what the alignment window uses: the table
  first, the existing GenBank cache second (so the manual "Fetch annotations" button keeps working).
* ``gene_coverage_summary`` -- per gene reads / breadth / mean depth from stored annotations + read intervals.
* ``prefetch_for_fillet`` -- the post-classification hook (also used by ``fillet fetch-annotations``).

Nothing here changes any classification result; the only network host is the fixed NCBI eutils endpoint.
No personal data is sent (tool name only; an API key is read from the environment when present and never logged).
"""
from __future__ import annotations

import gzip
import io
import json
import os
import re
import sqlite3
import sys
import threading
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

from .alnview import annot as _annot
from .alnview.annot import (AnnotationFeature, GenBankCacheProvider, GenomeAnnotationRecord,
                            default_annotation_cache_dir, estimate_genbank_bytes, origin_spanning_pieces)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
USER_AGENT = "Fillet-annotation-prefetch/1.0"
TOOL = "fillet"
ANNOTATIONS_FORMAT = 1
RATE_NO_KEY = 0.4                # s between requests (NCBI allows 3/s without a key: 0.34 s)
RATE_WITH_KEY = 0.12             # 10/s with a key
DEFAULT_BATCH = 10
DEFAULT_MAX_RECORDS = 300
DEFAULT_MAX_RECORD_BP = 2_000_000    # references longer than this (nuclear chromosomes) are not fetched
MAX_RESPONSE_BYTES = 60_000_000
MIN_DIRECT_READS = 10                # the Assembly/Coverage tabs' own gate (assembly_readiness.MIN_COV_READS)
LIVE_SAMPLE_ROWS = 200               # no-cache fallback: rows read per taxon (random NFS lookups: ~0.6 s/100 rows cold)
NOTFOUND_FILE = "_notfound.json"
NOTFOUND_TTL_S = 30 * 86400
FEATURE_TYPES = ("gene", "CDS", "rRNA", "tRNA", "misc_RNA", "D-loop", "misc_feature")
LOCAL_SUFFIXES = (".gb", ".gbk", ".gbff", ".gb.gz", ".gbk.gz", ".gbff.gz")
ACC_RE = re.compile(r"^[A-Za-z]{1,6}_?\d{4,}(?:\.\d+)?$")

ANNOT_TABLE = "gui_annotations"
ANNOT_REC_TABLE = "gui_annotation_records"
_ANN_COLS = ("accession", "version", "feature_type", "start", "end", "strand", "name", "product", "gene",
             "locus_tag", "note", "segments")
_REC_COLS = ("accession", "version", "organism", "length_bp", "topology", "status", "n_features")


# ── settings ─────────────────────────────────────────────────────────────────────────

@dataclass
class AnnotSettings:
    prefetch: str = "false"                # false (default: never contacts NCBI) | auto | true
    max_records: int = DEFAULT_MAX_RECORDS
    local_dirs: List[str] = field(default_factory=list)
    cache_dir: Optional[str] = None
    per_taxon: int = 3
    max_record_bp: int = DEFAULT_MAX_RECORD_BP
    batch_size: int = DEFAULT_BATCH
    max_seconds: float = 900.0
    api_key_env: str = "NCBI_API_KEY"
    min_direct_reads: int = MIN_DIRECT_READS

    def cache_path(self) -> Path:
        return Path(self.cache_dir).expanduser() if self.cache_dir else default_annotation_cache_dir()


def settings_from_config(cfg: Any) -> AnnotSettings:
    """``[annotations]`` section (any missing/invalid key keeps its default)."""
    s = AnnotSettings()
    sec = (cfg.get("annotations", {}) if isinstance(cfg, dict) else {}) or {}
    if not isinstance(sec, dict):
        return s
    pf = sec.get("prefetch", s.prefetch)
    if isinstance(pf, bool):
        s.prefetch = "true" if pf else "false"
    elif str(pf).strip().lower() in ("auto", "true", "false"):
        s.prefetch = str(pf).strip().lower()
    for key, cast in (("max_records", int), ("per_taxon", int), ("max_record_bp", int), ("batch_size", int),
                      ("min_direct_reads", int), ("max_seconds", float)):
        if key in sec:
            try:
                setattr(s, key, cast(sec[key]))
            except (TypeError, ValueError):
                pass
    s.batch_size = max(1, min(50, s.batch_size))
    s.per_taxon = max(1, s.per_taxon)
    ld = sec.get("local_dirs", [])
    if isinstance(ld, str):
        ld = [ld]
    if isinstance(ld, (list, tuple)):
        s.local_dirs = [str(x) for x in ld if str(x).strip()]
    if sec.get("cache_dir"):
        s.cache_dir = str(sec["cache_dir"])
    if sec.get("api_key_env"):
        s.api_key_env = str(sec["api_key_env"])
    return s


# ── accession helpers ────────────────────────────────────────────────────────────────

def clean_accession(a: Any) -> str:
    """Bare accession (no ``|`` suffix); '' when it does not look like an INSDC/RefSeq accession."""
    s = str(a or "").split("|")[0].strip()
    return s if ACC_RE.match(s) else ""


def split_version(acc: str) -> Tuple[str, Optional[int]]:
    if "." in acc:
        base, v = acc.rsplit(".", 1)
        if v.isdigit():
            return base, int(v)
    return acc, None


@dataclass
class AccRef:
    accession: str
    taxid: str = ""
    n_direct: int = 0
    ref_len: Optional[int] = None
    n_reads: int = 0
    is_primary: bool = False


# ── which accessions does a file show? ───────────────────────────────────────────────

def _open_fillet_ro(path: str):
    """(connection, cleanup) for a .fillet (raw SQLite or zip container), read-only."""
    from .gui_cache import _open_ro
    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip
    work, cleanup = str(path), None
    if _detect_fillet_fmt(path) == "zip":
        work, cleanup = _extract_db_from_zip(path)
    con = _open_ro(work)
    con.execute("PRAGMA query_only=1")
    return con, work, cleanup


def parse_taxa_arg(spec: Optional[str]) -> Tuple[str, Any]:
    """``top:N`` | ``all-shown`` (default) | path of a text file (accessions and/or taxids, one per line / whitespace)."""
    if not spec or spec == "all-shown":
        return "all-shown", None
    m = re.fullmatch(r"top:(\d+)", spec.strip())
    if m:
        return "top", max(1, int(m.group(1)))
    p = Path(spec).expanduser()
    if p.is_file():
        accs: List[str] = []
        tax: List[str] = []
        for tok in re.split(r"[\s,]+", p.read_text(encoding="utf-8", errors="replace")):
            tok = tok.strip()
            if not tok or tok.startswith("#"):
                continue
            if tok.isdigit():
                tax.append(tok)
            elif clean_accession(tok):
                accs.append(clean_accession(tok))
        return "file", {"accessions": accs, "taxids": tax}
    raise ValueError(f"--taxa must be top:N, all-shown or an existing text file (got {spec!r})")


def derive_references(fillet_path: str, *, mode: str = "all-shown", per_taxon: int = 3,
                      min_direct: int = MIN_DIRECT_READS, max_taxa: int = 3000, taxa_arg: Any = None,
                      sample: Optional[str] = None) -> Tuple[List[AccRef], str]:
    """Accessions of the taxa the viewer shows (taxa with >= ``min_direct`` direct reads), ordered by importance
    (taxon direct reads, then primary / read count).  Uses the Assembly cache, else the Coverage cache, else bounded
    indexed queries; reads no payloads.  Returns (refs, source_label)."""
    con, work, cleanup = _open_fillet_ro(fillet_path)
    try:
        return _derive_refs(con, fillet_path, mode, per_taxon, min_direct, max_taxa, taxa_arg, sample)
    finally:
        try:
            con.close()
        finally:
            if cleanup:
                cleanup()


def _derive_refs(con, fillet_path, mode, per_taxon, min_direct, max_taxa, taxa_arg, sample):
    from . import gui_cache as gc
    explicit: List[AccRef] = []
    only_taxa: Optional[set] = None
    if mode == "file" and isinstance(taxa_arg, dict):
        explicit = [AccRef(a) for a in taxa_arg.get("accessions", [])]
        only_taxa = set(taxa_arg.get("taxids") or []) or None
        if explicit and only_taxa is None:
            return _dedupe(explicit), "file"
    per_taxon_rows: Dict[str, List[AccRef]] = {}
    taxon_direct: Dict[str, int] = {}
    source = "none"
    st = gc.cache_state(con, fillet_path, "assembly")
    if st.get("state") == "present":
        s = gc._prefix(st["schema"])
        sql = (f"SELECT taxid, accession, SUM(n_direct), SUM(n_reads), MAX(ref_len), MAX(is_primary) "
               f"FROM {s}{gc.ASSEMBLY_TABLE} WHERE accession != ''")
        args: List[Any] = []
        if sample:
            sql += " AND sample_id=?"
            args.append(sample)
        sql += " GROUP BY taxid, accession"
        for tid, acc, nd, nr, rl, pr in con.execute(sql, args):
            a = clean_accession(acc)
            if a:
                per_taxon_rows.setdefault(str(tid), []).append(AccRef(a, str(tid), int(nd or 0), int(rl) if rl else None,
                                                                      int(nr or 0), bool(pr)))
        for tid, rows in per_taxon_rows.items():
            taxon_direct[tid] = max(r.n_direct for r in rows)
        source = "assembly cache"
    if not per_taxon_rows:
        st = gc.cache_state(con, fillet_path, "coverage")
        if st.get("state") == "present":
            s = gc._prefix(st["schema"])
            tot: Dict[str, int] = {}
            for tid, n in con.execute(f"SELECT taxid, SUM(n_reads) FROM {s}{gc.COV_TAXON_TABLE} GROUP BY taxid"):
                tot[str(tid)] = int(n or 0)
            for tid, acc, slen, nr in con.execute(
                    f"SELECT taxid, accession, MAX(slen), SUM(n_reads) FROM {s}{gc.COV_REF_TABLE} "
                    f"WHERE accession != '' GROUP BY taxid, accession"):
                a = clean_accession(acc)
                if a:
                    per_taxon_rows.setdefault(str(tid), []).append(
                        AccRef(a, str(tid), tot.get(str(tid), 0), int(slen) if slen else None, int(nr or 0)))
            for tid in per_taxon_rows:
                taxon_direct[tid] = tot.get(tid, 0)
            source = "coverage cache"
    if not per_taxon_rows:
        taxon_direct, per_taxon_rows = _live_refs(con, min_direct, max_taxa, sample)
        source = "bounded queries" if per_taxon_rows else "none"
    order = sorted((t for t, d in taxon_direct.items() if d >= min_direct and t in per_taxon_rows),
                   key=lambda t: (-taxon_direct[t], t))
    if only_taxa is not None:
        order = [t for t in order if t in only_taxa]
    if mode == "top" and isinstance(taxa_arg, int):
        order = order[:taxa_arg]
    out: List[AccRef] = []
    for tid in order:
        rows = sorted(per_taxon_rows[tid], key=lambda r: (not r.is_primary, -r.n_reads, r.accession))
        for r in rows[:max(1, per_taxon)]:
            r.n_direct = taxon_direct[tid]
            out.append(r)
    return _dedupe(explicit + out), source


def _dedupe(refs: Iterable[AccRef]) -> List[AccRef]:
    seen, out = set(), []
    for r in refs:
        if r.accession and r.accession not in seen:
            seen.add(r.accession)
            out.append(r)
    return out


def _live_refs(con, min_direct: int, max_taxa: int, sample: Optional[str]):
    """No cache: taxa from the ``summary`` table (direct reads >= min_direct), then ONE indexed, row-limited query per
    taxon (reads the best-subject column only; <= 3,000 rows per taxon)."""
    taxon_direct: Dict[str, int] = {}
    sql = "SELECT taxid, metrics_json FROM summary"
    args: List[Any] = []
    if sample:
        sql += " WHERE sample_id=?"
        args.append(sample)
    try:
        for tid, mj in con.execute(sql, args):
            try:
                m = json.loads(mj)
            except (TypeError, ValueError):
                continue
            d = int(m.get("direct_weighted_reads", 0) or m.get("direct_hard_reads", 0) or 0)
            if d >= min_direct:
                taxon_direct[str(tid)] = taxon_direct.get(str(tid), 0) + d
    except sqlite3.Error:
        return {}, {}
    top = sorted(taxon_direct, key=lambda t: (-taxon_direct[t], t))[:max_taxa]
    cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)")}
    expr = "best_subject_id" if "best_subject_id" in cols else "json_extract(payload_json,'$.best_subject_id')"
    rows_by_tax: Dict[str, List[AccRef]] = {}
    for tid in top:
        try:
            cnt: Dict[str, int] = {}
            lens: Dict[str, int] = {}
            for a, sl in con.execute(
                    f"SELECT {expr}, json_extract(payload_json,'$.best_slen') FROM read_assignment "
                    f"WHERE assigned_taxid=? LIMIT {LIVE_SAMPLE_ROWS}", (tid,)):
                a = clean_accession(a)
                if a:
                    cnt[a] = cnt.get(a, 0) + 1
                    if sl:
                        lens[a] = max(lens.get(a, 0), int(sl))
        except sqlite3.Error:
            continue
        if cnt:
            best = sorted(cnt, key=lambda k: (-cnt[k], k))[0]
            rows_by_tax[tid] = [AccRef(a, tid, taxon_direct[tid], lens.get(a), n, a == best) for a, n in cnt.items()]
    return {t: taxon_direct[t] for t in rows_by_tax}, rows_by_tax


# ── GenBank text helpers ─────────────────────────────────────────────────────────────

def split_records(text: str) -> List[str]:
    """Split a (multi-record) GenBank flat file into record texts, each ending with ``//``."""
    out: List[str] = []
    cur: List[str] = []
    for line in text.splitlines():
        if line.startswith("LOCUS") and cur and not any(l.strip() == "//" for l in cur[-1:]):
            # a record that never closed: keep it (integrity is checked by the caller)
            out.append("\n".join(cur) + "\n")
            cur = []
        if line.strip() == "" and not cur:
            continue
        cur.append(line)
        if line.strip() == "//":
            out.append("\n".join(cur) + "\n")
            cur = []
    if cur and any(l.strip() for l in cur):
        out.append("\n".join(cur) + "\n")
    return out


def record_version(rec: str) -> str:
    m = re.search(r"^VERSION\s+(\S+)", rec, re.M)
    if m:
        return m.group(1)
    m = re.search(r"^LOCUS\s+(\S+)", rec, re.M)
    return m.group(1) if m else ""


def record_is_valid(rec: str) -> bool:
    """Integrity: a complete flat-file record (LOCUS ... VERSION ... FEATURES ... //)."""
    t = rec.strip()
    return (t.startswith("LOCUS") and "\nVERSION" in t and "\nFEATURES" in t and t.endswith("//")
            and bool(record_version(rec)))


def parse_record(text: str, parser: str = "builtin") -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    """(header, feature rows) of one GenBank record.  ``builtin`` = the dependency-free parser the alignment viewer
    always used (default, identical on every machine); ``biopython`` = Biopython's reader when installed (same row
    shape; compound locations reduce to their outer span + segments); ``auto`` = biopython when importable."""
    if parser in ("biopython", "auto"):
        try:
            return _parse_biopython(text)
        except ImportError:
            if parser == "biopython":
                raise
        except Exception:
            if parser == "biopython":
                raise
    accession, organism, length_bp, topology = _annot._parse_header(text)
    base, ver = split_version(accession or "")
    header = {"accession": base, "version": ver or 0, "organism": organism or "", "length_bp": length_bp,
              "topology": topology or "", "status": "OK"}
    rows: List[Dict[str, Any]] = []
    if "FEATURES" not in text:
        header["status"] = "PARSE_FAILED"
        return header, rows
    for rf in _annot._iter_raw_features(text):
        ft = rf["type"]
        if ft not in FEATURE_TYPES:
            continue
        span = _annot._parse_location_span(rf["loc"])
        if span is None:
            continue
        q = rf["quals"]
        rows.append({
            "accession": base, "version": ver or 0, "feature_type": ft, "start": span[0], "end": span[1],
            "strand": span[2],
            "name": _annot._gene_name_for(q), "product": _annot._qualifier_value(q, "product") or "",
            "gene": _annot._qualifier_value(q, "gene") or "", "locus_tag": _annot._qualifier_value(q, "locus_tag") or "",
            "note": (_annot._qualifier_value(q, "note") or "")[:400],
            "segments": _annot._parse_location_segments(rf["loc"])})
    if not rows:
        header["status"] = "NO_FEATURES"
    return header, rows


def _parse_biopython(text: str):
    from Bio import SeqIO   # type: ignore
    rec = SeqIO.read(io.StringIO(text), "genbank")
    base, ver = split_version(rec.id)
    topo = rec.annotations.get("topology", "") or ""
    _a, _o, _len, _t = _annot._parse_header(text)         # LOCUS length (the sequence may be absent/abridged)
    header = {"accession": base, "version": ver or 0, "organism": rec.annotations.get("organism", "") or "",
              "length_bp": _len or len(rec.seq), "topology": topo, "status": "OK"}
    rows = []
    for f in rec.features:
        if f.type not in FEATURE_TYPES:
            continue
        parts = list(f.location.parts)
        segs = ";".join(f"{int(p.start) + 1}..{int(p.end)}" for p in parts) if len(parts) > 1 else ""
        q = f.qualifiers

        def one(k: str) -> str:
            v = q.get(k)
            return (v[0] if v else "") or ""
        rows.append({"accession": base, "version": ver or 0, "feature_type": f.type,
                     "start": int(f.location.start) + 1, "end": int(f.location.end),
                     "strand": -1 if f.location.strand == -1 else 1,
                     "name": one("gene") or one("product") or one("note"), "product": one("product"),
                     "gene": one("gene"), "locus_tag": one("locus_tag"), "note": one("note")[:400], "segments": segs})
    if not rows:
        header["status"] = "NO_FEATURES"
    return header, rows


# ── the cache directory ──────────────────────────────────────────────────────────────

class _Finder(GenBankCacheProvider):
    """GenBank cache lookup that also understands local-directory suffixes (.gbk/.gbff and .gz)."""

    def path_for(self, accession: str) -> Optional[Path]:
        acc = _annot._bare(accession)
        stems = [acc]
        if "." in acc:
            stems.append(acc.rsplit(".", 1)[0])
        for d in (self.cache_dir, *self.extra_dirs):
            for stem in stems:
                for suffix in LOCAL_SUFFIXES:
                    p = d / f"{stem}{suffix}"
                    if p.is_file():
                        return p
            if split_version(acc)[1] is None:          # unversioned request: the newest versioned file wins
                best: Optional[Tuple[int, Path]] = None
                try:
                    for suffix in LOCAL_SUFFIXES:
                        for p in d.glob(f"{acc}.[0-9]*{suffix}"):
                            v = p.name[len(acc) + 1:-len(suffix)]
                            if v.isdigit() and (best is None or int(v) > best[0]):
                                best = (int(v), p)
                except OSError:
                    pass
                if best:
                    return best[1]
        return None


def _read_text(p: Path) -> str:
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def _atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.part")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    finally:
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass


def store_record(cache_dir: Path, rec_text: str) -> Optional[Path]:
    """Store one validated record as ``<accession.version>.gb`` (atomic).  None when it is not a valid record."""
    if not record_is_valid(rec_text):
        return None
    v = record_version(rec_text)
    p = cache_dir / f"{v}.gb"
    _atomic_write(p, rec_text if rec_text.endswith("\n") else rec_text + "\n")
    return p


def _load_notfound(cache_dir: Path) -> Dict[str, float]:
    try:
        d = json.loads((cache_dir / NOTFOUND_FILE).read_text(encoding="utf-8"))
        return {str(k): float(v) for k, v in d.items()}
    except (OSError, ValueError, TypeError, AttributeError):
        return {}


def _save_notfound(cache_dir: Path, d: Dict[str, float]) -> None:
    try:
        _atomic_write(cache_dir / NOTFOUND_FILE, json.dumps(d, sort_keys=True))
    except OSError:
        pass


# ── network layer ────────────────────────────────────────────────────────────────────

class FetchError(Exception):
    def __init__(self, msg: str, retryable: bool = False, retry_after: Optional[float] = None):
        super().__init__(msg)
        self.retryable, self.retry_after = retryable, retry_after


def _default_opener(url: str, timeout: float, max_bytes: int = MAX_RESPONSE_BYTES) -> bytes:
    """GET ``url`` (urllib: honours http(s)_proxy / no_proxy from the environment)."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:      # noqa: S310 (fixed https NCBI host)
        data = resp.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise FetchError(f"response larger than {max_bytes / 1e6:.0f} MB", retryable=False)
    return data


def redact(url: str) -> str:
    return re.sub(r"(api_key=)[^&]+", r"\1***", url)


class RateLimiter:
    """At most one request per ``min_interval`` seconds across threads (clock/sleep injectable for tests)."""

    def __init__(self, min_interval: float, clock: Callable[[], float] = time.monotonic,
                 sleep: Callable[[float], None] = time.sleep):
        self.min_interval, self._clock, self._sleep = float(min_interval), clock, sleep
        self._next = 0.0
        self._lock = threading.Lock()

    def wait(self) -> None:
        with self._lock:
            now = self._clock()
            if now < self._next:
                self._sleep(self._next - now)
                now = self._next
            self._next = max(now, self._next) + self.min_interval


class Fetcher:
    """efetch with rate limiting and retry/backoff.  ``opener(url, timeout) -> bytes`` is injectable."""

    def __init__(self, *, opener: Optional[Callable[[str, float], bytes]] = None, api_key: Optional[str] = None,
                 timeout: float = 30.0, retries: int = 3, backoff: float = 2.0,
                 clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep,
                 min_interval: Optional[float] = None, limiter: Optional[RateLimiter] = None):
        self.opener = opener or _default_opener
        self.api_key = api_key or None
        self.timeout, self.retries, self.backoff, self._sleep = float(timeout), int(retries), float(backoff), sleep
        self.limiter = limiter or RateLimiter(
            min_interval if min_interval is not None else (RATE_WITH_KEY if self.api_key else RATE_NO_KEY), clock, sleep)
        self.n_requests = 0

    def url(self, ids: Sequence[str], rettype: str = "gbwithparts") -> str:
        u = (f"{EUTILS}efetch.fcgi?db=nuccore&id={','.join(ids)}&rettype={rettype}&retmode=text&tool={TOOL}")
        if self.api_key:
            u += f"&api_key={self.api_key}"
        return u

    def efetch(self, ids: Sequence[str]) -> str:
        url = self.url(ids)
        last: Optional[Exception] = None
        for attempt in range(self.retries + 1):
            self.limiter.wait()
            self.n_requests += 1
            retry_after: Optional[float] = None
            try:
                data = self.opener(url, self.timeout)
                text = data.decode("utf-8", errors="replace") if isinstance(data, (bytes, bytearray)) else str(data)
                head = text.lstrip()[:300].lower()
                if "api rate limit exceeded" in head or "too many requests" in head:
                    raise FetchError("NCBI rate limit reply", retryable=True)
                if head.startswith("error") or head.startswith("<!doctype") or head.startswith("<html") \
                        or head.startswith("<?xml") or '"error"' in head:
                    raise FetchError(f"NCBI returned an error page: {text[:100].strip()!r}", retryable=False)
                return text
            except FetchError as exc:
                last, retry_after = exc, exc.retry_after
                if not exc.retryable:
                    raise
            except urllib.error.HTTPError as exc:
                last = exc
                ra = None
                try:
                    ra = float(exc.headers.get("Retry-After")) if exc.headers else None
                except (TypeError, ValueError):
                    ra = None
                retry_after = ra
                if not (exc.code == 429 or 500 <= exc.code < 600):
                    raise FetchError(f"HTTP {exc.code}", retryable=False) from exc
            except Exception as exc:                                   # URLError, timeout, reset, DNS ...
                last = exc
            if attempt < self.retries:
                self._sleep(retry_after if retry_after is not None else self.backoff * (2 ** attempt))
        raise FetchError(f"{type(last).__name__}: {last}" if last else "failed", retryable=True)


def probe_network(timeout: float = 5.0, opener: Optional[Callable[[str, float], bytes]] = None,
                  api_key: Optional[str] = None) -> Tuple[bool, str]:
    """Short reachability probe (one tiny esummary request).  Never blocks longer than ``timeout`` seconds, even if the
    DNS lookup hangs (the request runs in a daemon thread)."""
    url = f"{EUTILS}esummary.fcgi?db=nuccore&id=NC_059785.1&retmode=json&tool={TOOL}"
    if api_key:
        url += f"&api_key={api_key}"
    res: Dict[str, Any] = {}

    def run() -> None:
        try:
            data = (opener or _default_opener)(url, timeout)
            res["ok"] = bool(data)
        except Exception as exc:
            res["err"] = f"{type(exc).__name__}: {exc}"

    t = threading.Thread(target=run, daemon=True)
    t0 = time.monotonic()
    t.start()
    t.join(timeout)
    if t.is_alive():
        return False, f"no reply within {timeout:g} s"
    if res.get("ok"):
        return True, f"reachable ({time.monotonic() - t0:.2f} s)"
    return False, res.get("err", "empty reply")


# ── the pre-fetch driver ─────────────────────────────────────────────────────────────

@dataclass
class FetchSummary:
    requested: int = 0
    cached: int = 0
    local: int = 0
    fetched: int = 0
    failed: int = 0
    notfound: int = 0
    skipped_large: int = 0
    skipped_budget: int = 0
    to_fetch: int = 0
    bytes: int = 0
    seconds: float = 0.0
    requests: int = 0
    est_bytes: int = 0
    offline: bool = False
    dry_run: bool = False
    aborted: str = ""
    error: str = ""
    errors: List[str] = field(default_factory=list)

    def line(self) -> str:
        if self.error:
            return f"annotations: skipped ({self.error})"
        bits = [f"{self.requested} reference(s)", f"{self.cached} already cached"]
        if self.local:
            bits.append(f"{self.local} from local files")
        if self.dry_run:
            bits.append(f"{self.to_fetch} would be fetched (~{self.est_bytes / 1e6:.1f} MB)")
        else:
            bits.append(f"{self.fetched} fetched ({self.bytes / 1e6:.1f} MB, {self.requests} request(s), {self.seconds:.0f} s)")
        if self.notfound:
            bits.append(f"{self.notfound} not found")
        if self.failed:
            bits.append(f"{self.failed} failed")
        if self.skipped_large:
            bits.append(f"{self.skipped_large} too large")
        if self.skipped_budget:
            bits.append(f"{self.skipped_budget} over max_records")
        if self.offline:
            bits.append("offline: network not used")
        if self.aborted:
            bits.append(f"stopped: {self.aborted}")
        return "annotations: " + "; ".join(bits)

    def to_dict(self) -> Dict[str, Any]:
        d = dict(self.__dict__)
        d["errors"] = list(self.errors[:10])
        return d


def _import_from_local(cache_dir: Path, finder: _Finder, acc: str) -> bool:
    p = finder.path_for(acc)
    if p is None:
        return False
    try:
        text = _read_text(p)
        recs = split_records(text)
        wanted = split_version(acc)[0]
        for r in recs:
            if split_version(record_version(r))[0] == wanted and record_is_valid(r):
                return store_record(cache_dir, r) is not None
    except (OSError, EOFError, UnicodeError):
        pass
    return False


def _scan_multirecord(cache_dir: Path, path: Path, wanted: Dict[str, str]) -> int:
    """Stream a multi-record GBFF, importing records whose accession base is in ``wanted`` (base -> request)."""
    n = 0
    opener = gzip.open if path.suffix == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            buf: List[str] = []
            keep = False
            for line in fh:
                if line.startswith("LOCUS"):
                    buf, keep = [line], False
                    continue
                buf.append(line)
                if line.startswith("VERSION"):
                    parts = line.split()
                    keep = len(parts) > 1 and split_version(parts[1])[0] in wanted
                elif line.strip() == "//":
                    if keep:
                        rec = "".join(buf)
                        if store_record(cache_dir, rec) is not None:
                            n += 1
                            wanted.pop(split_version(record_version(rec))[0], None)
                    buf, keep = [], False
                    if not wanted:
                        break
    except (OSError, EOFError):
        pass
    return n


def prefetch_annotations(refs: Iterable[Any], cache_dir: Optional[Any] = None, *, local_dirs: Sequence[str] = (),
                         offline: bool = False, dry_run: bool = False, max_records: Optional[int] = None,
                         max_record_bp: int = DEFAULT_MAX_RECORD_BP, api_key: Optional[str] = None,
                         opener: Optional[Callable[[str, float], bytes]] = None,
                         clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep,
                         batch_size: int = DEFAULT_BATCH, workers: int = 1, retries: int = 3, timeout: float = 30.0,
                         max_seconds: Optional[float] = None, retry_missing: bool = False,
                         progress: Optional[Callable[[int, int, str], None]] = None) -> FetchSummary:
    """Make sure every reference's GenBank record is in the cache directory.  NEVER raises (see :class:`FetchSummary`)."""
    t0 = clock()
    summ = FetchSummary(offline=offline, dry_run=dry_run)
    try:
        _prefetch(summ, refs, cache_dir, local_dirs, offline, dry_run, max_records, max_record_bp, api_key, opener,
                  clock, sleep, batch_size, workers, retries, timeout, max_seconds, retry_missing, progress)
    except Exception as exc:                                         # soft-fail by contract
        summ.error = f"{type(exc).__name__}: {exc}"
    summ.seconds = max(0.0, clock() - t0)
    return summ


def _prefetch(summ, refs, cache_dir, local_dirs, offline, dry_run, max_records, max_record_bp, api_key, opener,
              clock, sleep, batch_size, workers, retries, timeout, max_seconds, retry_missing, progress):
    cache = Path(cache_dir).expanduser() if cache_dir else default_annotation_cache_dir()
    items: List[AccRef] = []
    for r in refs:
        r = r if isinstance(r, AccRef) else AccRef(clean_accession(r))
        r.accession = clean_accession(r.accession)
        if r.accession:
            items.append(r)
    items = _dedupe(items)
    summ.requested = len(items)
    if max_records is not None and max_records >= 0 and len(items) > max_records:
        summ.skipped_budget = len(items) - max_records
        items = items[:max_records]
    dirs, multi = [], []
    for d in local_dirs or ():
        p = Path(str(d)).expanduser()
        (dirs if p.is_dir() else multi if p.is_file() else []).append(p)
    finder = _Finder(cache, tuple(dirs))
    cache_finder = _Finder(cache)
    notfound = _load_notfound(cache)
    now = time.time()
    todo: List[AccRef] = []
    unresolved: Dict[str, AccRef] = {}
    for r in items:
        if cache_finder.path_for(r.accession) is not None:
            summ.cached += 1
            continue
        unresolved[split_version(r.accession)[0]] = r
    # local sources (directories by file name; explicit multi-record files streamed once)
    for r in list(unresolved.values()):
        base = split_version(r.accession)[0]
        if finder.path_for(r.accession) is not None:
            if dry_run or _import_from_local(cache, finder, r.accession):
                summ.local += 1
                unresolved.pop(base, None)
    if multi and unresolved and not dry_run:
        wanted = dict(unresolved)
        for p in multi:
            if not wanted:
                break
            _scan_multirecord(cache, p, wanted)
        for base in [b for b, r in unresolved.items() if cache_finder.path_for(r.accession) is not None]:
            unresolved.pop(base, None)
            summ.local += 1
    for r in list(unresolved.values()):
        if r.ref_len and r.ref_len > max_record_bp:
            summ.skipped_large += 1
        elif not retry_missing and now - notfound.get(r.accession, 0.0) < NOTFOUND_TTL_S:
            summ.notfound += 1
        else:
            todo.append(r)
    summ.to_fetch = len(todo)
    summ.est_bytes = sum(estimate_genbank_bytes(r.ref_len) or 70_000 for r in todo)
    if dry_run or not todo:
        return
    if offline:
        return
    fetcher = Fetcher(opener=opener, api_key=api_key, timeout=timeout, retries=retries, clock=clock, sleep=sleep)
    batches = [todo[i:i + batch_size] for i in range(0, len(todo), batch_size)]
    lock = threading.Lock()
    state = {"consec": 0, "stop": ""}
    deadline = (clock() + max_seconds) if max_seconds else None

    def done_cb(note: str) -> None:
        if progress:
            progress(summ.fetched + summ.failed + summ.notfound, len(todo), note)

    def run_batch(batch: List[AccRef]) -> None:
        if state["stop"]:
            return
        if deadline is not None and clock() > deadline:
            state["stop"] = "time budget reached"
            return
        ids = [b.accession for b in batch]
        ok_batch = False
        try:
            texts = fetcher.efetch(ids)
            ok_batch = True
            _consume(batch, texts)
        except FetchError as exc:
            with lock:
                summ.errors.append(f"{ids[0]}..: {exc}")
            if len(batch) > 1 and not exc.retryable:
                for b in batch:                      # one bad id spoils a batch: retry singly
                    if state["stop"]:
                        break
                    try:
                        _consume([b], fetcher.efetch([b.accession]))
                        ok_batch = True
                    except FetchError as e2:
                        with lock:
                            summ.failed += 1
                            summ.errors.append(f"{b.accession}: {e2}")
            else:
                with lock:
                    summ.failed += len(batch)
        except Exception as exc:                  # unexpected parse/IO problem: count, never propagate
            with lock:
                summ.failed += len(batch)
                summ.errors.append(f"{ids[0]}..: {type(exc).__name__}: {exc}")
        with lock:
            state["consec"] = 0 if ok_batch else state["consec"] + 1
            if state["consec"] >= 3:
                state["stop"] = "3 consecutive failed requests (network unreachable?)"
        done_cb("fetching annotations")

    def _consume(batch: List[AccRef], text: str) -> None:
        recs = split_records(text)
        want = {b.accession: b for b in batch}
        by_base = {split_version(b.accession)[0]: b for b in batch}
        found = set()
        n_invalid = 0
        for rec in recs:
            if not record_is_valid(rec):
                n_invalid += 1
                with lock:
                    summ.errors.append("incomplete/invalid record in response (discarded)")
                continue
            ver = record_version(rec)
            b = want.get(ver) or by_base.get(split_version(ver)[0])
            if b is None or store_record(cache, rec) is None:
                continue
            found.add(b.accession)
            with lock:
                summ.fetched += 1
                summ.bytes += len(rec.encode("utf-8"))
        missing = [b for b in batch if b.accession not in found]
        if missing:
            with lock:
                if n_invalid:                         # a damaged reply is transient, not "not found" (no negative cache)
                    summ.failed += len(missing)
                elif len(batch) == 1 or not recs:
                    for b in missing:
                        notfound[b.accession] = time.time()
                        summ.notfound += 1
                else:
                    for b in missing:                 # in a multi-id reply: retry singly after the batch
                        retry_single.append(b)

    retry_single: List[AccRef] = []
    if workers > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=min(2, workers)) as ex:
            list(ex.map(run_batch, batches))
    else:
        for b in batches:
            run_batch(b)
    for b in retry_single:
        if state["stop"]:
            break
        try:
            _consume([b], fetcher.efetch([b.accession]))
        except FetchError as exc:
            summ.failed += 1
            summ.errors.append(f"{b.accession}: {exc}")
    summ.requests = fetcher.n_requests
    if state["stop"]:
        summ.aborted = state["stop"]
    _save_notfound(cache, notfound)


# ── the annotations GUI cache (gui_annotations) ──────────────────────────────────────

def collect_annotation_rows(accessions: Iterable[str], cache_dir: Optional[Any] = None, local_dirs: Sequence[str] = (),
                            parser: str = "builtin") -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """(record rows, feature rows) parsed from the cached GenBank files of ``accessions`` (missing ones skipped)."""
    cache = Path(cache_dir).expanduser() if cache_dir else default_annotation_cache_dir()
    finder = _Finder(cache, tuple(Path(d).expanduser() for d in local_dirs if Path(d).expanduser().is_dir()))
    recs: List[Dict[str, Any]] = []
    feats: List[Dict[str, Any]] = []
    seen = set()
    for a in accessions:
        a = clean_accession(a)
        p = finder.path_for(a) if a else None
        if p is None:
            continue
        try:
            text = _read_text(p)
            for one in split_records(text)[:1]:
                header, rows = parse_record(one, parser)
                key = (header["accession"], header["version"])
                if key in seen:
                    continue
                seen.add(key)
                recs.append({**header, "n_features": len(rows)})
                feats.extend(rows)
        except (OSError, EOFError, ValueError, UnicodeError):
            continue
    return recs, feats


def write_annotation_tables(con: sqlite3.Connection, recs: List[Dict[str, Any]], feats: List[Dict[str, Any]], *,
                            schema: str = "main", source: Optional[Dict[str, Any]] = None,
                            params: Optional[Dict[str, Any]] = None, complete: bool = True,
                            seconds: float = 0.0) -> None:
    """Create (replacing) both tables in ``con`` (the caller owns the transaction) and register the cache."""
    from . import gui_cache as gc
    s = gc._prefix(schema)
    for table in (ANNOT_TABLE, ANNOT_REC_TABLE):
        con.execute(f"DROP TABLE IF EXISTS {s}{table}")
    con.execute(gc._ANNOT_DDL.format(s=s))
    con.execute(gc._ANNOT_REC_DDL.format(s=s))
    con.executemany(f"INSERT INTO {s}{ANNOT_TABLE}({','.join(_ANN_COLS)}) VALUES({','.join('?' * len(_ANN_COLS))})",
                    [tuple(r[c] for c in _ANN_COLS) for r in feats])
    con.executemany(f"INSERT OR REPLACE INTO {s}{ANNOT_REC_TABLE}({','.join(_REC_COLS)}) "
                    f"VALUES({','.join('?' * len(_REC_COLS))})", [tuple(r[c] for c in _REC_COLS) for r in recs])
    for d in gc._ANNOT_INDEXES:
        con.execute(d.format(s=s))
    gc.register_cache(con, "annotations", schema=schema, source=source, complete=complete, n_rows=len(feats),
                      params=params or {}, seconds=seconds)


def build_annotations_table(db_path: str, opts: Any, progress: Optional[Callable] = None,
                            cancel: Optional[threading.Event] = None, *, settings: Optional[AnnotSettings] = None,
                            mode: str = "all-shown", taxa_arg: Any = None, parser: str = "builtin",
                            extra_params: Optional[Dict[str, Any]] = None):
    """Build the ``annotations`` GUI cache of ``db_path`` (sidecar) from the cached GenBank records of the file's
    references.  Reuses the shared safety/lock/zip/install driver of gui_cache."""
    from . import gui_cache as gc
    st = settings or settings_from_config(None)
    if not Path(db_path).exists():
        return gc.BuildReport("annotations", "error", f"file not found: {db_path}")
    try:
        refs, source = derive_references(db_path, mode=mode, per_taxon=st.per_taxon, min_direct=st.min_direct_reads,
                                         taxa_arg=taxa_arg)
    except Exception as exc:
        return gc.BuildReport("annotations", "error",
                              f"could not read the file's references: {type(exc).__name__}: {exc}")
    accs = [r.accession for r in refs]
    recs, feats = collect_annotation_rows(accs, st.cache_path(), st.local_dirs, parser)
    if not recs:
        return gc.BuildReport("annotations", "skipped", "no cached GenBank records for this file's references "
                                                       "(run: fillet fetch-annotations FILE)")

    def scan(work: str, ctx: Dict[str, Any]):
        def writer(wcon, fp, complete, seconds):
            write_annotation_tables(wcon, recs, feats, source=fp, complete=complete, seconds=seconds,
                                    params={"cache_dir": str(st.cache_path()), "n_references": len(accs),
                                            "n_records": len(recs), "parser": parser, "mode": mode,
                                            "source": source, **(extra_params or {})})
        return writer, len(feats), len(accs), {"records": len(recs), "references": len(accs)}

    base = opts.__dict__ if opts is not None else {}
    opts2 = gc.BuildOptions(**{**base, "limit_reads": None, "force": True})
    return gc._build_common("annotations", db_path, opts2, progress, cancel, scan)


def check_annotations_cache(db_path: str, n_taxa: int = 20, sample: Optional[str] = None, seed: int = 0) -> Dict[str, Any]:
    """The stored table equals a fresh parse of the cached GenBank file for up to ``n_taxa`` accessions."""
    from . import gui_cache as gc
    con = gc._open_ro(db_path)
    try:
        st = gc.cache_state(con, db_path, "annotations")
        if st.get("state") != "present":
            return {"ok": False, "checked": 0, "mismatches": [], "state": st, "sample": sample}
        s = gc._prefix(st["schema"])
        info = json.loads(con.execute(f"SELECT value FROM {s}{gc.META_TABLE} WHERE key='cache:annotations'").fetchone()[0])
        cache_dir = (info.get("params") or {}).get("cache_dir")
        accs = [(a, v) for a, v in con.execute(f"SELECT accession, version FROM {s}{ANNOT_REC_TABLE} ORDER BY accession")][:n_taxa]
        mism = []
        for a, v in accs:
            recs, feats = collect_annotation_rows([f"{a}.{v}" if v else a], cache_dir)
            have = con.execute(f"SELECT {','.join(_ANN_COLS)} FROM {s}{ANNOT_TABLE} WHERE accession=? AND version=? "
                               f"ORDER BY rowid", (a, v)).fetchall()
            want = [tuple(r[c] for c in _ANN_COLS) for r in feats]
            if have != want:
                mism.append(f"{a}.{v}: {len(have)} stored vs {len(want)} parsed rows")
        return {"ok": not mism, "checked": len(accs), "mismatches": mism, "state": st, "sample": sample}
    finally:
        con.close()


# ── providers (alignment window / coverage tab) ──────────────────────────────────────

class TableAnnotationProvider:
    """Gene features from ``gui_annotations`` (sidecar or in-file).  Thread-safe through the ViewerDB lock."""

    def __init__(self, db: Any) -> None:
        self.db = db
        self._schema: Optional[str] = None
        self._checked = False
        self._recs: Dict[str, Optional[GenomeAnnotationRecord]] = {}

    def refresh(self) -> None:
        self._checked, self._schema = False, None
        self._recs.clear()
        try:
            self.db.gui_cache_handle().forget()
        except Exception:
            pass

    def _sch(self) -> Optional[str]:
        if not self._checked:
            try:
                with self.db._lock:
                    h = self.db.gui_cache_handle()
                    self._schema = h.schema("annotations") if h.has("annotations") else None
            except Exception:
                self._schema = None
            self._checked = True
        return self._schema

    def available(self) -> bool:
        return self._sch() is not None

    def _resolve(self, accession: str) -> Optional[Tuple[str, int]]:
        s = self._sch()
        if s is None:
            return None
        from . import gui_cache as gc
        base, ver = split_version(_annot._bare(accession))
        q = f"SELECT accession, version FROM {gc._prefix(s)}{ANNOT_REC_TABLE} WHERE accession=?"
        args: List[Any] = [base]
        if ver is not None:
            q += " AND version=?"
            args.append(ver)
        q += " ORDER BY version DESC LIMIT 1"
        with self.db._lock:
            r = self.db.con.execute(q, args).fetchone()
        return (r[0], int(r[1])) if r else None

    def is_cached(self, accession: str) -> bool:
        try:
            return self._resolve(accession) is not None
        except Exception:
            return False

    def record(self, accession: str) -> GenomeAnnotationRecord:
        acc = _annot._bare(accession)
        hit = self._recs.get(acc)
        if hit is not None:
            return hit
        try:
            key = self._resolve(acc)
        except Exception:
            key = None
        if key is None:
            return GenomeAnnotationRecord(acc, "unknown", None, None, "NOT_CACHED", "not in the annotations table")
        from . import gui_cache as gc
        s = gc._prefix(self._sch() or "main")
        with self.db._lock:
            r = self.db.con.execute(f"SELECT organism, length_bp, topology, status FROM {s}{ANNOT_REC_TABLE} "
                                    f"WHERE accession=? AND version=?", key).fetchone()
            rows = self.db.con.execute(
                f"SELECT feature_type, start, end, strand, name, segments FROM {s}{ANNOT_TABLE} "
                f"WHERE accession=? AND version=? ORDER BY start, end, rowid", key).fetchall()
        length, topo = r[1], r[2] or None
        feats = []
        for ft, a, b, strand, name, segs in rows:
            wraps = origin_spanning_pieces(segs or "", topo, length) is not None
            feats.append(AnnotationFeature(ft, name or "", a, b, strand, segs or "", wraps))
        feats.extend(_annot._compute_intergenic_features(feats))
        rec = GenomeAnnotationRecord(f"{key[0]}.{key[1]}", r[0] or "unknown", length, topo,
                                     r[3] or "OK", "", feats)
        self._recs[acc] = rec
        return rec

    def features(self, accession: str, lo: int, hi: int) -> List[AnnotationFeature]:
        rec = self.record(accession)
        out = []
        for f in rec.features:
            for a, b in f.pieces(rec.length_bp):
                if a - 1 < hi and b > lo:
                    out.append(f)
                    break
        return sorted(out, key=lambda f: (f.start or 0, f.end or 0))


class LayeredAnnotationProvider(_Finder):
    """The stored table first, the GenBank cache directory second.  Keeps the GenBankCacheProvider API (``cache_dir``,
    ``forget``, ``path_for`` ...) so the manual 'Fetch annotations' button keeps working unchanged."""

    def __init__(self, db: Any, cache_dir: Optional[Any] = None, extra_dirs: tuple = ()) -> None:
        super().__init__(cache_dir, extra_dirs)
        self.table = TableAnnotationProvider(db)

    def is_cached(self, accession: str) -> bool:
        return self.table.is_cached(accession) or super().is_cached(accession)

    def record(self, accession: str) -> GenomeAnnotationRecord:
        if self.table.is_cached(accession):
            return self.table.record(accession)
        return super().record(accession)

    def features(self, accession: str, lo: int, hi: int) -> List[AnnotationFeature]:
        if self.table.is_cached(accession):
            return self.table.features(accession, lo, hi)
        return super().features(accession, lo, hi)

    def forget(self, accession: str) -> None:
        super().forget(accession)

    def source_of(self, accession: str) -> str:
        return "table" if self.table.is_cached(accession) else ("genbank cache" if super().is_cached(accession) else "none")


def layered_provider_for(db: Any) -> LayeredAnnotationProvider:
    return LayeredAnnotationProvider(db)


# ── per-gene coverage (reference-mapping aid) ────────────────────────────────────────

def gene_coverage_summary(features: Sequence[AnnotationFeature], lo: Any, hi: Any, *, max_features: int = 400,
                          kinds: Tuple[str, ...] = ("CDS", "rRNA", "tRNA", "D-loop", "misc_RNA", "gene")
                          ) -> List[Dict[str, Any]]:
    """Per annotated feature: reads overlapping it, breadth (fraction of its bases covered >= 1x) and mean depth, from
    read intervals ``lo``/``hi`` (1-based inclusive reference coordinates as stored by the viewer).  A ``gene`` feature
    is skipped when a CDS/RNA covers the same span (the typed feature carries the name).  Exact for the intervals
    given; at most ``max_features`` features (by position) are summarised."""
    import numpy as np
    lo_a = np.asarray(lo, dtype=np.int64)
    hi_a = np.asarray(hi, dtype=np.int64)
    typed = {(f.start, f.end) for f in features if f.feature_type not in ("gene", "intergenic")}
    sel = [f for f in features if f.feature_type in kinds and f.start is not None and f.end is not None
           and not (f.feature_type == "gene" and (f.start, f.end) in typed)]
    sel.sort(key=lambda f: (f.start, f.end))
    out: List[Dict[str, Any]] = []
    for f in sel[:max_features]:
        pieces = f.pieces()
        length = sum(b - a + 1 for a, b in pieces)
        if length <= 0:
            continue
        covered = 0
        bases = 0
        reads_mask = np.zeros(lo_a.shape, dtype=bool)
        for a, b in pieces:
            m = (hi_a >= a) & (lo_a <= b)
            if not m.any():
                continue
            reads_mask |= m
            l2 = np.maximum(lo_a[m], a)
            h2 = np.minimum(hi_a[m], b)
            bases += int((h2 - l2 + 1).sum())
            d = np.zeros(b - a + 2, dtype=np.int64)
            np.add.at(d, l2 - a, 1)
            np.add.at(d, h2 - a + 1, -1)
            covered += int((np.cumsum(d)[:b - a + 1] > 0).sum())
        out.append({"name": f.gene_name or f.feature_type, "type": f.feature_type, "start": f.start, "end": f.end,
                    "strand": f.strand, "length": length, "reads": int(reads_mask.sum()),
                    "breadth": covered / length, "mean_depth": bases / length})
    return out


def format_gene_table(rows: Sequence[Dict[str, Any]], basis: str = "", max_rows: int = 30) -> str:
    """Plain-text table for a tooltip."""
    if not rows:
        return ""
    lines = [f"Genes ({len(rows)}){' - ' + basis if basis else ''}", "name            reads  breadth  depth"]
    for r in rows[:max_rows]:
        lines.append(f"{str(r['name'])[:14]:<14} {r['reads']:>6} {100 * r['breadth']:>7.0f}% {r['mean_depth']:>6.2f}x")
    if len(rows) > max_rows:
        lines.append(f"... {len(rows) - max_rows} more")
    return "\n".join(lines)


# ── run hook + CLI helper ────────────────────────────────────────────────────────────

def prefetch_for_fillet(fillet_path: str, settings: Optional[AnnotSettings] = None, *, mode: str = "all-shown",
                        taxa_arg: Any = None, offline: bool = False, dry_run: bool = False,
                        opener: Optional[Callable[[str, float], bytes]] = None, probe: bool = False,
                        api_key: Optional[str] = None, workers: int = 1,
                        clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep,
                        build_table: bool = True, progress: Optional[Callable] = None) -> Dict[str, Any]:
    """derive references -> pre-fetch -> (re)build the annotations table.  NEVER raises; returns
    {"summary": FetchSummary, "table": status string, "line": one-line summary, "source": ...}."""
    st = settings or settings_from_config(None)
    out: Dict[str, Any] = {"summary": FetchSummary(), "table": "not built", "source": "", "line": ""}
    try:
        refs, source = derive_references(fillet_path, mode=mode, per_taxon=st.per_taxon, min_direct=st.min_direct_reads,
                                         taxa_arg=taxa_arg)
        out["source"] = source
        if api_key is None:
            api_key = os.environ.get(st.api_key_env) or None
        if probe and not offline and not dry_run:
            ok, why = probe_network(5.0, opener, api_key)
            if not ok:
                offline = True
                out["probe"] = why
        summ = prefetch_annotations(refs, st.cache_path(), local_dirs=st.local_dirs, offline=offline, dry_run=dry_run,
                                    max_records=st.max_records, max_record_bp=st.max_record_bp, api_key=api_key,
                                    opener=opener, clock=clock, sleep=sleep, batch_size=st.batch_size, workers=workers,
                                    max_seconds=st.max_seconds, progress=progress)
        out["summary"] = summ
        if build_table and not dry_run:
            from . import gui_cache as gc
            rep = build_annotations_table(fillet_path, gc.BuildOptions(), settings=st, mode=mode, taxa_arg=taxa_arg,
                                          extra_params={"prefetch": summ.to_dict()})
            out["table"] = f"{rep.status}: {rep.message}"
        line = summ.line()
        if out.get("probe"):
            line += f" (network probe failed: {out['probe']})"
        out["line"] = line + ("; table " + out["table"] if build_table and not dry_run else "")
    except Exception as exc:                                         # pragma: no cover - belt and braces
        out["line"] = f"annotations: skipped ({type(exc).__name__}: {exc})"
        out["summary"].error = out["line"]
    return out


def hook_enabled(st: AnnotSettings) -> bool:
    return st.prefetch != "false" and os.environ.get("FILLET_NO_ANNOT_PREFETCH") != "1"
