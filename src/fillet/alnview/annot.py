"""Gene-annotation provider for the alignment viewer.

The GenBank flat-file feature parser below is adapted from PalaeoSCOPE
``genome_annotations.py`` (copyright Tyler J. Murchie, AGPL-3.0).  Fillet is also
AGPL-3.0 with the same copyright holder, so vendoring is licence-compatible (the
owner approved vendoring in the viewer plan, decision 2).  Only the dependency-free parsing core was
copied (header, FEATURES walk, location spans, origin-crossing pieces, intergenic
synthesis).  ``gene_knowledge.yml`` is NOT vendored in this phase.

Annotation files are read from an on-disk cache, one ``<accession>.gb`` per
record.  Nothing here touches the network.  Fetching is done by FlyGuide's
``extract_barcode_loci.py`` (see :func:`flyguide_fetch_command`), which writes
exactly that cache layout.
"""
from __future__ import annotations

import gzip
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional, Protocol

from .cache import LRU

_FEATURE_KEY_START = 5
_FEATURE_KEY_END = 20
_CONTENT_START = 21
_LOC_NUM_RE = re.compile(r"\d+")
_LOC_RANGE_RE = re.compile(r"(\d+)(?:\.\.[<>]?(\d+))?")
_REMOTE_PART_RE = re.compile(r"[A-Za-z][A-Za-z0-9_]*(?:\.\d+)?:[<>]?\d+(?:\.\.[<>]?\d+)?,?")
_FREE_TEXT_QUALIFIER_PREFIXES = ("/gene=", "/product=", "/note=")


@dataclass(frozen=True)
class AnnotationFeature:
    """1-based inclusive ``start``/``end``; strand 1/-1/None."""
    feature_type: str
    gene_name: str
    start: Optional[int]
    end: Optional[int]
    strand: Optional[int]
    segments: str = ""
    wraps: bool = False

    def pieces(self, length: Optional[int] = None) -> list[tuple[int, int]]:
        """Drawable (start, end) pieces; compound features give their exons, wrapping ones both ends."""
        if self.start is None or self.end is None:
            return []
        if self.segments:
            parts = []
            for tok in self.segments.split(";"):
                m = re.fullmatch(r"\s*(\d+)\.\.(\d+)\s*", tok)
                if m:
                    a, b = int(m.group(1)), int(m.group(2))
                    parts.append((min(a, b), max(a, b)))
            if parts:
                return sorted(parts)
        return [(self.start, self.end)]


@dataclass
class GenomeAnnotationRecord:
    accession: str
    organism: str
    length_bp: Optional[int]
    topology: Optional[str]
    status: str                  # OK / NO_FEATURES / PARSE_FAILED / NOT_CACHED
    note: str = ""
    features: list[AnnotationFeature] = field(default_factory=list)


def _parse_header(gb_text: str):
    accession = organism = topology = None
    length_bp = None
    for line in gb_text.splitlines():
        if line.startswith("LOCUS"):
            for p in line.split():
                pl = p.lower()
                if pl in ("circular", "linear"):
                    topology = pl
                elif length_bp is None and p.isdigit():
                    length_bp = int(p)
        elif line.startswith("VERSION"):
            parts = line.split()
            if len(parts) > 1:
                accession = parts[1].strip()
        elif organism is None and line.strip().startswith("ORGANISM"):
            parts = line.split(None, 1)
            if len(parts) > 1:
                organism = parts[1].strip()
        elif line.startswith("FEATURES"):
            break
    return accession, organism, length_bp, topology


def _iter_raw_features(gb_text: str) -> list[dict[str, Any]]:
    lines = gb_text.splitlines()
    start_idx = None
    for i, line in enumerate(lines):
        if line.startswith("FEATURES"):
            start_idx = i + 1
            break
    if start_idx is None:
        return []
    features: list[dict[str, Any]] = []
    current: Optional[dict[str, Any]] = None
    for line in lines[start_idx:]:
        if line.startswith("ORIGIN") or line.startswith("CONTIG") or line.strip() == "//":
            break
        is_new = (len(line) > _FEATURE_KEY_START and line[:_FEATURE_KEY_START] == " " * _FEATURE_KEY_START
                  and line[_FEATURE_KEY_START] != " ")
        if is_new:
            if current is not None:
                features.append(current)
            ftype = line[_FEATURE_KEY_START:_FEATURE_KEY_END].strip()
            loc = line[_CONTENT_START:] if len(line) > _CONTENT_START else ""
            current = {"type": ftype, "loc": loc, "quals": []}
            continue
        if current is None:
            continue
        content = line[_CONTENT_START:] if len(line) > _CONTENT_START else line.strip()
        stripped = content.strip()
        if stripped.startswith("/"):
            current["quals"].append(stripped)
        elif current["quals"]:
            if stripped and current["quals"][-1].startswith(_FREE_TEXT_QUALIFIER_PREFIXES):
                current["quals"][-1] += " " + stripped
            else:
                current["quals"][-1] += stripped
        else:
            current["loc"] += stripped
    if current is not None:
        features.append(current)
    return features


def _strip_remote_parts(loc: str) -> str:
    return _REMOTE_PART_RE.sub("", loc or "")


def _parse_location_span(loc: str):
    loc = _strip_remote_parts(loc)
    strand = -1 if "complement" in loc else 1
    nums = [int(n) for n in _LOC_NUM_RE.findall(loc)]
    if not nums:
        return None
    return (min(nums), max(nums), strand)


def _parse_location_segments(loc: str) -> str:
    segs = [(int(a), int(b) if b else int(a)) for a, b in _LOC_RANGE_RE.findall(_strip_remote_parts(loc))]
    if len(segs) < 2:
        return ""
    return ";".join(f"{a}..{b}" for a, b in segs)


def origin_spanning_pieces(segments: Optional[str], topology: Optional[str], length: Optional[int]):
    """Pieces of a feature crossing the origin of a circular record, else None."""
    if not segments or not length:
        return None
    parts = []
    for tok in segments.split(";"):
        m = re.fullmatch(r"\s*(\d+)\.\.(\d+)\s*", tok)
        if not m:
            return None
        a, b = int(m.group(1)), int(m.group(2))
        parts.append((min(a, b), max(a, b)))
    if len(parts) < 2:
        return None
    if not (any(b == length for _a, b in parts) and any(a == 1 for a, _b in parts)):
        return None
    return sorted(parts)


def _qualifier_value(quals: list[str], name: str) -> Optional[str]:
    pattern = re.compile(rf'^/{re.escape(name)}="([^"]*)"')
    for q in quals:
        m = pattern.match(q)
        if m:
            return m.group(1)
    return None


def _gene_name_for(quals: list[str]) -> str:
    return (_qualifier_value(quals, "gene") or _qualifier_value(quals, "product")
            or _qualifier_value(quals, "note") or "")


def _compute_intergenic_features(features: list[AnnotationFeature]) -> list[AnnotationFeature]:
    pieces: list[AnnotationFeature] = []
    for f in features:
        if f.feature_type != "gene" or f.start is None or f.end is None:
            continue
        wp = origin_spanning_pieces(f.segments, "circular", f.end) if f.wraps else None
        if wp:
            pieces.extend(AnnotationFeature("gene", f.gene_name, a, b, f.strand) for a, b in wp)
        else:
            pieces.append(f)
    genes = sorted(pieces, key=lambda f: f.start)
    out: list[AnnotationFeature] = []
    for a, b in zip(genes, genes[1:]):
        gs, ge = a.end + 1, b.start - 1
        if ge <= a.end or gs > ge:
            continue
        out.append(AnnotationFeature("intergenic", f"{a.gene_name}..{b.gene_name}", gs, ge, None))
    return out


def parse_genbank_text(gb_text: str) -> GenomeAnnotationRecord:
    accession, organism, length_bp, topology = _parse_header(gb_text)
    if "FEATURES" not in gb_text:
        return GenomeAnnotationRecord(accession or "", organism or "unknown", length_bp, topology,
                                      "PARSE_FAILED", "no FEATURES section found in GenBank text")
    features: list[AnnotationFeature] = []
    for rf in _iter_raw_features(gb_text):
        if rf["type"] == "source" or not rf["type"]:
            continue
        span = _parse_location_span(rf["loc"])
        start, end, strand = span if span is not None else (None, None, None)
        segments = _parse_location_segments(rf["loc"])
        wraps = origin_spanning_pieces(segments, topology, length_bp) is not None
        features.append(AnnotationFeature(rf["type"], _gene_name_for(rf["quals"]), start, end, strand,
                                          segments, wraps))
    if not features:
        return GenomeAnnotationRecord(accession or "", organism or "unknown", length_bp, topology,
                                      "NO_FEATURES", "record carries no non-source features")
    features.extend(_compute_intergenic_features(features))
    return GenomeAnnotationRecord(accession or "", organism or "unknown", length_bp, topology, "OK", "", features)


# ---------------------------------------------------------------------------
# Provider interface, cache directory logic, FlyGuide adapter
# ---------------------------------------------------------------------------

class AnnotationProvider(Protocol):
    def record(self, accession: str) -> GenomeAnnotationRecord: ...
    def features(self, accession: str, lo: int, hi: int) -> list[AnnotationFeature]: ...


def default_annotation_cache_dir() -> Path:
    env = os.environ.get("FILLET_ANNOT_CACHE")
    if env:
        return Path(env)
    return Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "fillet" / "annotations"


def _bare(accession: str) -> str:
    return accession.split("|")[0].strip()


class GenBankCacheProvider:
    """Reads pre-fetched GenBank files (``<acc>.gb`` or ``.gb.gz``) from a cache directory."""

    def __init__(self, cache_dir: Optional[str | Path] = None, extra_dirs: tuple = ()):
        self.cache_dir = Path(cache_dir) if cache_dir else default_annotation_cache_dir()
        self.extra_dirs = tuple(Path(d) for d in extra_dirs)
        self._records = LRU(32)

    def path_for(self, accession: str) -> Optional[Path]:
        acc = _bare(accession)
        stems = [acc]
        if "." in acc:
            stems.append(acc.rsplit(".", 1)[0])
        for d in (self.cache_dir, *self.extra_dirs):
            for stem in stems:
                for suffix in (".gb", ".gbk", ".gb.gz"):
                    p = d / f"{stem}{suffix}"
                    if p.is_file():
                        return p
        return None

    def is_cached(self, accession: str) -> bool:
        return self.path_for(accession) is not None

    def forget(self, accession: str) -> None:
        """Drop the parsed record so a freshly fetched file is re-read."""
        self._records.put(_bare(accession), None)
        with self._records._lock:
            self._records._d.pop(_bare(accession), None)

    def missing(self, accessions) -> list[str]:
        return [a for a in accessions if not self.is_cached(a)]

    def record(self, accession: str) -> GenomeAnnotationRecord:
        acc = _bare(accession)
        rec = self._records.get(acc)
        if rec is not None:
            return rec
        p = self.path_for(acc)
        if p is None:
            rec = GenomeAnnotationRecord(acc, "unknown", None, None, "NOT_CACHED",
                                         "no cached GenBank file; fetch with FlyGuide first")
        else:
            try:
                opener = gzip.open if p.suffix == ".gz" else open
                with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
                    rec = parse_genbank_text(fh.read())
            except (OSError, EOFError) as exc:
                rec = GenomeAnnotationRecord(acc, "unknown", None, None, "PARSE_FAILED", str(exc))
        self._records.put(acc, rec)
        return rec

    def features(self, accession: str, lo: int, hi: int) -> list[AnnotationFeature]:
        """Features overlapping the 0-based half-open window [lo, hi) (pieces considered)."""
        rec = self.record(accession)
        out = []
        for f in rec.features:
            for a, b in f.pieces(rec.length_bp):
                if a - 1 < hi and b > lo:
                    out.append(f)
                    break
        return sorted(out, key=lambda f: (f.start or 0, f.end or 0))


EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
MAX_EFETCH_BYTES = 150_000_000       # refuse records bigger than this (whole nuclear chromosomes)


def efetch_url(accession: str, email: Optional[str] = None) -> str:
    """The exact efetch URL for the full GenBank record with features (shown to the user BEFORE any download)."""
    q = f"?db=nuccore&id={_bare(accession)}&rettype=gbwithparts&retmode=text&tool=fillet"
    if email:
        q += f"&email={email}"
    return EFETCH_URL + q


def estimate_genbank_bytes(length_bp: Optional[int]) -> Optional[int]:
    """Rough size of a GenBank flat file: ~1.25 bytes per base for ORIGIN plus feature text (organelles ~70 kB)."""
    if not length_bp:
        return None
    return int(length_bp * 1.25 + 8000 + min(length_bp * 0.3, 4_000_000))


def fetch_genbank(accession: str, cache_dir: Optional[str | Path] = None, *, timeout: float = 30.0,
                  email: Optional[str] = None, opener=None, max_bytes: int = MAX_EFETCH_BYTES) -> Path:
    """Download one GenBank record via NCBI efetch into the annotation cache (``<cache>/<acc>.gb``).

    Called ONLY from an explicit user action; never automatically.  Raises ``RuntimeError`` with a readable message on
    any failure (no network, HTTP error, oversize, not a GenBank record).  *opener* is injectable for tests
    (callable ``(url, timeout) -> bytes``)."""
    acc = _bare(accession)
    cache = Path(cache_dir) if cache_dir else default_annotation_cache_dir()
    url = efetch_url(acc, email)
    try:
        if opener is not None:
            data = opener(url, timeout)
        else:
            import urllib.request
            req = urllib.request.Request(url, headers={"User-Agent": "Fillet-alignment-window"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:      # noqa: S310 (fixed https NCBI host)
                data = resp.read(max_bytes + 1)
    except Exception as exc:
        raise RuntimeError(f"could not download {acc} from NCBI ({type(exc).__name__}: {exc}). "
                           "Check the network connection, or fetch it with FlyGuide on a connected machine.") from exc
    if len(data) > max_bytes:
        raise RuntimeError(f"{acc}: the record is larger than {max_bytes / 1e6:.0f} MB; not stored")
    text = data.decode("utf-8", errors="replace")
    if "LOCUS" not in text[:2000] or "FEATURES" not in text:
        raise RuntimeError(f"{acc}: NCBI did not return a GenBank record with features "
                           f"({text[:120].strip()!r})")
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"{acc}.gb"
    tmp = cache / f".{acc}.gb.part"
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(out)
    return out


FLYGUIDE_SCRIPT = Path.home() / "software" / "TackleBox" / "FlyGuide" / "extract_barcode_loci.py"


def flyguide_available() -> bool:
    return FLYGUIDE_SCRIPT.is_file()


def flyguide_fetch_command(accessions: list[str], cache_dir: str | Path, out_dir: str | Path,
                           flyguide_dir: str | Path, *, email: Optional[str] = None,
                           api_key: Optional[str] = None, delay: float = 0.4) -> list[str]:
    """argv that makes FlyGuide fetch annotated GenBank files into *cache_dir*.

    FlyGuide has no ``flyguide`` executable on PATH for this; the fetcher is
    ``FlyGuide/extract_barcode_loci.py``.  It does one ``efetch rettype=gbwithparts``
    per accession, sleeps ``delay`` s between calls, skips accessions already
    cached as ``<cache_dir>/<accession>.gb`` and writes its own barcode-locus
    byproducts into *out_dir* (ignored here).  This function only BUILDS the command.
    """
    cmd = [sys.executable, str(Path(flyguide_dir) / "extract_barcode_loci.py"),
           "--accessions", *[_bare(a) for a in accessions],
           "--out-dir", str(out_dir), "--cache-dir", str(cache_dir), "--delay", str(delay)]
    if email:
        cmd += ["--email", email]
    if api_key:
        cmd += ["--api-key", api_key]
    return cmd
