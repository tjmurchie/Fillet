from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple, TypedDict
import csv
import gzip


def open_text(path: str | Path):
    path = str(path)
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def _bare_accession(subject_id: str) -> str:
    """Return the bare accession from a hit's subject id.

    LAST/BLAST subject names carry the ``>accession|taxid:NNN`` header suffix
    written when the reference DB is built. ``BarcodeIndex``, ``OrganelleRefIndex``,
    and the uniqueness index are all keyed by the bare accession, so the suffix
    MUST be stripped before any exact-match lookup against them — otherwise every
    lookup misses and the associated weight silently falls back to its 1.0
    default. Lives here (not in relic_lca.py or organelle_locus.py) so every
    caller across modules shares one definition and can't drift apart.
    """
    return subject_id.split("|taxid:", 1)[0] if "|taxid:" in subject_id else subject_id


@dataclass
class Hit:
    read_id: str
    subject_id: str
    taxid: str
    bitscore: float
    evalue: float
    pident: float
    aln_len: int
    qstart: Optional[int] = None
    qend: Optional[int] = None
    qlen: Optional[int] = None
    qcov: Optional[float] = None
    sstart: Optional[int] = None
    send: Optional[int] = None
    slen: Optional[int] = None
    sample_id: Optional[str] = None
    subject_name: Optional[str] = None
    mismatch: Optional[int] = None
    gapopen: Optional[int] = None
    qseq: Optional[str] = None
    sseq: Optional[str] = None
    btop: Optional[str] = None
    sstrand: Optional[str] = None
    raw: Optional[List[str]] = None
    # The QUERY's own alignment strand ("+"/"-"): for a LAST-MAF-sourced hit, this is
    # LAST's own q_strand (whether the read had to be reverse-complemented to align) --
    # deliberately NOT the same thing as `sstrand` above, which for LAST hits is
    # populated from the *reference*'s MAF strand field (virtually always "+" for a
    # lastdb-built index) and therefore carries no query-orientation information at all.
    # None for BLAST-tabular-sourced hits (iter_blast_hits never sets this -- that path's
    # qseq/sseq are always already query-plus-normalized by BLAST itself, and its own
    # `sstrand` field IS the real strand flag there). Populated only by
    # iter_last_maf_hits; used by fillet.damage_recovery to determine which direction to
    # walk the reference for soft-clip flank recovery (RELIC-LCA holistic-fix, Cluster 3).
    query_strand: Optional[str] = None
    # Per-alignment uniqueness weight (set by LcaScorer when a uniqueness index is loaded).
    # 1.0 = fully unique k-mers (no downweighting); ~0.001 = conserved locus shared by many taxa.
    uniqueness_weight: float = 1.0
    # Per-alignment barcode-locus weight (set by RelicLCAClassifier when a BarcodeIndex is loaded).
    # 1.0 = not a barcode locus; barcode_locus_weight (e.g. 0.05) = known barcode marker.
    barcode_weight: float = 1.0
    # Barcode locus type matched for this hit's reference (e.g. "rbcL", "matK"), or ""
    # if the reference is not a known barcode marker. Set alongside barcode_weight.
    locus_type: str = ""

    @property
    def query_coverage(self) -> Optional[float]:
        if self.qcov is not None:
            return self.qcov
        if self.qlen and self.qstart is not None and self.qend is not None and self.qlen > 0:
            return min(1.0, (abs(self.qend - self.qstart) + 1) / self.qlen)
        return None

    @property
    def subject_interval(self) -> Optional[Tuple[int, int]]:
        if self.sstart is None or self.send is None:
            return None
        a, b = int(self.sstart), int(self.send)
        return (min(a, b), max(a, b))


BLAST_STANDARD = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore"
]


def parse_columns(columns: str | Sequence[str] | None) -> List[str]:
    if columns is None:
        # Backward compatible with the original 14-column alpha layout, while also
        # accepting Fillet v0.2 inspection columns appended after sscinames.
        return [
            "qseqid", "saccver", "pident", "length", "mismatch", "gapopen",
            "qstart", "qend", "sstart", "send", "evalue", "bitscore",
            "staxids", "sscinames", "qlen", "qcovhsp", "slen", "qseq", "sseq",
            "stitle", "btop", "sstrand",
        ]
    if isinstance(columns, str):
        return [c.strip() for c in columns.replace(",", " ").split() if c.strip()]
    return list(columns)


_TAXID_PLACEHOLDERS = {"N/A", "NA", "0", "-"}


def first_taxid(raw: str | None) -> Optional[str]:
    if raw is None:
        return None
    raw = str(raw).strip()
    if not raw:
        return None
    for part in raw.replace(";", ",").split(","):
        part = part.strip()
        if part and part not in _TAXID_PLACEHOLDERS:
            return part
    return None


def all_taxids(raw: str | None) -> List[str]:
    """Extract all taxids from a semicolon/comma-separated BLAST staxids string.

    Returns an empty list if the value is missing or invalid.
    Used when a BLAST subject maps to multiple taxa (e.g. shared sequences).
    """
    if raw is None:
        return []
    raw = str(raw).strip()
    if not raw:
        return []
    parts = raw.replace(";", ",").split(",")
    return [p.strip() for p in parts if p.strip() and p.strip() not in _TAXID_PLACEHOLDERS]


def read_fasta_lengths(path: str | Path | None) -> Dict[str, int]:
    return {k: len(v) for k, v in read_fasta_records(path).items()}


def read_fasta_records(path: str | Path | None, max_records: Optional[int] = None) -> Dict[str, str]:
    if not path:
        return {}
    records: Dict[str, str] = {}
    cur: Optional[str] = None
    chunks: List[str] = []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    records[cur] = "".join(chunks)
                    if max_records is not None and len(records) >= max_records:
                        return records
                cur = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if cur is not None and (max_records is None or len(records) < max_records):
        records[cur] = "".join(chunks)
    return records


def read_fasta_records_multi(path: str | Path | None, max_records: Optional[int] = None) -> Dict[str, List[str]]:
    """Like :func:`read_fasta_records`, but preserves EVERY record under a
    given header rather than keeping only the last-parsed one.

    ART/gargammel-simulated reads can legitimately emit the SAME coordinate-
    derived header for multiple distinct physical reads (independently-
    resampled sequencing errors on PCR duplicates of one fragment) -- a plain
    ``{header: seq}`` dict silently collapses those down to whichever record
    was parsed last, corrupting any downstream consumer that expects the
    sequence for a *specific* physical read rather than "some read with this
    header" (see :func:`fillet.relic_lca.RelicLCAClassifier.classify_groups`,
    which consumes this list-valued mapping in file order so each colliding
    physical read gets its own correct sequence instead of all of them
    silently sharing one). Real (non-simulated) sequencer read names don't
    collide, so this only ever matters for simulated benchmark data.

    *max_records* counts DISTINCT headers, matching :func:`read_fasta_records`'s
    own contract, not total records seen.
    """
    if not path:
        return {}
    records: Dict[str, List[str]] = {}
    cur: Optional[str] = None
    chunks: List[str] = []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    records.setdefault(cur, []).append("".join(chunks))
                    if max_records is not None and len(records) >= max_records:
                        return records
                cur = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if cur is not None:
        records.setdefault(cur, []).append("".join(chunks))
    return records


def read_acc2taxid(path: str | Path | None) -> Dict[str, str]:
    if not path:
        return {}
    mapping: Dict[str, str] = {}
    with open_text(path) as fh:
        first = True
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                parts = line.strip().split()
            if len(parts) < 2:
                continue
            if first and any(x.lower() in {"accession", "acc", "taxid", "tax_id"} for x in parts[:2]):
                first = False
                continue
            first = False
            acc, tax = parts[0], parts[1]
            mapping[acc] = tax
            if "." in acc:
                mapping.setdefault(acc.split(".", 1)[0], tax)
    return mapping


def _float(x: str | None, default: float = 0.0) -> float:
    try:
        if x is None or x == "":
            return default
        return float(x)
    except Exception:
        return default


def _int(x: str | None, default: Optional[int] = None) -> Optional[int]:
    try:
        if x is None or x == "":
            return default
        return int(float(x))
    except Exception:
        return default


def iter_blast_hits(
    path: str | Path,
    columns: str | Sequence[str] | None = None,
    acc2taxid: Optional[Dict[str, str]] = None,
    query_lengths: Optional[Dict[str, int]] = None,
    sample_id: Optional[str] = None,
    delimiter: str = "\t",
    expand_multi_taxids: bool = True,
) -> Iterator[Hit]:
    """Iterate over BLAST/LAST tabular alignment hits.

    Parameters
    ----------
    expand_multi_taxids:
        When True (default), a single alignment row that carries multiple
        semicolon-separated staxids (e.g. from a shared/multi-species sequence)
        yields one Hit per taxid.  This ensures RELIC-LCA considers all valid
        taxonomic paths rather than discarding them by taking only the first taxid.
    """
    cols = parse_columns(columns)
    idx = {c: i for i, c in enumerate(cols)}
    acc2taxid = acc2taxid or {}
    query_lengths = query_lengths or {}

    def val(parts: List[str], *names: str) -> Optional[str]:
        for name in names:
            i = idx.get(name)
            if i is not None and i < len(parts):
                return parts[i]
        return None

    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split(delimiter)
            if len(parts) < min(12, len(cols)):
                continue
            read_id = val(parts, "qseqid", "query", "read_id") or parts[0]
            subject_id = val(parts, "saccver", "sseqid", "subject", "acc") or (parts[1] if len(parts) > 1 else "")
            raw_tax = val(parts, "staxids", "taxid", "tax_id")
            # Resolve taxid(s) — prefer staxids column, fall back to acc2taxid lookup
            fallback_taxid = acc2taxid.get(subject_id) or acc2taxid.get(subject_id.split(".", 1)[0])
            if expand_multi_taxids:
                taxid_list = all_taxids(raw_tax)
                if not taxid_list and fallback_taxid:
                    taxid_list = [fallback_taxid]
            else:
                tid = first_taxid(raw_tax) or fallback_taxid
                taxid_list = [tid] if tid else []
            if not taxid_list:
                continue
            pident = _float(val(parts, "pident"), 0.0)
            aln_len = _int(val(parts, "length", "aln_len"), 0) or 0
            mismatch = _int(val(parts, "mismatch"), None)
            gapopen = _int(val(parts, "gapopen"), None)
            qstart = _int(val(parts, "qstart"), None)
            qend = _int(val(parts, "qend"), None)
            sstart = _int(val(parts, "sstart"), None)
            send = _int(val(parts, "send"), None)
            slen = _int(val(parts, "slen", "subject_len"), None)
            qlen = _int(val(parts, "qlen", "query_len"), None) or query_lengths.get(read_id)
            qcov_raw = val(parts, "qcovhsp", "qcov", "qcovs")
            qcov = None
            if qcov_raw is not None:
                qcov = _float(qcov_raw, 0.0)
                if qcov > 1.0:
                    qcov = qcov / 100.0
            elif qlen and qstart is not None and qend is not None:
                qcov = min(1.0, (abs(qend - qstart) + 1) / max(1, qlen))
            evalue = _float(val(parts, "evalue"), 999.0)
            bitscore = _float(val(parts, "bitscore", "score"), 0.0)
            common_kwargs = dict(
                read_id=read_id,
                subject_id=subject_id,
                bitscore=bitscore,
                evalue=evalue,
                pident=pident,
                aln_len=aln_len,
                qstart=qstart,
                qend=qend,
                qlen=qlen,
                qcov=qcov,
                sstart=sstart,
                send=send,
                slen=slen,
                sample_id=sample_id,
                subject_name=val(parts, "stitle", "subject_title", "sscinames", "subject_name", "name"),
                mismatch=mismatch,
                gapopen=gapopen,
                qseq=val(parts, "qseq"),
                sseq=val(parts, "sseq"),
                btop=val(parts, "btop", "BTOP"),
                sstrand=val(parts, "sstrand", "strand"),
                raw=parts,
            )
            for taxid in taxid_list:
                yield Hit(taxid=str(taxid), **common_kwargs)


def _parse_taxid_from_last_name(name: str) -> Optional[str]:
    """Extract taxid from a LAST subject name.

    Handles the ``>accession|taxid:12345`` header format written by
    :func:`fillet.builddb.extract_sequences_blastdbcmd`.  Falls back to
    ``None`` if no taxid token is present.
    """
    if "|taxid:" in name:
        try:
            return name.split("|taxid:", 1)[1].split("|")[0].strip()
        except Exception:
            pass
    return None


def _pident_from_alignment(qseq: str, sseq: str) -> Tuple[float, int, int]:
    """Compute percent identity, alignment length and mismatch count.

    Parameters
    ----------
    qseq, sseq:
        Aligned query and subject strings (same length, gaps as ``'-'``).

    Returns
    -------
    (pident, aln_len, mismatches)
        *pident* = matches / aln_len × 100 (range 0–100).
        *aln_len* = total alignment columns including gap columns.
        *mismatches* = non-gap positions where characters differ.
    """
    assert len(qseq) == len(sseq), "Alignment strings must have equal length"
    aln_len = len(qseq)
    matches = 0
    mismatches = 0
    for q, s in zip(qseq, sseq):
        if q == "-" or s == "-":
            continue
        if q.upper() == s.upper():
            matches += 1
        else:
            mismatches += 1
    pident = matches / max(1, aln_len) * 100.0
    return pident, aln_len, mismatches


def _parse_maf_s_line(line: str):
    """Parse a MAF ``s`` line into its seven fields.

    MAF ``s`` line format::

        s  name  start  size  strand  srcSize  text

    All fields are whitespace-separated.  Returns a tuple::

        (name, start, size, strand, src_size, text)

    where *start*, *size*, and *src_size* are integers.

    Raises
    ------
    ValueError
        If the line does not have the expected number of fields.
    """
    parts = line.split()
    if len(parts) != 7 or parts[0] != "s":
        raise ValueError(f"Malformed MAF s-line: {line!r}")
    name = parts[1]
    start = int(parts[2])
    size = int(parts[3])
    strand = parts[4]
    src_size = int(parts[5])
    text = parts[6]
    return name, start, size, strand, src_size, text


_COMPLEMENT_TABLE = str.maketrans(
    "ACGTUNRYSWKMBDHVacgtunryswkmbdhv-",
    "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb-",
)


def _reverse_complement(seq: str) -> str:
    """Reverse-complement an aligned sequence string (gap char ``'-'`` passes
    through unchanged, standard IUPAC ambiguity codes handled, case preserved).
    """
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def _maf_coords_to_blast(start: int, size: int, strand: str, src_size: int):
    """Convert 0-based LAST/MAF half-open coords to 1-based BLAST closed coords.

    LAST stores coordinates from the 5′ end of the *plus* strand regardless of
    the hit strand.  For a minus-strand alignment the stored *start* is the
    distance from the plus-strand 5′ end; the actual minus-strand position is
    computed by mirroring against the sequence length.

    Parameters
    ----------
    start:
        0-based start from the MAF ``s`` line.
    size:
        Aligned length (excluding gap characters) from the MAF ``s`` line.
    strand:
        ``'+'`` or ``'-'``.
    src_size:
        Full sequence length from the MAF ``s`` line.

    Returns
    -------
    (start_1b, end_1b)
        1-based closed interval, always with start_1b ≤ end_1b.
    """
    if strand == "+":
        start_1b = start + 1
        end_1b = start + size
    else:
        # LAST convention: for minus strand, start is from the + strand.
        # The actual plus-strand interval is [start, start+size).
        # Converted to minus-strand 1-based: flip around sequence length.
        end_1b = src_size - start          # mirror of 0-based start → 1-based end
        start_1b = src_size - start - size + 1  # mirror of 0-based end → 1-based start
    return start_1b, end_1b


def iter_last_maf_hits(
    path: str | Path,
    *,
    acc2taxid: Optional[Dict[str, str]] = None,
    query_lengths: Optional[Dict[str, int]] = None,
    sample_id: Optional[str] = None,
    max_hits_per_read: int = 0,
    min_score: float = 0.0,
    last_score_to_bitscore_scale: float = 1.0,
    expand_multi_taxids: bool = True,
) -> Iterator[Hit]:
    """Parse LAST MAF-format output into :class:`Hit` objects.

    Reads the output of ``lastal -f MAF …`` and emits one :class:`Hit` per
    alignment block (or multiple hits when a subject name resolves to several
    taxids via semicolons and *expand_multi_taxids* is True).

    MAF block structure::

        a score=NNN EG2=X E=X
        s subj_name   sstart  saln_len  sstrand  sseqlen  salignment
        s query_name  qstart  qaln_len  qstrand  qseqlen  qalignment

    LAST always writes the database (reference) sequence first and the query
    (read) sequence second — the reverse of what one might expect.

    Alignment blocks are separated by blank lines.  Lines beginning with ``#``
    are comment/header lines and are skipped.

    Coordinate conversion
    ---------------------
    LAST uses 0-based half-open intervals measured from the plus-strand 5′ end.
    This function converts them to 1-based closed intervals (BLAST convention).
    For minus-strand subject hits the start/end are flipped so that
    ``sstart ≤ send`` always holds (matching BLAST's ``sstrand`` behaviour).

    Taxid resolution
    ----------------
    The function first tries to extract a taxid from the subject name using
    the ``|taxid:XXXX`` token written by
    :func:`fillet.builddb.extract_sequences_blastdbcmd`.  If that fails it
    falls back to the *acc2taxid* dict keyed by the bare accession (without
    version suffix).  Alignments without any resolvable taxid are skipped.

    Parameters
    ----------
    path:
        Path to a LAST MAF output file.  May be gzip-compressed (``.gz``).
    acc2taxid:
        Optional ``{accession: taxid}`` lookup used as a fallback when the
        subject name does not contain a ``|taxid:`` token.
    query_lengths:
        Optional ``{read_id: length}`` dict for computing ``qcov`` when the
        query length is not available from the MAF block.
    sample_id:
        Value to populate :attr:`Hit.sample_id` on every emitted hit.
    max_hits_per_read:
        Maximum number of hits to emit per read (0 = no limit).  Hits are
        counted in file order; the limit is applied after taxid expansion.
    min_score:
        Minimum raw LAST score (before bitscore scaling).  Blocks with a
        lower score are skipped entirely.
    last_score_to_bitscore_scale:
        Multiply the raw LAST score by this factor to obtain an approximate
        bitscore stored in :attr:`Hit.bitscore`.  Default 1.0 (raw score).
    expand_multi_taxids:
        When True, a subject taxid string containing multiple semicolon-
        separated values yields one :class:`Hit` per taxid (mirroring the
        behaviour of :func:`iter_blast_hits`).

    Yields
    ------
    Hit
        One per alignment block (or per taxid if *expand_multi_taxids*).
    """
    acc2taxid = acc2taxid or {}
    query_lengths = query_lengths or {}
    read_hit_counts: Dict[str, int] = {}

    # --- state machine variables ---
    a_line: Optional[str] = None   # the 'a score=...' line for current block
    s_lines: List[str] = []        # accumulated 's' lines for current block

    def _process_block(a_ln: str, s_lns: List[str]) -> Iterator[Hit]:
        """Yield Hit(s) from a completed MAF alignment block."""
        if len(s_lns) < 2:
            return  # incomplete block (e.g. unmapped query)

        # Parse 'a' line: score and optional E-value
        score = 0.0
        evalue = 999.0
        for token in a_ln.split():
            if token.startswith("score="):
                try:
                    score = float(token[6:])
                except ValueError:
                    pass
            elif token.startswith("E="):
                try:
                    evalue = float(token[2:])
                except ValueError:
                    pass
            elif token.startswith("EG2="):
                pass  # ignore EG2 (expected per sq-giga); use E= for evalue

        if score < min_score:
            return

        # LAST outputs reference (subject/DB) first, query second.
        try:
            s_name, s_start, s_size, s_strand, s_src_size, s_text = _parse_maf_s_line(s_lns[0])
            q_name, q_start, q_size, q_strand, q_src_size, q_text = _parse_maf_s_line(s_lns[1])
        except (ValueError, IndexError):
            return  # malformed block — skip silently

        if len(s_text) != len(q_text):
            # A truncated/corrupted MAF file (e.g. a lastal process killed
            # mid-write) can leave a final block whose two 's' lines each
            # still parse as valid 7-field lines (so the guard above doesn't
            # catch it) but whose trailing alignment-text fields differ in
            # length -- _pident_from_alignment() below asserts on that and
            # would otherwise crash the entire generator instead of skipping
            # just this one bad block, same as every other malformed-block
            # case in this function.
            return

        # LAST prints the alignment text in whatever orientation it actually aligned
        # (q_strand records which). _maf_coords_to_blast() below already mirrors
        # qstart/qend into plus-strand (original-read) coordinates regardless of
        # strand, but the raw q_text/s_text were, until this fix, stored verbatim --
        # i.e. still in minus-strand orientation for a "-" query, disagreeing with
        # the now-plus-strand qstart/qend. That mismatch meant qseq[:n]/qseq[-n:]
        # (relic_lca.py's 5'/3' terminal-damage windows) read the WRONG end of the
        # read for every minus-strand hit -- confirmed on real data to swap 5' C->T
        # and 3' G->A signal completely, on ~half of all hits (qstrand is roughly
        # 50/50). Reverse-complementing BOTH strings together (not qseq alone)
        # keeps them column-registered -- flipping only one half of a pairwise
        # alignment would turn real base-pairing into nonsense.
        if q_strand == "-":
            q_text = _reverse_complement(q_text)
            s_text = _reverse_complement(s_text)

        # --- taxid resolution ---
        raw_taxid = _parse_taxid_from_last_name(s_name)
        if raw_taxid is None:
            # Try acc2taxid fallback using bare accession
            bare_acc = s_name.split("|")[0].split(".")[0]
            raw_taxid = acc2taxid.get(s_name) or acc2taxid.get(bare_acc)

        if expand_multi_taxids:
            taxid_list = all_taxids(raw_taxid)
            if not taxid_list:
                return
        else:
            tid = first_taxid(raw_taxid)
            if not tid:
                return
            taxid_list = [tid]

        # --- coordinate conversion ---
        q_start_1b, q_end_1b = _maf_coords_to_blast(q_start, q_size, q_strand, q_src_size)
        s_start_1b, s_end_1b = _maf_coords_to_blast(s_start, s_size, s_strand, s_src_size)

        # --- alignment metrics ---
        pident, aln_len, mismatches = _pident_from_alignment(q_text, s_text)
        bitscore = score * last_score_to_bitscore_scale

        # --- query coverage ---
        qlen = q_src_size or query_lengths.get(q_name)
        qcov: Optional[float] = None
        if qlen and qlen > 0:
            qcov = min(1.0, q_size / qlen)

        common_kwargs: Dict = dict(
            read_id=q_name,
            subject_id=s_name,
            bitscore=bitscore,
            evalue=evalue,
            pident=pident,
            aln_len=aln_len,
            qstart=q_start_1b,
            qend=q_end_1b,
            qlen=qlen,
            qcov=qcov,
            sstart=s_start_1b,
            send=s_end_1b,
            slen=s_src_size,
            sample_id=sample_id,
            subject_name=s_name,
            mismatch=mismatches,
            gapopen=None,    # MAF doesn't report gap-open count directly
            qseq=q_text,
            sseq=s_text,
            btop=None,
            sstrand=s_strand,
            raw=None,
            query_strand=q_strand,
        )

        for taxid in taxid_list:
            # max_hits_per_read guard
            if max_hits_per_read > 0:
                count = read_hit_counts.get(q_name, 0)
                if count >= max_hits_per_read:
                    return
                read_hit_counts[q_name] = count + 1
            yield Hit(taxid=str(taxid), **common_kwargs)

    # --- main parsing loop ---
    with open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\n")

            if line.startswith("#"):
                # Comment / header line — flush current block if any
                if a_line is not None and s_lines:
                    yield from _process_block(a_line, s_lines)
                    a_line = None
                    s_lines = []
                continue

            if line.startswith("a ") or line == "a":
                # New alignment block — flush the previous one first
                if a_line is not None and s_lines:
                    yield from _process_block(a_line, s_lines)
                a_line = line
                s_lines = []

            elif line.startswith("s "):
                if a_line is not None:
                    s_lines.append(line)

            elif not line.strip():
                # Blank line — flush current block
                if a_line is not None and s_lines:
                    yield from _process_block(a_line, s_lines)
                    a_line = None
                    s_lines = []
            # Other line types (q, p, i, c for quality/probability/info/counts)
            # are silently ignored.

    # Flush the final block (file may not end with a blank line)
    if a_line is not None and s_lines:
        yield from _process_block(a_line, s_lines)


def iter_maf_query_ids(path: str | Path) -> Iterator[str]:
    """Yield the query (read) id of every alignment block in a LAST MAF file.

    Mirrors :func:`iter_last_maf_hits`'s block-boundary state machine exactly
    (so it agrees on the same alignment blocks) but skips taxid resolution
    and Hit construction entirely -- this exists purely to cheaply answer
    "how many distinct reads got at least one LAST alignment block at all"
    for the reconciliation invariant (read_fate.reconcile_counts), on
    potentially multi-GB MAF files. A read whose only blocks have an
    unresolvable taxid still counts here -- that is a distinct, finer gap
    tracked separately (see iter_last_maf_hits's taxid-skip behaviour).
    """
    have_block = False
    s_lines: List[str] = []

    def _query_id() -> Optional[str]:
        if len(s_lines) < 2:
            return None
        parts = s_lines[1].split()
        return parts[1] if len(parts) == 7 else None

    with open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\n")
            if line.startswith("#"):
                if have_block:
                    qid = _query_id()
                    if qid:
                        yield qid
                have_block = False
                s_lines = []
            elif line.startswith("a ") or line == "a":
                if have_block:
                    qid = _query_id()
                    if qid:
                        yield qid
                have_block = True
                s_lines = []
            elif line.startswith("s "):
                if have_block:
                    s_lines.append(line)
            elif not line.strip():
                if have_block:
                    qid = _query_id()
                    if qid:
                        yield qid
                have_block = False
                s_lines = []
    if have_block:
        qid = _query_id()
        if qid:
            yield qid


def group_hits_by_read(hits: Iterable[Hit]) -> Iterator[Tuple[str, List[Hit]]]:
    cur_id: Optional[str] = None
    buf: List[Hit] = []
    for h in hits:
        if cur_id is None:
            cur_id = h.read_id
            buf = [h]
        elif h.read_id == cur_id:
            buf.append(h)
        else:
            yield cur_id, buf
            cur_id = h.read_id
            buf = [h]
    if cur_id is not None:
        yield cur_id, buf


def _read_table(path: str | Path) -> List[Dict[str, str]]:
    path = Path(path)
    rows: List[Dict[str, str]] = []
    if path.suffix.lower() in {".xlsx", ".xlsm"}:
        try:
            from openpyxl import load_workbook  # type: ignore
        except ImportError as e:
            raise RuntimeError("Install Fillet with [xlsx] or install openpyxl to read Excel sample sheets") from e
        wb = load_workbook(path, data_only=True)
        ws = wb.active
        header = [str(c.value).strip() if c.value is not None else "" for c in next(ws.iter_rows(min_row=1, max_row=1))[0:]]
        for r in ws.iter_rows(min_row=2, values_only=True):
            rows.append({header[i]: ("" if v is None else str(v)) for i, v in enumerate(r) if i < len(header) and header[i]})
    else:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            first = sample.splitlines()[0] if sample.splitlines() else ""
            delim = "\t" if "\t" in first else ","
            reader = csv.DictReader(fh, delimiter=delim)
            rows = [dict(r) for r in reader]
    return rows


def read_sample_sheet(path: str | Path | None) -> Dict[str, Dict[str, str]]:
    """Read CSV/TSV/XLSX sample metadata.

    Expected but flexible columns: sample_id, role/type/control_type, group.
    role values can include sample, negative, positive, environmental.
    """
    if not path:
        return {}
    out: Dict[str, Dict[str, str]] = {}
    for row in _read_table(path):
        sid = row.get("sample_id") or row.get("sample") or row.get("library") or row.get("library_id") or row.get("id")
        if sid:
            out[str(sid)] = {str(k): str(v) for k, v in row.items() if k is not None}
    return out


def read_regional_taxa(path: str | Path | None) -> Dict[str, Dict[str, str]]:
    """Read optional regional/ecological priors TSV/CSV/XLSX.

    Columns: taxid or scientific_name/name, status/presence, habitat, weight, notes.
    Keys are duplicated by taxid and scientific name so either can match.

    IMPORTANT: rows whose ``plausibility_category`` starts with "implausible"
    (e.g. "implausible_decoy_congener", a curator's deliberate flag for a known
    confusor/decoy taxon) are KEPT here, not filtered out -- this dict has two
    independent consumers with OPPOSITE needs for exactly these rows:
    - RelicLCAClassifier._regional_prior() (relic_lca.py) reads each matched
      row's numeric ``weight`` directly and applies it as a continuous per-hit
      score multiplier (``score *= weight ** w_regional``) -- an implausible
      row's deliberately LOW weight (e.g. 0.30-0.40) IS the intended downweight
      signal here, so it must stay in this dict for that mechanism to work.
    - summarize_assignments()'s boolean ``eco_support`` flag (relic_lca.py)
      must NOT treat an implausible_* row as evidence of regional presence --
      that check belongs at eco_support's own computation site (it inspects
      the matched row's plausibility_category itself), not here. Filtering
      implausible_* rows out of this function would silently break
      _regional_prior()'s downweighting for every decoy congener, since that
      mechanism depends on these rows remaining in the returned dict.
    """
    if not path:
        return {}
    out: Dict[str, Dict[str, str]] = {}
    for row in _read_table(path):
        norm = {str(k): ("" if v is None else str(v)) for k, v in row.items() if k is not None}
        keys = [norm.get("taxid"), norm.get("tax_id"), norm.get("scientific_name"), norm.get("name"), norm.get("taxon")]
        for k in keys:
            if k:
                out[str(k)] = norm
    return out


def read_support_table(path: str | Path | None) -> "set[str]":
    """Read a taxid/name support table (palynology, fossil, etc.) returning a set of identifiers.

    Accepts TSV/CSV/XLSX with a ``taxid``, ``tax_id``, ``name``, or ``scientific_name`` column,
    or a plain text file with one taxid/name per line.
    """
    return read_contaminants(path)


def read_contaminants(path: str | Path | None) -> "set[str]":
    """Read a contaminants list and return a set of taxids.

    Accepts:
    - Plain text: one taxid or name per line, # comments ignored
    - TSV/CSV/XLSX: column named ``taxid``, ``tax_id``, ``name``, or ``scientific_name``
    """
    if not path:
        return set()
    taxids: set[str] = set()
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls", ".csv", ".tsv", ".tab"):
        for row in _read_table(path):
            norm = {str(k).lower(): ("" if v is None else str(v).strip()) for k, v in row.items() if k is not None}
            tid = norm.get("taxid") or norm.get("tax_id") or norm.get("name") or norm.get("scientific_name")
            if tid:
                taxids.add(tid)
    else:
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                t = line.strip()
                if t and not t.startswith("#"):
                    taxids.add(t)
    return taxids


class FossilRecord(TypedDict, total=False):
    """One row from a structured fossil occurrence table."""
    taxon: str        # name OR taxid (required)
    site_name: str    # site filter; empty/"*" = all sites
    age_min_bp: Optional[float]  # older bound (higher BP); None = no limit
    age_max_bp: Optional[float]  # younger bound (lower BP); None = no limit
    evidence_type: str  # e.g. "bone", "macrofossil", "archaeozoological"
    source: str       # citation string
    notes: str


def read_fossil_table_structured(path: "str | Path | None") -> "list[FossilRecord]":
    """Read a fossil occurrence table, returning structured FossilRecord dicts.

    Accepts TSV/CSV/XLSX with columns: taxon (required), site_name, age_min_bp,
    age_max_bp, evidence_type, source, notes.  Also accepts a plain text file
    (one taxid/name per line) for backward compatibility — those records have
    no site or age restriction and match every sample.
    """
    if not path:
        return []
    p = Path(path)
    records: list[FossilRecord] = []

    def _float_or_none(s: str) -> Optional[float]:
        try:
            return float(s) if s.strip() else None
        except ValueError:
            return None

    if p.suffix.lower() in (".xlsx", ".xls", ".csv", ".tsv", ".tab"):
        for row in _read_table(path):
            norm = {str(k).lower().strip(): ("" if v is None else str(v).strip())
                    for k, v in row.items() if k is not None}
            taxon = (norm.get("taxon") or norm.get("taxid") or norm.get("tax_id")
                     or norm.get("name") or norm.get("scientific_name", ""))
            if not taxon or str(taxon).startswith("#"):
                continue
            records.append(FossilRecord(
                taxon=taxon,
                site_name=norm.get("site_name", ""),
                age_min_bp=_float_or_none(norm.get("age_min_bp", "")),
                age_max_bp=_float_or_none(norm.get("age_max_bp", "")),
                evidence_type=norm.get("evidence_type", ""),
                source=norm.get("source", ""),
                notes=norm.get("notes", ""),
            ))
    else:
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                t = line.strip()
                if t and not t.startswith("#"):
                    records.append(FossilRecord(
                        taxon=t, site_name="", age_min_bp=None,
                        age_max_bp=None, evidence_type="", source="", notes="",
                    ))
    return records


def filter_fossil_taxa_for_sample(
    records: "list[FossilRecord]",
    site_name: "str | None",
    age_bp: "str | float | None",
) -> "tuple[set[str], list[str]]":
    """Filter fossil records for a specific sample and return matching taxa.

    Parameters
    ----------
    records:
        Records loaded by :func:`read_fossil_table_structured`.
    site_name:
        The sample's ``site_name`` value from the batch metadata.
    age_bp:
        The sample's ``age_BP`` value (years before present; higher = older).
        May be a string (from TSV) or numeric.  ``None`` = no age filtering.

    Returns
    -------
    taxa : set[str]
        Taxon names/taxids whose records match this sample's site and age.
    evidence_texts : list[str]
        Human-readable evidence string per matching record for GUI display.
    """
    site = (site_name or "").strip()
    try:
        age: Optional[float] = float(age_bp) if age_bp not in (None, "") else None
    except (ValueError, TypeError):
        age = None

    taxa: set[str] = set()
    evidence: list[str] = []

    for rec in records:
        rec_site = (rec.get("site_name") or "").strip()
        # Site: empty or "*" matches everything; otherwise exact match required
        if rec_site and rec_site != "*" and rec_site != site:
            continue
        # Age: only filter when the sample has a known age
        if age is not None:
            min_bp = rec.get("age_min_bp")
            max_bp = rec.get("age_max_bp")
            # age_min_bp = older bound (higher BP); age_max_bp = younger bound (lower BP)
            # Record applies when: age_max_bp <= sample_age <= age_min_bp
            if min_bp is not None and age > min_bp:
                continue   # sample is older than the record's oldest bound
            if max_bp is not None and age < max_bp:
                continue   # sample is younger than the record's youngest bound
        taxon = rec.get("taxon", "")
        if not taxon:
            continue
        taxa.add(taxon)
        ev_type = rec.get("evidence_type") or "fossil"
        source = rec.get("source", "")
        text = f"{ev_type}: {taxon}"
        if source:
            text += f" ({source})"
        evidence.append(text)

    return taxa, evidence


def write_tsv(path: str | Path, rows: Iterable[Dict[str, object]], fieldnames: Sequence[str]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=list(fieldnames), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


# ── FINAL per-read classification file (naming + resolver) ──────────────────
# The one per-read table meant for interpretation: what each read's call
# collapses to after the taxon-level gates (read_fate.final_classification_rows).
FINAL_CLASSIFICATIONS_SUFFIX = ".FINAL_read_classifications.tsv"
LEGACY_FINAL_CLASSIFICATIONS_SUFFIX = ".final_classifications.tsv"
# New (ALL-CAPS FINAL_*) header; raw/other columns keep their lower-case names.
FINAL_CLASSIFICATION_FIELDS = [
    "read_id", "sample_id", "raw_assigned_taxid", "raw_assigned_name",
    "raw_assigned_rank", "FINAL_TAXID", "FINAL_NAME", "FINAL_RANK",
    "was_filtered", "filter_reason", "posterior", "entropy", "damage_score",
]
# Pre-w16 header (kept byte-identical in the legacy-named copy for one release).
LEGACY_FINAL_CLASSIFICATION_FIELDS = [
    "read_id", "sample_id", "raw_assigned_taxid", "raw_assigned_name",
    "raw_assigned_rank", "final_taxid", "final_name", "final_rank",
    "was_filtered", "filter_reason", "posterior", "entropy", "damage_score",
]
_FINAL_CASE_MAP = {"final_taxid": "FINAL_TAXID", "final_name": "FINAL_NAME", "final_rank": "FINAL_RANK"}


def final_rows_all_caps(rows: Iterable[Dict[str, object]]) -> Iterator[Dict[str, object]]:
    """Rename final_taxid/final_name/final_rank -> FINAL_TAXID/FINAL_NAME/FINAL_RANK."""
    for r in rows:
        yield {_FINAL_CASE_MAP.get(k, k): v for k, v in r.items()}


def final_classifications_path(analyses_dir: str | Path, prefix: str) -> Path:
    """Path of the FINAL per-read classification file for *prefix*.

    Prefers the new ``<prefix>.FINAL_read_classifications.tsv`` and falls back
    to the legacy ``<prefix>.final_classifications.tsv`` (older runs). When
    neither exists the new name is returned (where it would be written).
    """
    d = Path(analyses_dir)
    new = d / f"{prefix}{FINAL_CLASSIFICATIONS_SUFFIX}"
    if new.exists():
        return new
    old = d / f"{prefix}{LEGACY_FINAL_CLASSIFICATIONS_SUFFIX}"
    return old if old.exists() else new


def final_row_get(row: Dict[str, str], field: str, default: str = "") -> str:
    """Read ``final_taxid``/``final_name``/``final_rank`` from a row of EITHER
    the new (ALL-CAPS) or the legacy (lower-case) header."""
    if field in row and row[field] is not None:
        return row[field]
    alt = field.upper() if field.islower() else field.lower()
    v = row.get(alt)
    return default if v is None else v


def write_final_classification_files(
    analyses_dir: str | Path, prefix: str, final_rows: List[Dict[str, object]],
    legacy_copy: bool = True,
) -> Tuple[Path, Optional[Path]]:
    """Write ``<prefix>.FINAL_read_classifications.tsv`` (ALL-CAPS FINAL_* header)
    and, for one release, the legacy-named ``<prefix>.final_classifications.tsv``
    with the OLD lower-case header (a REAL copy, not a symlink: scripts that
    index ``row["final_taxid"]`` keep working, and NAS/NFS symlinks are fragile).
    """
    d = Path(analyses_dir)
    new = d / f"{prefix}{FINAL_CLASSIFICATIONS_SUFFIX}"
    write_tsv(new, final_rows_all_caps(final_rows), FINAL_CLASSIFICATION_FIELDS)
    old: Optional[Path] = None
    if legacy_copy:
        old = d / f"{prefix}{LEGACY_FINAL_CLASSIFICATIONS_SUFFIX}"
        write_tsv(old, final_rows, LEGACY_FINAL_CLASSIFICATION_FIELDS)
    return new, old


class BarcodeIndex:
    """Maps reference accessions to barcode-locus type and reference length.

    Built at DB build time by ``build_barcode_index()`` in ``builddb.py``.
    Accessions matching known barcode markers (rbcL, matK, 16S rRNA, COI, etc.)
    are flagged so the classifier can down-weight them. Reference length is
    tracked so a near-full-length barcode gene can be weighted less harshly
    than a short PCR-amplicon-sized fragment of the same locus.
    """

    def __init__(self, locus_map: Dict[str, Tuple[str, int]]):
        # accession → (locus_type, reference_length); only barcode sequences are in the dict.
        self._locus: Dict[str, Tuple[str, int]] = locus_map

    def is_barcode(self, accession: str) -> bool:
        return accession in self._locus

    def locus_type(self, accession: str) -> str:
        return self._locus.get(accession, ("", 0))[0]

    def locus_length(self, accession: str) -> int:
        return self._locus.get(accession, ("", 0))[1]

    @classmethod
    def load(cls, tsv_path: Path) -> "BarcodeIndex":
        locus: Dict[str, Tuple[str, int]] = {}
        with open(tsv_path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[1] == "1":
                    length = 0
                    if len(parts) >= 4:
                        try:
                            length = int(parts[3])
                        except ValueError:
                            length = 0
                    locus[parts[0]] = (parts[2], length)
        return cls(locus)

    @classmethod
    def discover(cls, shared_db_prefix: Path) -> Optional["BarcodeIndex"]:
        """Auto-discover the barcode index alongside a LAST DB prefix."""
        tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".barcode_index.tsv")
        if tsv.exists():
            return cls.load(tsv)
        return None


class OrganelleRefIndex:
    """Maps reference accessions to organelle subtype (mito/plastid) and length.

    Built at DB build time by ``write_organelle_ref_index()`` in ``builddb.py``,
    mirroring ``BarcodeIndex`` exactly but for the RefKing Tier-1 organelle
    classification (``classify_sequence_tier()``) rather than the narrower
    named-barcode-marker classification. Used by ``organelle_locus.py`` to
    identify which of a taxon's supporting reference accessions are whole
    mitochondrial/plastid genomes, so their hit coordinates can be checked for
    genuine multi-locus diversity rather than assumed independent just because
    they cover a lot of the reference's raw length.
    """

    def __init__(self, organelle_map: Dict[str, Tuple[str, int]]):
        # accession → (subtype, reference_length); only organelle-tier sequences are in the dict.
        self._organelle: Dict[str, Tuple[str, int]] = organelle_map

    def is_organelle(self, accession: str) -> bool:
        return accession in self._organelle

    def subtype(self, accession: str) -> str:
        return self._organelle.get(accession, ("", 0))[0]

    def reference_length(self, accession: str) -> int:
        return self._organelle.get(accession, ("", 0))[1]

    @classmethod
    def load(cls, tsv_path: Path) -> "OrganelleRefIndex":
        organelle: Dict[str, Tuple[str, int]] = {}
        with open(tsv_path, "r", encoding="utf-8") as fh:
            header = fh.readline()
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                acc, subtype = parts[0], parts[1]
                length = 0
                if len(parts) >= 3:
                    try:
                        length = int(parts[2])
                    except ValueError:
                        length = 0
                if subtype:
                    organelle[acc] = (subtype, length)
        return cls(organelle)

    @classmethod
    def discover(cls, shared_db_prefix: Path) -> Optional["OrganelleRefIndex"]:
        """Auto-discover the organelle-ref index alongside a LAST DB prefix."""
        tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".organelle_refs.tsv")
        if tsv.exists():
            return cls.load(tsv)
        return None


def _interval_overlap(lo1: int, hi1: int, lo2: int, hi2: int) -> int:
    """Length of overlap between two 0-based, inclusive integer intervals (0 if none)."""
    ov_lo = max(lo1, lo2)
    ov_hi = min(hi1, hi2)
    return ov_hi - ov_lo + 1 if ov_hi >= ov_lo else 0


class GeneLocusIndex:
    """Per-accession named gene-locus intervals for whole-genome (non-barcode-
    classified) references, resolved via sequence-homology alignment.

    Built at DB build time by ``write_gene_loci_from_db()`` in builddb.py:
    a small set of real, already-in-NT barcode-gene exemplar sequences (cytb,
    COI, 16S/12S rRNA, etc.) are aligned against the shared reference FASTA,
    and any resulting hit coordinates are written to a flat
    ``<prefix>.gene_loci.tsv`` sidecar (``accession\\tstart\\tend\\tgene_name``).

    A hit whose reference accession has NO whole-accession ``BarcodeIndex``
    classification (i.e. it is a "complete genome"-titled whole mitogenome,
    invisible to the title-based barcode classifier) can still be assigned a
    real per-hit locus identity by intersecting its subject-coordinate
    interval against this accession's named gene-loci intervals -- this is
    what lets a read that stacks on the cytb/16S/COI region INSIDE a whole
    mitogenome still be recognized as single-conserved-locus evidence.

    Unlike the reverted genus-rank/conserved-run mechanism this once fed into,
    gene identity here comes from a real, specific sequence-homology alignment
    -- it is independent of how many congener reference genomes happen to be
    in NT.
    """

    def __init__(self, locus_map: Dict[str, List[Tuple[int, int, str]]]) -> None:
        # accession -> [(start0, end0, gene_name), ...], 0-based inclusive bp.
        self._locus: Dict[str, List[Tuple[int, int, str]]] = locus_map

    @property
    def available(self) -> bool:
        return bool(self._locus)

    @classmethod
    def load(cls, tsv_path: Path) -> "GeneLocusIndex":
        """Load a ``<prefix>.gene_loci.tsv`` sidecar (schema: ``accession\\t
        start\\tend\\tgene_name``). A missing or empty file loads as an empty,
        unavailable index rather than raising."""
        tsv_path = Path(tsv_path)
        locus: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
        if not tsv_path.exists():
            return cls(locus)
        with open(tsv_path, "r", encoding="utf-8") as fh:
            header = fh.readline()
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                acc, start_s, end_s, gene_name = parts[0], parts[1], parts[2], parts[3]
                if not gene_name:
                    continue
                try:
                    start, end = int(start_s), int(end_s)
                except ValueError:
                    continue
                locus[acc].append((start, end, gene_name))
        return cls(dict(locus))

    @classmethod
    def discover(cls, shared_db_prefix: Path) -> Optional["GeneLocusIndex"]:
        """Auto-discover the gene-loci TSV alongside a LAST DB prefix."""
        shared_db_prefix = Path(shared_db_prefix)
        tsv = shared_db_prefix.parent / (shared_db_prefix.name + ".gene_loci.tsv")
        if tsv.exists():
            return cls.load(tsv)
        return None

    def locus_for_hit(self, accession: str, sstart: int, send: int) -> str:
        """Return the gene name for a hit's subject interval, or ``""`` if the
        hit overlaps no named gene-locus interval at all.

        *sstart*/*send* are 1-based BLAST/LAST subject coordinates (as carried
        on ``Hit.sstart``/``Hit.send`` — may be in either order for a minus-
        strand alignment). Picks the named interval with the LARGEST overlap
        when the hit spans more than one -- a hit that is mostly governed by
        one gene's region is still evidence for that gene.
        """
        intervals = self._locus.get(accession)
        if not intervals or sstart is None or send is None:
            return ""
        lo, hi = (sstart - 1, send - 1) if sstart <= send else (send - 1, sstart - 1)
        best_gene = ""
        best_overlap = 0
        for start, end, gene_name in intervals:
            overlap = _interval_overlap(lo, hi, start, end)
            if overlap > best_overlap:
                best_overlap = overlap
                best_gene = gene_name
        return best_gene
