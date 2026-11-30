"""Placement of a stored hit on the forward reference strand (pure Python).

Verified conventions (see ALIGN_VIEWER_P0_SPEC_2026-11-26.md):

* ``sstart``/``send`` are 1-based, closed, forward-reference coordinates with
  ``sstart <= send`` for LAST-sourced hits.  (BLAST-sourced hits may have
  ``sstart > send`` for a minus-strand hit; this module normalises that too.)
* ``qseq``/``sseq`` are gapped strings in READ-SENSE orientation: ``qseq`` with
  gaps removed equals ``read_sequence[qstart-1:qend]`` as sequenced.  For a read
  that aligned to the minus strand, ``sseq`` is therefore the REVERSE COMPLEMENT
  of the forward reference segment ``ref[sstart-1:send]``.
* The persisted ``sstrand`` of LAST hits is ``'+'`` regardless of the read's
  strand and the read's own strand (``query_strand``) is not serialised in
  payload hits written before the strand field was added.  Strand must then be
  resolved against reference letters (:func:`resolve_strand`).
* Damage is evaluated in read-sense orientation (C>T near the read 5' end,
  G>A near the 3' end) so it never depends on the strand.
"""
from __future__ import annotations

import struct
from dataclasses import dataclass, field
from typing import Optional

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

DAMAGE_WINDOW = 10

# mismatch-event codes (stored in the sidecar blob)
MM_OTHER = 1
MM_CT = 2
MM_GA = 3
MM_INS = 4
MM_DEL = 5
MM_CODE_NAMES = {MM_OTHER: "mismatch", MM_CT: "C>T", MM_GA: "G>A", MM_INS: "insertion", MM_DEL: "deletion"}


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def hit_strand(hit: dict) -> int:
    """+1 / -1 from stored fields, or 0 when the strand was not persisted."""
    q = hit.get("query_strand") or hit.get("qstrand")
    if q in ("+", "-", "plus", "minus"):
        return -1 if q in ("-", "minus") else 1
    ss = hit.get("sstrand")
    if ss in ("minus", "-1"):
        return -1
    ss_start, ss_end = hit.get("sstart"), hit.get("send")
    if ss_start is not None and ss_end is not None and int(ss_start) > int(ss_end):
        return -1  # BLAST convention
    if ss == "plus":
        return 1
    # LAST: sstrand is '+' always, so it carries no query-orientation info
    return 0


@dataclass
class Event:
    pos: int            # forward ref position (1-based); for insertions the base AFTER which it sits
    code: int
    ref_base: str       # read-sense ref base ('' for insertion)
    read_base: str      # read-sense read base ('' for deletion)
    read_idx: int       # 0-based index in read-sense read (5'->3'); -1 for deletions
    near_end: str = ""  # '5p' / '3p' for damage-coded events


@dataclass
class AlignedRead:
    start: int
    end: int
    strand: int                 # +1, -1; 0 = unknown (drawn as +)
    ref: str                    # forward-orientation gapped reference letters (upper)
    read: str                   # forward-orientation gapped read letters (upper)
    qstart: int
    qend: int
    read_len: int
    events: list[Event] = field(default_factory=list)

    @property
    def n_mismatch(self) -> int:
        return sum(1 for e in self.events if e.code in (MM_OTHER, MM_CT, MM_GA))

    @property
    def n_gap(self) -> int:
        return sum(1 for e in self.events if e.code in (MM_INS, MM_DEL))

    def ref_letters(self) -> dict[int, str]:
        """Forward reference letters at covered positions {pos: base}."""
        out: dict[int, str] = {}
        p = self.start
        for c in self.ref:
            if c != "-":
                out[p] = c
                p += 1
        return out

    def read_letter_at(self, pos: int) -> Optional[str]:
        """Read letter aligned to forward ref position *pos* ('-' for deletion)."""
        p = self.start
        for r, q in zip(self.ref, self.read):
            if r == "-":
                continue
            if p == pos:
                return q
            p += 1
        return None


def normalise_coords(hit: dict) -> tuple[int, int]:
    a, b = int(hit["sstart"]), int(hit["send"])
    return (a, b) if a <= b else (b, a)


def decode_hit(hit: dict, strand: Optional[int] = None) -> Optional[AlignedRead]:
    """Decode a payload hit dict into a forward-oriented :class:`AlignedRead`.

    Returns None when the hit carries no gapped alignment strings.
    """
    q, s = hit.get("qseq"), hit.get("sseq")
    if not q or not s or len(q) != len(s):
        return None
    if hit.get("sstart") is None or hit.get("send") is None:
        return None
    start, end = normalise_coords(hit)
    st = hit_strand(hit) if strand is None else strand
    q = q.upper()
    s = s.upper()
    qstart = int(hit.get("qstart") or 1)
    qlen = int(hit.get("qlen") or len(q.replace("-", "")))
    qend = int(hit.get("qend") or (qstart + len(q.replace("-", "")) - 1))

    # --- events in read-sense orientation, then mapped to forward positions ---
    ncols = len(q)
    n_read_before = qstart - 1
    s_before = 0
    events: list[Event] = []
    ref_total = sum(1 for c in s if c != "-")
    for j in range(ncols):
        qb, sb = q[j], s[j]
        if sb != "-":
            # forward position of this ref base
            fpos = (end - s_before) if st == -1 else (start + s_before)
        else:
            # insertion sits after the previous ref base in forward orientation
            fpos = (end - s_before) if st == -1 else (start + s_before - 1)
        if qb == "-":
            events.append(Event(fpos, MM_DEL, sb, "", -1))
        elif sb == "-":
            events.append(Event(fpos, MM_INS, "", qb, n_read_before))
        elif qb != sb and qb != "N" and sb != "N":
            code, near = MM_OTHER, ""
            idx = n_read_before
            if sb == "C" and qb == "T" and idx < DAMAGE_WINDOW:
                code, near = MM_CT, "5p"
            elif sb == "G" and qb == "A" and (qlen - 1 - idx) < DAMAGE_WINDOW:
                code, near = MM_GA, "3p"
            events.append(Event(fpos, code, sb, qb, idx, near))
        if qb != "-":
            n_read_before += 1
        if sb != "-":
            s_before += 1
    assert s_before == ref_total
    if st == -1:
        ref_f, read_f = revcomp(s), revcomp(q)
    else:
        ref_f, read_f = s, q
    events.sort(key=lambda e: (e.pos, e.code))
    return AlignedRead(start=start, end=end, strand=st, ref=ref_f, read=read_f,
                       qstart=qstart, qend=qend, read_len=qlen, events=events)


def resolve_strand(hit: dict, ref_segment: str) -> int:
    """Decide +1/-1 by comparing the hit's reference letters with real reference.

    *ref_segment* must be the forward reference ``ref[sstart-1:send]``.  Returns
    0 when it matches neither orientation (or is ambiguous / palindromic).
    """
    s = (hit.get("sseq") or "").replace("-", "").upper()
    ref = ref_segment.upper()
    if not s or len(s) != len(ref):
        return 0

    def score(a: str, b: str) -> int:
        return sum(1 for x, y in zip(a, b) if x == y or x == "N" or y == "N")

    fwd = score(s, ref)
    rev = score(s, revcomp(ref))
    n = len(s)
    if fwd == n and rev == n:
        return 0
    if fwd >= 0.9 * n and fwd > rev:
        return 1
    if rev >= 0.9 * n and rev > fwd:
        return -1
    return 0


def pack_events(events: list[Event], start: int) -> bytes:
    """Compact blob: repeated (uint16 forward offset from *start*, uint8 code)."""
    out = bytearray()
    for e in events:
        off = e.pos - start
        if 0 <= off < 65536:
            out += struct.pack("<HB", off, e.code)
    return bytes(out)


def unpack_events(blob: bytes | None, start: int) -> list[tuple[int, int]]:
    """[(forward position, code), ...] from :func:`pack_events` output."""
    if not blob:
        return []
    return [(start + off, code) for off, code in struct.iter_unpack("<HB", blob)]
