"""Reference-sequence provider for the alignment viewer.

Resolution order for a window ``[lo, hi)`` (0-based half-open in the API, which
maps to 1-based closed ``lo+1..hi`` in BLAST ranges):

1. letters already pinned by decoded alignments (always available offline;
   uncovered positions are unknown and rendered ``?``);
2. letters from a window previously fetched with ``blastdbcmd -range``;
3. optional ``blastdbcmd -range`` against the NT BLAST DB (5 s timeout,
   ``ionice -c3`` and ``nice``), if a DB path is configured.
"""
from __future__ import annotations

import os
import re
import subprocess
from typing import Callable, Optional

from .alignment import AlignedRead
from .cache import LRU

from .refdb import DEFAULT_NT_DB  # noqa: E402,F401  (re-exported: the standard NT snapshot)

UNKNOWN = "?"
MAX_FETCH_BP = 100_000
_SEQ_RE = re.compile(r"^[ACGTNRYKMSWBDHVacgtnrykmswbdhv]+$")


def bare_accession(name: str) -> str:
    return name.split("|")[0].strip()


class RefSeqProvider:
    def __init__(self, blast_db: Optional[str] = None, *, timeout: float = 5.0,
                 runner: Optional[Callable[..., "subprocess.CompletedProcess"]] = None):
        self.blast_db = blast_db if blast_db is not None else os.environ.get("FILLET_NT_BLASTDB")
        self.db_source = "explicit" if blast_db is not None else ("env" if self.blast_db else "none")
        self.timeout = timeout
        self.last_error: Optional[str] = None      # W61: why the last fetch failed (shown in the status bar)
        self.n_fetch_ok = 0
        self.n_fetch_fail = 0
        self._runner = runner or subprocess.run
        self._pinned: dict[str, dict[int, str]] = {}
        self._fetched = LRU(64)

    def set_blast_db(self, prefix: Optional[str], source: str = "explicit") -> None:
        """Switch the database (clears fetched windows and the last error)."""
        self.blast_db = prefix or None
        self.db_source = source if prefix else "none"
        self.last_error = None
        self._fetched = LRU(64)

    # -- reconstruction from alignments ------------------------------------
    def pin(self, accession: str, aligned: AlignedRead) -> None:
        d = self._pinned.setdefault(bare_accession(accession), {})
        for pos, base in aligned.ref_letters().items():
            if base != "N":
                d[pos] = base

    def pinned_count(self, accession: str) -> int:
        return len(self._pinned.get(bare_accession(accession), {}))

    # -- blastdbcmd ----------------------------------------------------------
    def blastdbcmd_command(self, accession: str, start1: int, end1: int) -> list[str]:
        return ["nice", "-n", "19", "ionice", "-c3", "blastdbcmd", "-db", str(self.blast_db),
                "-entry", bare_accession(accession), "-range", f"{start1}-{end1}",
                "-strand", "plus", "-outfmt", "%s"]

    def fetch(self, accession: str, lo: int, hi: int) -> Optional[str]:
        """Forward reference for [lo, hi) from blastdbcmd, or None (no DB / error / timeout)."""
        if not self.blast_db or hi <= lo or hi - lo > MAX_FETCH_BP:
            return None
        key = (bare_accession(accession), lo, hi)
        got = self._fetched.get(key)
        if got is not None:
            return got
        cmd = self.blastdbcmd_command(accession, lo + 1, hi)
        try:
            res = self._runner(cmd, capture_output=True, text=True, timeout=self.timeout)
        except subprocess.TimeoutExpired:
            return self._fail(f"blastdbcmd timed out after {self.timeout:g} s")
        except OSError as exc:
            return self._fail(f"blastdbcmd could not run: {exc}")
        if getattr(res, "returncode", 1) != 0:
            err = (getattr(res, "stderr", "") or "").strip().splitlines()
            return self._fail("blastdbcmd failed: " + (err[-1] if err else f"exit {res.returncode}"))
        seq = (res.stdout or "").strip().upper()
        if len(seq) != hi - lo or not _SEQ_RE.match(seq):
            return self._fail(f"blastdbcmd returned an unexpected sequence for {bare_accession(accession)} "
                              f"{lo + 1}-{hi} (got {len(seq)} letters, wanted {hi - lo})")
        self._fetched.put(key, seq)
        self.n_fetch_ok += 1
        self.last_error = None
        return seq

    def _fail(self, msg: str) -> None:
        self.last_error = msg
        self.n_fetch_fail += 1
        return None

    # -- public ----------------------------------------------------------------
    def window(self, accession: str, lo: int, hi: int, *, allow_fetch: bool = True) -> str:
        """Reference letters for [lo, hi) (0-based half-open); unknown = '?'."""
        acc = bare_accession(accession)
        if allow_fetch:
            seq = self.fetch(acc, lo, hi)
            if seq is not None:
                return seq
        pinned = self._pinned.get(acc, {})
        return "".join(pinned.get(p, UNKNOWN) for p in range(lo + 1, hi + 1))
