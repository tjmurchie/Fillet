"""W68: large synthetic fixture (multi-Mb reference, tens of thousands of short reads, with a pile-up hotspot)."""
from __future__ import annotations

import random
from pathlib import Path

from alnview_helpers import make_hit, payload_for, write_fillet
from fillet.alnview.alignment import revcomp


def big_genome(n: int, seed: int = 1) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def large_payloads(n: int = 50_000, genome_len: int = 3_420_275, read_len: int = 51, seed: int = 5,
                   hot_frac: float = 0.35, hot_start: int = 1_200_000, hot_len: int = 3_000, acc: str = "BIG1.1",
                   genome: str | None = None):
    """Reads of ``read_len`` bp: ``hot_frac`` of them pile up in a ``hot_len`` bp locus (like an rRNA operon in a
    metagenome), the rest are uniform.  Strand is stored (``query_strand``), so no blastdbcmd lookup is needed."""
    rng = random.Random(seed)
    genome = genome or big_genome(genome_len, seed)
    out = []
    for i in range(n):
        if rng.random() < hot_frac:
            start = hot_start + rng.randint(0, hot_len - read_len)
        else:
            start = rng.randint(1, genome_len - read_len)
        strand = -1 if rng.random() < 0.5 else 1
        seg = genome[start - 1: start - 1 + read_len]
        rs = seg if strand > 0 else revcomp(seg)
        subs = {}
        if rng.random() < 0.3:
            for j in range(0, 6):
                if rs[j] == "C" and rng.random() < 0.6:
                    subs[j] = "T"
        if rng.random() < 0.2:
            j = rng.randrange(8, read_len - 8)
            subs[j] = "A" if rs[j] != "A" else "C"
        h = make_hit(genome, start, read_len, strand, subs=subs, acc=acc)
        h["query_strand"] = "+" if strand > 0 else "-"
        out.append(payload_for(f"read{i}", [h], posterior=round(rng.uniform(0.6, 1.0), 3)))
    return genome, out


def write_large_fillet(path: Path, n: int = 50_000, genome_len: int = 3_420_275, **kw) -> tuple[Path, str]:
    genome, pls = large_payloads(n, genome_len, **kw)
    write_fillet(path, pls)
    return Path(path), genome
