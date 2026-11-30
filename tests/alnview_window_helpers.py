"""Fixtures for the alignment-window tests/renders: strand-carrying hits with terminal damage, GenBank stub."""
from __future__ import annotations

import random
from pathlib import Path

from alnview_helpers import make_hit, payload_for, random_genome, write_fillet
from fillet.alnview.alignment import revcomp


def window_payloads(n: int = 1500, genome_len: int = 20000, read_len: int = 60, seed: int = 11,
                    damage_frac: float = 0.35, acc: str = "REF1.1", genome: str | None = None,
                    with_strand: bool = True):
    """Reads with random mismatches and, for ``damage_frac`` of them, terminal C>T (5') / G>A (3')."""
    rng = random.Random(seed)
    genome = genome or random_genome(genome_len, 1)
    out = []
    for i in range(n):
        start = rng.randint(1, genome_len - read_len)
        strand = -1 if rng.random() < 0.5 else 1
        seg = genome[start - 1: start - 1 + read_len]
        rs = seg if strand > 0 else revcomp(seg)
        subs = {}
        if rng.random() < damage_frac:
            for j in range(0, 8):
                if rs[j] == "C" and rng.random() < 0.6:
                    subs[j] = "T"
            for j in range(read_len - 8, read_len):
                if rs[j] == "G" and rng.random() < 0.6:
                    subs[j] = "A"
        if rng.random() < 0.25:
            j = rng.randrange(10, read_len - 10)
            subs[j] = "A" if rs[j] != "A" else "C"
        ins = {rng.randrange(15, 45): "AC"} if rng.random() < 0.04 else None
        dels = {rng.randrange(15, 45)} if rng.random() < 0.04 and not ins else None
        h = make_hit(genome, start, read_len, strand, subs=subs, ins=ins, dels=dels, acc=acc)
        if with_strand:
            h["query_strand"] = "+" if strand > 0 else "-"
        pl = payload_for(f"read{i}", [h], posterior=round(rng.uniform(0.6, 1.0), 3))
        out.append(pl)
    return genome, out


def write_genbank(path: Path, acc: str, length: int) -> Path:
    txt = f"""LOCUS       {acc}     {length} bp    DNA     circular
VERSION     {acc}
  ORGANISM  Test organism
FEATURES             Location/Qualifiers
     gene            1000..3000
                     /gene="geneA"
     CDS             1000..3000
                     /gene="geneA"
     gene            complement(5000..7500)
                     /gene="geneB"
     CDS             complement(5000..7500)
                     /gene="geneB"
     rRNA            9000..10500
                     /gene="rrnL"
     tRNA            12000..12070
                     /gene="trnX"
ORIGIN
//
"""
    Path(path).write_text(txt)
    return Path(path)
