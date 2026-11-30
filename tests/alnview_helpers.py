"""Synthetic .fillet fixtures for the alnview tests (LAST-convention hits)."""
from __future__ import annotations

import json
import random
import sqlite3
from pathlib import Path

from fillet.alnview.alignment import revcomp

DDL = """
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT);
CREATE TABLE read_assignment(
    read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT, assigned_taxid TEXT, assigned_name TEXT,
    assigned_rank TEXT, posterior REAL, entropy REAL, status TEXT, reason TEXT, read_len INTEGER,
    read_sequence TEXT, payload_json TEXT NOT NULL, best_subject_id TEXT);
CREATE INDEX idx_read_taxid ON read_assignment(assigned_taxid);
"""


def random_genome(n: int, seed: int = 1) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def make_hit(genome: str, start1: int, length: int, strand: int, *, acc: str = "REF1.1", taxid: str = "100",
             subs: dict | None = None, ins: dict | None = None, dels: set | None = None,
             bitscore: float = 90.0) -> dict:
    """Build a LAST-style hit.  Edits are indexed on the READ-SENSE reference segment (0-based).

    subs {i: base}: read base differs at ref index i; ins {i: 'AC'}: extra read bases after index i;
    dels {i}: read lacks ref index i.
    """
    subs, ins, dels = subs or {}, ins or {}, dels or set()
    seg = genome[start1 - 1: start1 - 1 + length]
    rs = seg if strand > 0 else revcomp(seg)
    qchars, schars = [], []
    for i, b in enumerate(rs):
        schars.append(b)
        qchars.append("-" if i in dels else subs.get(i, b))
        for x in ins.get(i, ""):
            schars.append("-")
            qchars.append(x)
    q, s = "".join(qchars), "".join(schars)
    nref = sum(1 for c in s if c != "-")
    nq = sum(1 for c in q if c != "-")
    return {
        "subject_id": f"{acc}|taxid:{taxid}", "taxid": taxid, "taxon_name": f"Taxon{taxid}",
        "bitscore": bitscore, "pident": 99.0, "evalue": 1e-20, "aln_len": len(q), "mismatch": len(subs),
        "qstart": 1, "qend": nq, "qlen": nq, "sstart": start1, "send": start1 + nref - 1,
        "slen": len(genome), "sstrand": "+", "qseq": q, "sseq": s, "btop": "",
        "hit_posterior": 0.9, "damage_ct_5p": 0.0, "damage_ga_3p": 0.0,
    }


def payload_for(read_id: str, hits: list, taxid: str = "100", read_len: int | None = None, posterior=0.95) -> dict:
    return {"read_id": read_id, "sample_id": "S1", "assigned_taxid": taxid, "assigned_name": f"Taxon{taxid}",
            "assigned_rank": "species", "posterior": posterior, "entropy": 0.1, "status": "classified",
            "reason": "unit-test", "read_len": read_len or hits[0]["qlen"], "hits": hits,
            "best_bitscore": hits[0]["bitscore"]}


def write_fillet(path: Path, payloads: list[dict], taxa=(("100", "1", "Taxon100", "species"),)) -> Path:
    path = Path(path)
    if path.exists():
        path.unlink()
    con = sqlite3.connect(str(path))
    con.executescript(DDL)
    con.executemany("INSERT INTO taxon VALUES(?,?,?,?)", list(taxa))
    con.execute("INSERT INTO meta VALUES('schema_version','1')")
    rows = []
    for i, p in enumerate(payloads):
        rows.append((f"k{i}", p["read_id"], p.get("sample_id", "S1"), p["assigned_taxid"], p.get("assigned_name"),
                     p.get("assigned_rank"), p.get("posterior"), p.get("entropy"), p.get("status"), p.get("reason"),
                     p.get("read_len"), "", json.dumps(p), None))
    con.executemany("INSERT INTO read_assignment VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    con.commit()
    con.close()
    return path


def synthetic_payloads(n: int, genome_len: int = 20000, read_len: int = 60, seed: int = 7,
                       genome: str | None = None, minus_frac: float = 0.5) -> list[dict]:
    rng = random.Random(seed)
    genome = genome or random_genome(genome_len, 1)
    out = []
    for i in range(n):
        start = rng.randint(1, genome_len - read_len)
        strand = -1 if rng.random() < minus_frac else 1
        subs = {}
        if rng.random() < 0.4:
            j = rng.randrange(read_len)
            ref_b = (genome[start - 1 + j] if strand > 0 else revcomp(genome[start - 1: start - 1 + read_len])[j])
            subs[j] = "A" if ref_b != "A" else "C"
        h = make_hit(genome, start, read_len, strand, subs=subs)
        out.append(payload_for(f"r{i}", [h]))
    return out
