"""Performance budgets: synthetic 500k-read sidecar window query and lane packing."""
import random
import sqlite3
import time

import pytest

from fillet.alnview.packing import pack_lanes
from fillet.alnview.provider import AlignmentProvider
from fillet.alnview.sidecar import _DDL, _INDEX
from alnview_helpers import write_fillet, payload_for, make_hit, random_genome


def _build_synthetic_sidecar(tmp_path, n=500_000):
    """Create a minimal source + a pre-populated, 'complete' sidecar with n rows directly."""
    g = random_genome(1000, 1)
    f = write_fillet(tmp_path / "big.fillet", [payload_for("r0", [make_hit(g, 10, 50, 1)])])
    p = AlignmentProvider(f)
    p.ensure_index()
    p.close()
    con = sqlite3.connect(str(p.sidecar_path))
    con.execute("DROP INDEX IF EXISTS idx_aln_win")
    con.execute("DELETE FROM aln")
    rng = random.Random(3)
    glen = 3_000_000
    rows = []
    for i in range(n):
        s = rng.randint(1, glen - 100)
        rows.append((i + 1, 1, 0, 100, 100, 1, s, s + 59, 1, 60, 1, 60, 1 if i % 3 == 0 else 0, 0,
                     99.0, 80.0, 0.9, 1, 1, b"\x05\x00\x02" if i % 3 == 0 else b""))
    con.executemany("INSERT INTO aln VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    con.execute(_INDEX)
    con.execute("INSERT OR REPLACE INTO meta VALUES('max_span','60')")
    con.execute("UPDATE acc SET slen=?", (glen,))
    con.commit()
    con.close()
    q = AlignmentProvider(f)
    return q


def test_window_query_500k_under_100ms(tmp_path):
    q = _build_synthetic_sidecar(tmp_path)
    try:
        q.reads_in_window("100", "REF1.1", 0, 10)          # warm (opens handle)
        best = 1e9
        for lo in (100_000, 1_000_000, 2_000_000):
            t = time.perf_counter()
            rows = q.reads_in_window("100", "REF1.1", lo, lo + 20_000, resolve_strands=False)
            best = min(best, time.perf_counter() - t)
            assert 100 < len(rows) < 6000
        assert best < 0.1, best
        t = time.perf_counter()
        edges, depth = q.depth_bins("100", "REF1.1", 0, 3_000_000, 700)
        depth_t = time.perf_counter() - t
        assert sum(depth) > 0 and len(depth) == len(edges) - 1
        print(f"\nwindow-query best {best*1000:.1f} ms; whole-genome depth (700 bins) {depth_t*1000:.0f} ms")
    finally:
        q.close()


def test_pack_20k_under_200ms():
    rng = random.Random(1)
    starts = [rng.randint(0, 100_000) for _ in range(20_000)]
    ends = [s + 60 for s in starts]
    t = time.perf_counter()
    res = pack_lanes(starts, ends, min_gap=1, max_lanes=60)
    dt = time.perf_counter() - t
    assert dt < 0.2, dt
    assert res.n_lanes <= 60
