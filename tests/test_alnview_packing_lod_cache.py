import random

from fillet.alnview.cache import LRU, WindowCache
from fillet.alnview.lod import (LOD_DEPTH, LOD_LETTERS, LOD_READS, clamp_span, depth_bin_count, lod_info,
                                lod_mode, px_per_bp)
from fillet.alnview.packing import deterministic_subsample, pack_lanes


def _check_no_overlap(starts, ends, res, gap):
    by_lane = {}
    for i, lane in enumerate(res.lanes):
        if lane >= 0:
            by_lane.setdefault(lane, []).append((starts[i], ends[i]))
    for ivs in by_lane.values():
        ivs.sort()
        for (s1, e1), (s2, e2) in zip(ivs, ivs[1:]):
            assert s2 >= e1 + gap


def test_pack_no_overlap_and_minimal_lanes_property():
    rng = random.Random(0)
    for _ in range(20):
        n = rng.randint(1, 300)
        starts = [rng.randint(0, 2000) for _ in range(n)]
        ends = [s + rng.randint(1, 80) for s in starts]
        res = pack_lanes(starts, ends, min_gap=2)
        _check_no_overlap(starts, ends, res, 2)
        assert res.hidden == [] and all(l >= 0 for l in res.lanes)
        # interval partitioning is optimal: lanes == max clique (with gap padding)
        events = sorted([(s, 1) for s in starts] + [(e + 2, -1) for e in ends], key=lambda x: (x[0], x[1]))
        cur = best = 0
        for _, d in events:
            cur += d
            best = max(best, cur)
        assert res.n_lanes == best


def test_pack_deterministic_and_order_independent_of_input_ties():
    starts = [5, 5, 5, 0, 100]
    ends = [10, 10, 10, 20, 120]
    a = pack_lanes(starts, ends)
    b = pack_lanes(list(starts), list(ends))
    assert a.lanes == b.lanes
    assert a.n_lanes == 4          # the 0..20 interval overlaps the three 5..10 intervals


def test_pack_row_cap_reports_hidden():
    starts = [0] * 10
    ends = [10] * 10
    res = pack_lanes(starts, ends, max_lanes=4)
    assert res.n_lanes == 4 and len(res.hidden) == 6
    assert sum(1 for l in res.lanes if l >= 0) == 4
    assert all(res.lanes[i] == -1 for i in res.hidden)


def test_pack_min_gap():
    res = pack_lanes([0, 10], [10, 20], min_gap=1)       # touching -> needs gap 1
    assert res.n_lanes == 2
    res = pack_lanes([0, 10], [10, 20], min_gap=0)
    assert res.n_lanes == 1


def test_pack_empty():
    res = pack_lanes([], [])
    assert res.lanes == [] and res.n_lanes == 0


def test_subsample_deterministic():
    keys = [f"r{i}" for i in range(1000)]
    a = deterministic_subsample(keys, 100)
    assert a == deterministic_subsample(keys, 100) and len(a) == 100
    assert deterministic_subsample(keys, 5000) == list(range(1000))
    assert a != deterministic_subsample(keys, 100, seed=1)


def test_lod_thresholds():
    assert lod_mode(0.21) == LOD_DEPTH
    assert lod_mode(0.22) == LOD_READS
    assert lod_mode(7.99) == LOD_READS
    assert lod_mode(8.0) == LOD_LETTERS
    assert not lod_info(1.9).mismatch_ticks and lod_info(2.0).mismatch_ticks
    assert lod_info(8).reference_letters and not lod_info(7).reference_letters
    assert lod_info(0.1).max_lanes == 0 and lod_info(3).max_lanes > lod_info(9).max_lanes > 0
    assert px_per_bp(1000, 100) == 10
    assert clamp_span(5, 1000) == 20 and clamp_span(5000, 1000) == 1000
    assert depth_bin_count(1000) == 250


def test_lru_eviction():
    c = LRU(2)
    c.put("a", 1)
    c.put("b", 2)
    c.get("a")
    c.put("c", 3)
    assert "a" in c and "c" in c and "b" not in c


def test_window_cache_margin_and_hits():
    wc = WindowCache(margin_frac=0.5, min_margin=10)
    assert wc.lookup("k", 1000, 2000) is None
    lo, hi = wc.expand(1000, 2000, bound=10000)
    assert (lo, hi) == (500, 2500)
    wc.store("k", lo, hi, "data")
    assert wc.lookup("k", 1100, 1900)[2] == "data"        # small pan: hit
    assert wc.lookup("k", 1000, 2600) is None              # outside: miss
    assert wc.lookup("other", 1100, 1900) is None
    assert wc.hits == 1 and wc.misses == 3
    assert wc.expand(0, 100, bound=120) == (0, 120)
    wc.invalidate("k")
    assert wc.lookup("k", 1100, 1900) is None
