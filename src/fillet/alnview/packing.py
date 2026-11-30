"""Greedy first-fit lane packing (pure Python, deterministic, O(n log n)).

Intervals are half-open [start, end).  Items are processed in (start, end,
original index) order; each takes the lowest-numbered lane whose last read ended
at least ``min_gap`` bp before the item starts.  When ``max_lanes`` is reached,
items that do not fit are reported as hidden (never silently dropped).
"""
from __future__ import annotations

import heapq
import zlib
from dataclasses import dataclass
from typing import Hashable, Sequence


@dataclass
class PackResult:
    lanes: list[int]          # lane per input item, -1 when hidden
    n_lanes: int
    hidden: list[int]         # input indices that did not fit


def pack_lanes(
    starts: Sequence[int],
    ends: Sequence[int],
    *,
    min_gap: int = 1,
    max_lanes: int | None = None,
) -> PackResult:
    n = len(starts)
    if len(ends) != n:
        raise ValueError("starts and ends must have equal length")
    order = sorted(range(n), key=lambda i: (starts[i], ends[i], i))
    lanes = [-1] * n
    busy: list[tuple[int, int]] = []   # (lane_end, lane)
    free: list[int] = []               # lane indices available
    n_lanes = 0
    hidden: list[int] = []
    for i in order:
        s = starts[i]
        while busy and busy[0][0] + min_gap <= s:
            _e, lane = heapq.heappop(busy)
            heapq.heappush(free, lane)
        if free:
            lane = heapq.heappop(free)
        elif max_lanes is None or n_lanes < max_lanes:
            lane = n_lanes
            n_lanes += 1
        else:
            hidden.append(i)
            continue
        lanes[i] = lane
        heapq.heappush(busy, (max(ends[i], s + 1), lane))
    hidden.sort()
    return PackResult(lanes=lanes, n_lanes=n_lanes, hidden=hidden)


def deterministic_subsample(keys: Sequence[Hashable], n: int, seed: int = 0) -> list[int]:
    """Indices of a stable pseudo-random subset of size <= n (same input -> same output)."""
    if n >= len(keys):
        return list(range(len(keys)))
    scored = sorted(
        range(len(keys)),
        key=lambda i: (zlib.crc32(f"{seed}:{keys[i]}".encode()), i),
    )
    return sorted(scored[:n])
