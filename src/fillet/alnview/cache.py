"""Small caches: a generic LRU and a window cache that fetches with margins."""
from __future__ import annotations

import threading
from collections import OrderedDict
from typing import Any, Hashable, Optional


class LRU:
    def __init__(self, maxsize: int = 64):
        self.maxsize = maxsize
        self._d: "OrderedDict[Hashable, Any]" = OrderedDict()
        self._lock = threading.Lock()

    def get(self, key: Hashable, default: Any = None) -> Any:
        with self._lock:
            if key in self._d:
                self._d.move_to_end(key)
                return self._d[key]
        return default

    def put(self, key: Hashable, value: Any) -> None:
        with self._lock:
            self._d[key] = value
            self._d.move_to_end(key)
            while len(self._d) > self.maxsize:
                self._d.popitem(last=False)

    def __contains__(self, key: Hashable) -> bool:
        with self._lock:
            return key in self._d

    def __len__(self) -> int:
        return len(self._d)

    def clear(self) -> None:
        with self._lock:
            self._d.clear()


class WindowCache:
    """Caches the result of fetching ``[lo, hi)`` for a context key.

    A request is served from cache when a stored window for the same key fully
    covers it.  Misses should fetch the *expanded* window returned by
    :meth:`expand` (request widened by ``margin_frac`` of its span on both
    sides, at least ``min_margin`` bp) so small pans stay cache hits.
    """

    def __init__(self, maxsize: int = 16, margin_frac: float = 0.5, min_margin: int = 50):
        self._lru = LRU(maxsize)
        self.margin_frac = margin_frac
        self.min_margin = min_margin
        self.hits = 0
        self.misses = 0

    def expand(self, lo: int, hi: int, bound: Optional[int] = None) -> tuple[int, int]:
        m = max(self.min_margin, int((hi - lo) * self.margin_frac))
        lo2 = max(0, lo - m)
        hi2 = hi + m
        if bound is not None:
            hi2 = min(hi2, bound)
        return lo2, hi2

    def lookup(self, key: Hashable, lo: int, hi: int):
        """Return ``(window_lo, window_hi, value)`` covering [lo, hi) or None."""
        entries = self._lru.get(key)
        if entries:
            for (wlo, whi, value) in entries:
                if wlo <= lo and hi <= whi:
                    self.hits += 1
                    return wlo, whi, value
        self.misses += 1
        return None

    def store(self, key: Hashable, lo: int, hi: int, value: Any, max_per_key: int = 3) -> None:
        entries = list(self._lru.get(key) or [])
        entries.insert(0, (lo, hi, value))
        self._lru.put(key, entries[:max_per_key])

    def invalidate(self, key: Optional[Hashable] = None) -> None:
        if key is None:
            self._lru.clear()
        else:
            self._lru.put(key, [])
