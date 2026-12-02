"""Level-of-detail machinery of :class:`~.site_map.SiteMap` (Qt side).

* :func:`feature_set` builds, once per file and process, the drawable form of a GeoJSON layer: one ``QPainterPath`` per
  feature with its bounding box, so only the features in view are drawn. Big files (finer Natural Earth packs) are built on
  a worker thread; until then the map keeps drawing the coarser tier.
* :class:`DetailLoader` asks :mod:`fillet.wizard.maptiles` for finer data of the VISIBLE area only (Terrarium elevation tiles
  and Natural Earth packs), on a thread pool, through the cache-first never-raising :class:`~fillet.wizard.maptiles.Fetcher`.
  Nothing here blocks the UI or raises when offline; results arrive as signals and the map repaints.

The HTTP layer is injectable (``DetailLoader(opener=...)``) and ``synchronous=True`` runs the jobs inline, which is how the
tests exercise it without a network or threads.
"""
from __future__ import annotations

import json
import threading
from collections import OrderedDict
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from qtpy.QtCore import QObject, QPointF, QRunnable, QThreadPool, Qt, Signal
from qtpy.QtGui import QImage, QPainterPath, QPolygonF

from fillet.wizard import maplod, maptiles
from fillet.wizard import sitemap_data as md

BBox = Tuple[float, float, float, float]
SYNC_BUILD_MAX_BYTES = 3 * 1024 * 1024          # files up to this size are built on the first paint; bigger ones on a worker
MAX_TILE_IMAGES = 220

KIND_LAND, KIND_REGIONS, KIND_LINES = "land", "regions", "lines"


class FeatureSet:
    """Drawable features of one layer file: ``items`` are ``(bbox, path, tag)``; ``tag`` is the road class for lines."""

    __slots__ = ("items", "path", "failed")

    def __init__(self, items: List[Tuple[BBox, QPainterPath, str]], path: str, failed: bool = False):
        self.items = items
        self.path = path
        self.failed = failed          # the file could not be opened (e.g. a cache pack evicted meanwhile): never cache this

    def in_view(self, lon0: float, lat0: float, lon1: float, lat1: float):
        for bbox, qpath, tag in self.items:
            if bbox[2] >= lon0 and bbox[0] <= lon1 and bbox[3] >= lat0 and bbox[1] <= lat1:
                yield qpath, tag


def _ring_path(path: QPainterPath, ring: Sequence[Tuple[float, float]]) -> None:
    if len(ring) >= 3:
        path.addPolygon(QPolygonF([QPointF(lon, lat) for lon, lat in ring]))
        path.closeSubpath()


def _bbox_of(points: Sequence[Tuple[float, float]]) -> BBox:
    lons = [p[0] for p in points]
    lats = [p[1] for p in points]
    return (min(lons), min(lats), max(lons), max(lats))


def build_feature_set(path: str, kind: str) -> FeatureSet:
    """Parse *path* (GeoJSON) into a :class:`FeatureSet`; an unreadable file gives an empty set."""
    items: List[Tuple[BBox, QPainterPath, str]] = []
    try:
        with maptiles.reading(path), open(path, "r", encoding="utf-8") as fh:        # a pack being read is not pruned
            data = json.load(fh)
        for f in data.get("features", []):
            geom = f.get("geometry") or {}
            gtype = geom.get("type")
            coords = geom.get("coordinates") or []
            props = f.get("properties") or {}
            if kind == KIND_LINES:
                parts = [coords] if gtype == "LineString" else coords if gtype == "MultiLineString" else []
                for part in parts:
                    pts = [(float(c[0]), float(c[1])) for c in part if len(c) >= 2]
                    if len(pts) >= 2:
                        qp = QPainterPath()
                        qp.addPolygon(QPolygonF([QPointF(x, y) for x, y in pts]))
                        items.append((_bbox_of(pts), qp, str(props.get("type", ""))))
                continue
            polys = [coords] if gtype == "Polygon" else coords if gtype == "MultiPolygon" else []
            for poly in polys:
                if not poly:
                    continue
                qp = QPainterPath()
                qp.setFillRule(Qt.FillRule.OddEvenFill)
                outer = [(float(c[0]), float(c[1])) for c in poly[0]]
                if len(outer) < 3:
                    continue
                _ring_path(qp, outer)
                if kind == KIND_REGIONS:
                    for hole in poly[1:]:
                        _ring_path(qp, [(float(c[0]), float(c[1])) for c in hole])
                items.append((_bbox_of(outer), qp, ""))
    except OSError:
        return FeatureSet([], path, failed=True)
    except (ValueError, KeyError, TypeError, IndexError):
        items = []
    return FeatureSet(items, path)


_SETS: "OrderedDict[Tuple[str, str], FeatureSet]" = OrderedDict()
_SETS_LOCK = threading.Lock()
_BUILDING: Set[Tuple[str, str]] = set()


def cached_feature_set(path: str, kind: str) -> Optional[FeatureSet]:
    with _SETS_LOCK:
        return _SETS.get((path, kind))


def _store_set(fs: FeatureSet, kind: str) -> None:
    with _SETS_LOCK:
        _SETS[(fs.path, kind)] = fs
        while len(_SETS) > 12:
            _SETS.popitem(last=False)


def feature_set(path, kind: str, loader: Optional["DetailLoader"] = None) -> Optional[FeatureSet]:
    """The feature set of *path*: cached, else built now when the file is small, else ``None`` while a worker builds it
    (through *loader*; without a loader a big file is built inline)."""
    key = (str(path), kind)
    got = cached_feature_set(*key)
    if got is not None:
        return got
    try:
        size = path.stat().st_size
    except OSError:
        return None
    if size <= SYNC_BUILD_MAX_BYTES or loader is None:
        fs = build_feature_set(str(path), kind)
        if fs.failed:                                 # the file vanished or could not be read: no empty layer is cached
            return None
        _store_set(fs, kind)
        return fs
    loader.build_async(str(path), kind)
    return None


def _qimage_to_rgb_array(img: QImage):
    import numpy as np
    img = img.convertToFormat(QImage.Format.Format_RGB888)
    w, h, bpl = img.width(), img.height(), img.bytesPerLine()
    ptr = img.constBits()
    ptr.setsize(h * bpl)
    return np.frombuffer(ptr, dtype=np.uint8).reshape(h, bpl)[:, : w * 3].reshape(h, w, 3).copy()


def decode_tile(png: bytes, z: int, y: int) -> Optional[QImage]:
    """A Terrarium PNG as a shaded, tinted image whose rows are equal steps of latitude; ``None`` when it cannot be read."""
    img = QImage.fromData(png, "PNG")
    if img.isNull():
        return None
    try:
        rgb = _qimage_to_rgb_array(img)
        heights = maplod.tile_to_equirect(maplod.terrarium_heights(rgb), z, y)
        out = maplod.render_tile_rgb(heights, z, y)
    except Exception:                                                  # noqa: BLE001 - a bad tile is just skipped
        return None
    h, w = out.shape[:2]
    return QImage(out.data, w, h, w * 3, QImage.Format.Format_RGB888).copy()


class _Signals(QObject):
    tileReady = Signal(int, int, int, object)
    packReady = Signal(str)
    setBuilt = Signal(str, str)
    jobDone = Signal()


class _Job(QRunnable):
    def __init__(self, fn, sig: _Signals):
        super().__init__()
        self.fn, self.sig = fn, sig
        self.setAutoDelete(True)

    def run(self) -> None:
        try:
            self.fn()
        except Exception:                                              # noqa: BLE001 - background work never raises
            pass
        finally:
            try:
                self.sig.jobDone.emit()
            except RuntimeError:
                pass


class DetailLoader(QObject):
    """Background fetching of finer map detail for the visible area. See the module docstring."""

    changed = Signal()                       # new data arrived: repaint
    statusChanged = Signal(str, str)         # ("Detail: ...", mode note)

    def __init__(self, parent: Optional[QObject] = None, fetcher: Optional[maptiles.Fetcher] = None,
                 opener: Any = None, cache: Optional[maptiles.DiskCache] = None,
                 enabled: bool = maptiles.FETCH_DETAIL_DEFAULT, synchronous: bool = False,
                 online_limit_km: float = maptiles.ONLINE_LIMIT_DEFAULT_KM) -> None:
        super().__init__(parent)
        self.fetcher = fetcher or maptiles.Fetcher(cache=cache, opener=opener, enabled=enabled)
        self.fetcher.enabled = bool(enabled)
        if parent is not None:
            # when the map (or the wizard that holds it) is destroyed, abandon every download so the thread pool's destructor
            # never waits for one; the lambda holds only the fetcher, not this object
            fetcher_ref = self.fetcher
            parent.destroyed.connect(lambda *_a, f=fetcher_ref: f.close())
        self.synchronous = bool(synchronous)
        self.terrarium = maptiles.TerrariumProvider(limit_km=online_limit_km)
        self.packs = maptiles.VectorPackProvider()
        self.tiles: "OrderedDict[Tuple[int, int, int], QImage]" = OrderedDict()
        self._pending: Set[Any] = set()
        self._failed: Dict[Any, float] = {}
        self._pool = QThreadPool(self)
        self._pool.setMaxThreadCount(2)
        self._sig = _Signals(self)
        self._sig.tileReady.connect(self._on_tile)
        self._sig.packReady.connect(self._on_pack)
        self._sig.setBuilt.connect(self._on_set_built)
        self._sig.jobDone.connect(self._on_job_done)
        self._last_status: Tuple[str, str] = ("", "")
        self._online_used = False
        self.max_zoom = maplod.TILE_MAX_ZOOM
        self._view_bbox: Optional[BBox] = None

    # ------------------------------------------------------------------ settings
    @property
    def enabled(self) -> bool:
        return self.fetcher.enabled

    def set_enabled(self, on: bool) -> None:
        self.fetcher.enabled = bool(on)
        if on:
            self.fetcher.reset_offline()
        self._refresh_status()
        self.changed.emit()

    @property
    def online_limit_km(self) -> int:
        """The privacy limit: online elevation tiles are never requested finer than this ground size (km)."""
        return self.terrarium.limit_km

    def set_online_limit_km(self, km: float) -> None:
        km = maptiles.normalise_online_limit(km)
        if km == self.terrarium.limit_km:
            return
        self.terrarium.limit_km = km
        self._failed.clear()
        self._refresh_status()
        self.changed.emit()

    def is_limited(self, bbox: Optional[BBox], scale: float) -> bool:
        """Whether the view wants finer elevation tiles than the privacy limit lets it request online."""
        if bbox is None or not scale:
            return False
        want = maplod.tile_zoom(scale, self.max_zoom)
        return bool(want) and want > maplod.view_online_zoom(bbox, self.online_limit_km, self.max_zoom)

    @property
    def cache(self) -> maptiles.DiskCache:
        return self.fetcher.cache

    def cancel_pending(self) -> None:
        """Abandon downloads in flight and queued ones (the map was hidden or closed). Requests can be made again later."""
        self.fetcher.cancel_pending()
        try:
            self._pool.clear()
        except RuntimeError:
            pass
        self._pending = {k for k in self._pending if k and k[0] == "set"}       # queued downloads are gone; builds continue

    def shutdown(self) -> None:
        """Abandon everything for good (the map is being closed or destroyed)."""
        self.fetcher.close()
        self.cancel_pending()

    # ------------------------------------------------------------------ views
    def tile_images(self, target_zoom: int, min_zoom: Optional[int] = None) -> List[Tuple[Tuple[int, int, int], QImage]]:
        """Stored tile images worth drawing at *target_zoom*, coarse first (down to two levels coarser, or *min_zoom* when
        that is coarser still: the privacy-limited views are drawn upscaled from the finest allowed level). Empty when
        fetching is switched off."""
        if not self.enabled:
            return []
        lo = target_zoom - 2 if min_zoom is None else min(target_zoom - 2, min_zoom)
        return sorted(((k, v) for k, v in self.tiles.items() if lo <= k[0] <= target_zoom), key=lambda kv: kv[0][0])

    def request_view(self, bbox: BBox, scale: float, layers: Dict[str, bool]) -> None:
        """Ask for the data the view needs at its zoom: elevation tiles and the Natural Earth packs of the layers that are
        on. Cheap, never blocks; safe to call repeatedly."""
        if not self.enabled:
            self._refresh_status()
            return
        if layers.get(md.LAYER_ELEVATION):
            # allowed levels: cache first, then the network; a request only ever names a tile at least limit_km wide
            wanted = maplod.choose_tiles(bbox, scale, max_zoom=self.max_zoom, limit_km=self.online_limit_km)
            # finer levels than the limit: whatever is already cached is shown (upscaled), never requested
            wanted += [t for t in maplod.choose_tiles(bbox, scale, max_zoom=self.max_zoom) if t not in wanted]
            for z, x, y in wanted:
                key = (z, x, y)
                if key in self.tiles or key in self._pending or self._recently_failed(key):
                    continue
                self._submit(key, lambda k=key: self._tile_job(k))
        for layer in (md.LAYER_LAND, md.LAYER_COUNTRIES, md.LAYER_STATES, md.LAYER_ROADS, md.LAYER_PLACES):
            if not layers.get(layer):
                continue
            pack = maplod.wanted_pack(layer, scale, self.cache)
            if pack is None or ("pack", pack) in self._pending or self._recently_failed(("pack", pack)):
                continue
            self._submit(("pack", pack), lambda p=pack: self._pack_job(p))
        self._refresh_status()

    def build_async(self, path: str, kind: str) -> None:
        key = ("set", path, kind)
        if key in self._pending:
            return
        self._submit(key, lambda: self._build_job(path, kind))

    # ------------------------------------------------------------------ jobs (worker threads)
    def _tile_job(self, key: Tuple[int, int, int]) -> None:
        z, x, y = key
        gen = self.fetcher.generation
        if self.terrarium.allowed(key):
            png = self.fetcher.get(self.terrarium, key)
        else:                                                   # finer than the privacy limit: the cache only, no request
            png = self.fetcher.cached(self.terrarium, key)
        if not png and self.fetcher.generation != gen:          # abandoned, not failed: no back-off mark
            return
        img = decode_tile(png, z, y) if png else None
        self._sig.tileReady.emit(z, x, y, img)

    def _pack_job(self, pack: str) -> None:
        gen = self.fetcher.generation
        data = self.fetcher.get(self.packs, pack)
        if not data and self.fetcher.generation != gen:
            return
        self._sig.packReady.emit(pack if data else "")
        if not data:
            self._failed[("pack", pack)] = self.fetcher._clock()

    def _build_job(self, path: str, kind: str) -> None:
        fs = build_feature_set(path, kind)
        if not fs.failed:
            _store_set(fs, kind)
        self._sig.setBuilt.emit(path, kind)

    def _recently_failed(self, key: Any) -> bool:
        t = self._failed.get(key)
        return t is not None and self.fetcher._clock() - t < self.fetcher.backoff_s

    def _submit(self, key: Any, fn) -> None:
        self._pending.add(key)

        def wrapped(k=key, f=fn):
            try:
                f()
            finally:
                self._pending.discard(k)
        if self.synchronous:
            wrapped()
            self._sig.jobDone.emit()
        else:
            self._pool.start(_Job(wrapped, self._sig))

    # ------------------------------------------------------------------ results (GUI thread)
    def _on_tile(self, z: int, x: int, y: int, img: Any) -> None:
        if img is None:
            self._failed[(z, x, y)] = self.fetcher._clock()
        else:
            self.tiles[(z, x, y)] = img
            self._online_used = True
            while len(self.tiles) > MAX_TILE_IMAGES:
                self.tiles.popitem(last=False)
        self._refresh_status()
        self.changed.emit()

    def _on_pack(self, pack: str) -> None:
        if pack:
            self._online_used = True
        self._refresh_status()
        self.changed.emit()

    def _on_set_built(self, _path: str, _kind: str) -> None:
        self.changed.emit()

    def _on_job_done(self) -> None:
        self._refresh_status()

    # ------------------------------------------------------------------ status
    def busy(self) -> bool:
        return bool(self._pending)

    def have_online_data(self, scale: float = 0.0, layers: Optional[Dict[str, bool]] = None) -> bool:
        """Whether finer-than-bundled data are in use for this view (a tile image or a pack file for a layer that is on)."""
        if not self.enabled:
            return False
        if layers is None or layers.get(md.LAYER_ELEVATION):
            z = maplod.tile_zoom(scale, self.max_zoom) if scale else 0
            if z:
                lo = z - 2
                if self._view_bbox is not None:
                    lo = min(lo, maplod.view_online_zoom(self._view_bbox, self.online_limit_km, self.max_zoom))
                if any(lo <= k[0] <= z for k in self.tiles):
                    return True
        for layer in (md.LAYER_LAND, md.LAYER_COUNTRIES, md.LAYER_STATES, md.LAYER_ROADS, md.LAYER_PLACES):
            if layers is not None and not layers.get(layer):
                continue
            got = maplod.resolve_tier(layer, scale, self.cache)
            if got is not None and got[0].pack:
                return True
        return False

    def status_texts(self, scale: float = 0.0, layers: Optional[Dict[str, bool]] = None) -> Tuple[str, str]:
        line = maptiles.detail_status(self.enabled, self.fetcher.state, self.have_online_data(scale, layers), self.busy())
        if (self.enabled and (layers is None or layers.get(md.LAYER_ELEVATION))
                and self.is_limited(self._view_bbox, scale)):
            line = maptiles.online_limit_note(self.online_limit_km)
        return line, maptiles.mode_note(self.enabled, self.fetcher.state)

    def set_view_context(self, scale: float, layers: Dict[str, bool], bbox: Optional[BBox] = None) -> None:
        self._ctx = (scale, dict(layers))
        self._view_bbox = bbox
        self._refresh_status()

    def _refresh_status(self) -> None:
        scale, layers = getattr(self, "_ctx", (0.0, None))
        texts = self.status_texts(scale, layers)
        if texts != self._last_status:
            self._last_status = texts
            self.statusChanged.emit(*texts)

    def wait_idle(self, timeout_ms: int = 5000) -> bool:
        """Wait for the background jobs and deliver their results (tests, screenshots)."""
        from qtpy.QtWidgets import QApplication
        ok = self._pool.waitForDone(timeout_ms)
        for _ in range(3):
            QApplication.processEvents()
        return ok
