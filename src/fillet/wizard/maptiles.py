"""Optional online map detail for the Map step (no Qt): a disk cache, a pluggable provider and a safe fetcher.

The bundled basemap always works offline. When the user allows it (Settings toggle "Fetch finer map detail when
online"; the default is :data:`FETCH_DETAIL_DEFAULT`) the map can ask a *provider* for finer data of the visible area only, as the view zooms:

* :class:`TerrariumProvider` - elevation and bathymetry as 256 px terrain-RGB ("Terrarium") PNG tiles from the AWS Open
  Data "Terrain Tiles" set (``s3.amazonaws.com/elevation-tiles-prod``). No key. Terms: the tiles are a composite of public
  and open sources (SRTM, GEBCO, ETOPO1, NED, ArcticDEM and others); the AWS registry lists the licence as "public data
  with attribution to the sources" (https://registry.opendata.aws/terrain-tiles/), so the map says so (see
  :data:`TERRARIUM_ATTRIBUTION`).
* :class:`VectorPackProvider` - Natural Earth GeoJSON (public domain) for finer coastlines, countries, states and
  provinces, populated places and major roads, from the ``nvkelso/natural-earth-vector`` GitHub mirror. Each download is
  slimmed (needed properties only, coordinates rounded) before it is cached, so the cache stays small.

Everything goes through :class:`Fetcher`, which never raises: a timeout, a refused connection, a bad status or an oversized
body just returns ``None`` and the fetcher then stays "offline" for THAT HOST for a short back-off period so the UI is not
retried on every repaint (a 4xx answer such as a missing tile is not a connection problem and does not back off). Every
request has an overall wall-clock deadline (a tile 20 s, a pack 120 s), redirects must stay on https, and
:meth:`Fetcher.cancel_pending` / :meth:`Fetcher.close` abandon requests in flight. Downloaded files live in :class:`DiskCache` under ``$XDG_CACHE_HOME/fillet/map`` (``~/.cache/fillet/map``)
with a hard size cap; the oldest-used files are removed first. The HTTP layer is one injectable callable
(``opener(url, timeout, max_bytes) -> bytes``), which is how the tests run without a network.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import threading
import time
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

#: THE default of "Fetch finer map detail when online" (the Map step's Layers panel). One place: the map widget, the loader and
#: the Map step help text all read it. A saved user choice (QSettings) always wins over it.
#: OFF (opt-in): nothing leaves the machine until the user ticks the box, because tile requests tell the provider roughly
#: where the user is looking (site privacy). Tyler approved this default on 2026-12-01.
FETCH_DETAIL_DEFAULT = False

#: Wording of the opt-in control and its first-use note (single source for the layer panel, the Map page and the docs).
FETCH_LABEL = "Enable finer map detail (sends map tile locations to AWS; pack downloads go to GitHub)"
FETCH_TOOLTIP = ("Off by default. When on, the map asks AWS for finer terrain tiles as you zoom, and GitHub for outline packs. "
                 "A tile request names a map square and your IP address, nothing else.")
NOTE_FIRST_USE = ("Finer map detail is optional: when you tick it, tile requests name a map square (about 20 km or larger) "
                  "and your IP address are sent to AWS. Leave it off to keep everything on this machine.")

DEFAULT_CACHE_CAP_MB = 400
DEFAULT_TIMEOUT_S = 6.0                 # per socket operation (connect, each read)
TILE_DEADLINE_S = 20.0                  # wall-clock cap for one tile, whatever the link does
PACK_DEADLINE_S = 120.0                 # wall-clock cap for one Natural Earth pack (up to ~130 MB)
READ_CHUNK = 64 * 1024
OFFLINE_BACKOFF_S = 45.0
#: A generic client string: no contact address, user name, host name or location. Tests assert there is no "@" in it.
USER_AGENT = "Fillet-map/1.1"

#: Privacy limit on online elevation tiles ("Finest online detail (tile size on the ground)"). An online tile request names
#: only z/x/y of the fixed global XYZ grid, so a request can reveal no more than "somewhere inside this tile". The limit is
#: the smallest tile (ground width, km) that may be requested; finer views are drawn from cached or bundled data, upscaled.
ONLINE_LIMIT_CHOICES_KM = (10, 20, 50)
ONLINE_LIMIT_DEFAULT_KM = 20
#: "About N km": a tile within 5 % of the limit counts as meeting it (at the equator z=11 is 19.6 km and is the 20 km level,
#: z=12 is 9.8 km and is the 10 km level).
ONLINE_LIMIT_TOLERANCE = 0.95
EQUATOR_KM = 40075.0
MAX_ONLINE_ZOOM = 12


def normalise_online_limit(value: Any) -> int:
    """The nearest allowed limit in km for *value* (anything unusable gives the default)."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ONLINE_LIMIT_DEFAULT_KM
    return min(ONLINE_LIMIT_CHOICES_KM, key=lambda c: abs(c - v)) if v == v else ONLINE_LIMIT_DEFAULT_KM


def _clamp_lat(lat: float) -> float:
    return max(-85.05112878, min(85.05112878, float(lat)))


def tile_width_km(z: int, lat: float) -> float:
    """Ground width of a tile at zoom *z* and latitude *lat* (degrees)."""
    return EQUATOR_KM * math.cos(math.radians(_clamp_lat(lat))) / (2.0 ** z)


def max_online_zoom(lat: float, limit_km: float = ONLINE_LIMIT_DEFAULT_KM, max_zoom: int = MAX_ONLINE_ZOOM) -> int:
    """The finest zoom whose tiles are still at least *limit_km* wide (within :data:`ONLINE_LIMIT_TOLERANCE`) at latitude
    *lat*: ``floor(log2(40075 * cos(lat) / (limit * tolerance)))``, clamped to ``0 .. max_zoom``."""
    arg = EQUATOR_KM * math.cos(math.radians(_clamp_lat(lat))) / (float(limit_km) * ONLINE_LIMIT_TOLERANCE)
    if arg < 1.0:
        return 0
    return max(0, min(int(max_zoom), int(math.floor(math.log2(arg)))))


def tile_poleward_lat(z: int, y: int) -> float:
    """The latitude of the tile's edge nearest a pole (where the tile is narrowest on the ground): the strict choice."""
    box = tile_bounds(z, 0, y)
    return box[3] if abs(box[3]) > abs(box[1]) else box[1]


def online_tile_allowed(z: int, y: int, limit_km: float = ONLINE_LIMIT_DEFAULT_KM) -> bool:
    """Whether the online tile ``(z, *, y)`` may be requested under the privacy limit."""
    return z <= max_online_zoom(tile_poleward_lat(z, y), limit_km)


def online_limit_note(limit_km: float) -> str:
    return "Online detail limited to ~%g km tiles to protect site locations" % limit_km

TERRARIUM_URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
TERRARIUM_ATTRIBUTION = ("Elevation and bathymetry detail: AWS Open Data Terrain Tiles (Terrarium), a composite of SRTM, "
                         "GEBCO, ETOPO1, NED and other public sources; see https://registry.opendata.aws/terrain-tiles/")
NE_URL = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/{name}"
NE_ATTRIBUTION = "Vector detail: Natural Earth (public domain), https://www.naturalearthdata.com/"

Opener = Callable[[str, float, int], bytes]


class NotAvailable(OSError):
    """The server answered but has nothing for this item (a 4xx other than 408/429): no connectivity problem."""


class Cancelled(OSError):
    """The request was abandoned (the map was closed or left): neither a failure nor a reason to go offline."""


_READING: Dict[str, int] = {}
_READING_LOCK = threading.Lock()


class reading:
    """Context manager: *path* is being read, so a cache prune must not evict it."""

    def __init__(self, path: Any) -> None:
        self.path = str(path)

    def __enter__(self) -> "reading":
        with _READING_LOCK:
            _READING[self.path] = _READING.get(self.path, 0) + 1
        return self

    def __exit__(self, *_exc: Any) -> None:
        with _READING_LOCK:
            n = _READING.get(self.path, 0) - 1
            if n > 0:
                _READING[self.path] = n
            else:
                _READING.pop(self.path, None)


def _being_read(path: Any) -> bool:
    with _READING_LOCK:
        return str(path) in _READING


# ------------------------------------------------------------------------------------------------ cache location

def cache_root(environ: Optional[Dict[str, str]] = None) -> Path:
    """``$XDG_CACHE_HOME/fillet/map`` (``~/.cache/fillet/map`` when the variable is unset or empty)."""
    env = os.environ if environ is None else environ
    base = env.get("XDG_CACHE_HOME") or ""
    root = Path(base) if base and os.path.isabs(base) else Path(env.get("HOME") or os.path.expanduser("~")) / ".cache"
    return root / "fillet" / "map"


def cache_cap_bytes(environ: Optional[Dict[str, str]] = None) -> int:
    """The hard cap on the cache: ``FILLET_MAP_CACHE_MB`` (default 400 MB, at least 8 MB)."""
    env = os.environ if environ is None else environ
    try:
        mb = float(env.get("FILLET_MAP_CACHE_MB", DEFAULT_CACHE_CAP_MB))
    except (TypeError, ValueError):
        mb = DEFAULT_CACHE_CAP_MB
    return int(max(8.0, mb) * 1024 * 1024)


class DiskCache:
    """Flat file cache with a byte cap. Keys are strings; ``get`` refreshes the entry's use time, ``put`` evicts the
    least recently used files until the total is within the cap. Every method swallows OS errors."""

    def __init__(self, root: Optional[Path] = None, cap_bytes: Optional[int] = None) -> None:
        self.root = Path(root) if root is not None else cache_root()
        self.cap = int(cap_bytes if cap_bytes is not None else cache_cap_bytes())
        self._lock = threading.Lock()

    def path(self, key: str) -> Path:
        digest = hashlib.sha1(key.encode("utf-8")).hexdigest()
        safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in key)[:60]
        return self.root / digest[:2] / ("%s_%s" % (digest[:10], safe))

    def has(self, key: str) -> bool:
        return self.path(key).is_file()

    def get(self, key: str) -> Optional[bytes]:
        p = self.path(key)
        try:
            data = p.read_bytes()
            os.utime(p, None)
            return data
        except OSError:
            return None

    def touch(self, key: str, min_age_s: float = 30.0) -> None:
        """Mark an entry as used now (LRU) without reading it; at most once per *min_age_s* per file."""
        p = self.path(key)
        try:
            if time.time() - p.stat().st_mtime >= min_age_s:
                os.utime(p, None)
        except OSError:
            pass

    def put(self, key: str, data: bytes) -> bool:
        p = self.path(key)
        with self._lock:
            try:
                p.parent.mkdir(parents=True, exist_ok=True)
                tmp = p.with_name(p.name + ".part")
                tmp.write_bytes(data)
                os.replace(tmp, p)
            except OSError:
                return False
            self._prune_locked(keep=p)
        return True

    def entries(self) -> List[Tuple[Path, int, float]]:
        out: List[Tuple[Path, int, float]] = []
        try:
            for f in self.root.rglob("*"):
                if f.is_file() and not f.name.endswith(".part"):
                    st = f.stat()
                    out.append((f, st.st_size, st.st_mtime))
        except OSError:
            pass
        return out

    def size(self) -> int:
        return sum(s for _p, s, _t in self.entries())

    def _prune_locked(self, keep: Optional[Path] = None) -> int:
        entries = self.entries()
        total = sum(s for _p, s, _t in entries)
        removed = 0
        for f, size, _t in sorted(entries, key=lambda e: e[2]):
            if total <= self.cap:
                break
            if (keep is not None and f == keep) or _being_read(f):
                continue
            try:
                f.unlink()
            except OSError:
                continue
            total -= size
            removed += 1
        return removed

    def prune(self) -> int:
        with self._lock:
            return self._prune_locked()

    def clear(self) -> int:
        n = 0
        for f, _s, _t in self.entries():
            try:
                f.unlink()
                n += 1
            except OSError:
                pass
        return n


# ------------------------------------------------------------------------------------------------ HTTP

def _https_only_redirects():
    """An urllib opener whose redirects must stay on https (the first URL is checked by the caller)."""
    import urllib.error
    import urllib.request

    class _HttpsOnly(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            if not str(newurl).lower().startswith("https://"):
                raise urllib.error.URLError("redirect to a non-https address refused")
            return super().redirect_request(req, fp, code, msg, headers, newurl)

    return urllib.request.build_opener(_HttpsOnly)


def urllib_opener(url: str, timeout: float, max_bytes: int, deadline_s: Optional[float] = None,
                  cancelled: Optional[Callable[[], bool]] = None, clock: Callable[[], float] = time.monotonic) -> bytes:
    """The real HTTP layer: https only (also after redirects), a per-socket timeout, an OVERALL wall-clock deadline
    (*deadline_s*), a body-size limit, and a *cancelled* callable checked every chunk. Raises on any failure (Fetcher
    catches it): :class:`NotAvailable` for a 4xx answer, :class:`Cancelled` when abandoned."""
    import urllib.error
    import urllib.request
    if os.environ.get("PYTEST_CURRENT_TEST") and not os.environ.get("FILLET_MAP_ALLOW_NETWORK_IN_TESTS"):
        raise OSError("map network access is disabled while testing")
    if not url.lower().startswith("https://"):
        raise ValueError("only https is used for map data")
    start = clock()

    def check() -> None:
        if cancelled is not None and cancelled():
            raise Cancelled("abandoned")
        if deadline_s is not None and clock() - start > deadline_s:
            raise TimeoutError("took longer than %g s" % deadline_s)

    check()
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with _https_only_redirects().open(req, timeout=timeout) as resp:      # noqa: S310 - https enforced above
            status = getattr(resp, "status", 200)
            if status != 200:
                raise OSError("HTTP %s" % status)
            chunks: List[bytes] = []
            total = 0
            while True:
                check()
                block = resp.read(min(READ_CHUNK, max_bytes + 1 - total))
                if not block:
                    break
                chunks.append(block)
                total += len(block)
                if total > max_bytes:
                    raise OSError("response larger than %d bytes" % max_bytes)
    except urllib.error.HTTPError as exc:
        if 400 <= exc.code < 500 and exc.code not in (408, 429):
            raise NotAvailable("HTTP %s" % exc.code)
        raise
    return b"".join(chunks)


# ------------------------------------------------------------------------------------------------ providers

class Provider:
    """What a source of map detail provides: a name, an attribution line, a size limit and a URL per key."""

    name = "provider"
    attribution = ""
    max_bytes = 4 * 1024 * 1024
    deadline_s = TILE_DEADLINE_S

    def url(self, key: Any) -> str:                                   # pragma: no cover - interface
        raise NotImplementedError

    def cache_key(self, key: Any) -> str:
        return "%s/%s" % (self.name, "/".join(str(k) for k in (key if isinstance(key, tuple) else (key,))))

    def transform(self, key: Any, data: bytes) -> bytes:
        """Post-process a download before it is cached (default: unchanged)."""
        return data

    def allowed(self, key: Any) -> bool:
        """Whether *key* may be requested over the network at all (the privacy limit); cached data are always readable."""
        return True


class TerrariumProvider(Provider):
    """Terrain-RGB tiles (``key = (z, x, y)``); height in metres = ``R * 256 + G + B / 256 - 32768``."""

    name = "terrarium"
    attribution = TERRARIUM_ATTRIBUTION
    max_bytes = 600 * 1024
    max_zoom = 12

    def __init__(self, template: str = TERRARIUM_URL, limit_km: float = ONLINE_LIMIT_DEFAULT_KM) -> None:
        self.template = template
        self.limit_km = normalise_online_limit(limit_km)

    def url(self, key: Tuple[int, int, int]) -> str:
        z, x, y = key
        return self.template.format(z=int(z), x=int(x), y=int(y))

    def allowed(self, key: Tuple[int, int, int]) -> bool:
        """Online requests only down to tiles of at least :attr:`limit_km` on the ground (see :func:`online_tile_allowed`)."""
        try:
            z, _x, y = (int(k) for k in key)
        except (TypeError, ValueError):
            return False
        return online_tile_allowed(z, y, self.limit_km)


#: Natural Earth source files for the detail packs, by pack name, and the layer each feeds.
NE_PACKS: Dict[str, Tuple[str, str]] = {
    "ne_10m_land": ("ne_10m_land.geojson", "land"),
    "ne_50m_countries": ("ne_50m_admin_0_countries.geojson", "countries"),
    "ne_10m_countries": ("ne_10m_admin_0_countries.geojson", "countries"),
    "ne_50m_states": ("ne_50m_admin_1_states_provinces.geojson", "states"),
    "ne_10m_states": ("ne_10m_admin_1_states_provinces.geojson", "states"),
    "ne_10m_roads": ("ne_10m_roads.geojson", "roads"),
    "ne_10m_places": ("ne_10m_populated_places_simple.geojson", "places"),
}
MAJOR_ROAD_TYPES = ("Major Highway", "Secondary Highway")


def _round_coords(obj: Any, nd: int = 3) -> Any:
    if isinstance(obj, (list, tuple)):
        if obj and isinstance(obj[0], (int, float)):
            return [round(float(v), nd) for v in obj[:2]]
        return [_round_coords(o, nd) for o in obj]
    return obj


def slim_pack(pack: str, raw: bytes) -> bytes:
    """Reduce a Natural Earth GeoJSON download to what the map draws (needed properties, 3 decimal places; roads: major and
    secondary highways only). Returns compact GeoJSON bytes; raises ``ValueError`` for a body that is not GeoJSON."""
    layer = NE_PACKS[pack][1]
    try:
        data = json.loads(raw.decode("utf-8"))
        features = data["features"]
    except (ValueError, KeyError, TypeError, UnicodeDecodeError) as exc:
        raise ValueError("not a GeoJSON feature collection: %s" % exc)
    keep_props = {"land": (), "countries": ("name", "NAME"), "states": ("name", "NAME", "admin", "ADMIN"),
                  "roads": ("type", "name"),
                  "places": ("name", "adm0name", "pop_max", "scalerank", "featurecla", "latitude", "longitude")}[layer]
    out: List[Dict[str, Any]] = []
    for f in features:
        geom = f.get("geometry") or {}
        props = f.get("properties") or {}
        if layer == "roads" and str(props.get("type", "")) not in MAJOR_ROAD_TYPES:
            continue
        if not geom.get("coordinates"):
            continue
        slim = {k: props[k] for k in keep_props if k in props}
        if layer in ("countries", "states"):
            slim["name"] = str(props.get("name") or props.get("NAME") or "")
            slim.pop("NAME", None)
            if layer == "states":
                slim["admin"] = str(props.get("admin") or props.get("ADMIN") or "")
                slim.pop("ADMIN", None)
        out.append({"type": "Feature", "properties": slim,
                    "geometry": {"type": geom.get("type"), "coordinates": _round_coords(geom["coordinates"])}})
    return json.dumps({"type": "FeatureCollection", "features": out}, separators=(",", ":")).encode("utf-8")


class VectorPackProvider(Provider):
    """A Natural Earth GeoJSON pack (``key = pack name`` from :data:`NE_PACKS`); the download is slimmed before caching."""

    name = "nepack"
    attribution = NE_ATTRIBUTION
    max_bytes = 130 * 1024 * 1024
    deadline_s = PACK_DEADLINE_S

    def url(self, key: str) -> str:
        return NE_URL.format(name=NE_PACKS[key][0])

    def transform(self, key: str, data: bytes) -> bytes:
        return slim_pack(key, data)


# ------------------------------------------------------------------------------------------------ fetcher

class Fetcher:
    """Cache-first, never-raising access to a provider. Thread-safe.

    ``enabled`` is the user's setting. ``state`` is ``"idle"`` (nothing tried yet), ``"online"`` (the last request worked)
    or ``"offline"`` (the last request failed; no new request is made for ``backoff_s`` seconds, cached data are still
    served). ``from_cache`` and ``from_network`` count served items, for the status line."""

    def __init__(self, cache: Optional[DiskCache] = None, opener: Optional[Opener] = None, enabled: bool = True,
                 timeout_s: float = DEFAULT_TIMEOUT_S, backoff_s: float = OFFLINE_BACKOFF_S,
                 clock: Callable[[], float] = time.monotonic) -> None:
        self.cache = cache if cache is not None else DiskCache()
        self.opener: Opener = opener or urllib_opener
        self.enabled = bool(enabled)
        self.timeout_s = float(timeout_s)
        self.backoff_s = float(backoff_s)
        self._clock = clock
        self._lock = threading.Lock()
        self._offline_until: Dict[str, float] = {}      # per host: one host failing does not stop the others
        self._gen = 0                                   # bumped by cancel_pending(): requests started before it are abandoned
        self._closed = False
        self.state = "idle"
        self.from_cache = 0
        self.from_network = 0
        self.failures = 0
        self.blocked = 0                                # requests refused by the privacy limit (never sent)

    # -- state
    @staticmethod
    def host_of(provider: Provider, key: Any) -> str:
        from urllib.parse import urlparse
        try:
            return urlparse(provider.url(key)).hostname or ""
        except Exception:                                              # noqa: BLE001
            return ""

    def is_offline(self, host: Optional[str] = None) -> bool:
        """Whether *host* is in its back-off period (no host given: whether any host is)."""
        now = self._clock()
        with self._lock:
            if host is None:
                return any(now < t for t in self._offline_until.values())
            return now < self._offline_until.get(host, 0.0)

    def reset_offline(self) -> None:
        with self._lock:
            self._offline_until.clear()
            if self.state == "offline":
                self.state = "idle"

    def may_request(self, host: Optional[str] = None) -> bool:
        return self.enabled and not self._closed and not self.is_offline(host)

    # -- cancelling
    @property
    def generation(self) -> int:
        return self._gen

    def cancel_pending(self) -> None:
        """Abandon every request in flight (they stop within one chunk) and every one waiting; new requests still work."""
        with self._lock:
            self._gen += 1

    def close(self) -> None:
        """Abandon everything for good (the map is being destroyed). Cache reads still work."""
        self._closed = True
        self.cancel_pending()

    # -- access
    def cached(self, provider: Provider, key: Any) -> Optional[bytes]:
        """Cache only; never touches the network, whatever the setting."""
        data = self.cache.get(provider.cache_key(key))
        if data is not None:
            with self._lock:
                self.from_cache += 1
        return data

    def get(self, provider: Provider, key: Any) -> Optional[bytes]:
        """Cached bytes, else downloaded bytes (stored in the cache), else ``None``. Never raises."""
        data = self.cached(provider, key)
        host = self.host_of(provider, key)
        if data is not None or not self.may_request(host):
            return data
        if not provider.allowed(key):                                  # privacy limit: finer than allowed is never requested
            with self._lock:
                self.blocked += 1
            return None
        gen = self._gen

        def cancelled() -> bool:
            return self._closed or self._gen != gen

        try:
            if self.opener is urllib_opener:
                raw = urllib_opener(provider.url(key), self.timeout_s, provider.max_bytes,
                                    deadline_s=provider.deadline_s, cancelled=cancelled, clock=time.monotonic)
            else:
                raw = self.opener(provider.url(key), self.timeout_s, provider.max_bytes)
            if cancelled():
                return None
            data = provider.transform(key, raw)
            if cancelled():
                return None
        except Cancelled:
            return None
        except NotAvailable:                                           # the server has nothing for this item: not "offline"
            with self._lock:
                self.failures += 1
            return None
        except Exception:                                              # noqa: BLE001 - any failure means "no detail"
            with self._lock:
                self.failures += 1
                self.state = "offline"
                self._offline_until[host] = self._clock() + self.backoff_s
            return None
        self.cache.put(provider.cache_key(key), data)
        with self._lock:
            self.from_network += 1
            self.state = "online"
        return data


# ------------------------------------------------------------------------------------------------ status text

STATUS_BUNDLED = "Detail: bundled"
STATUS_CACHED = "Detail: online tiles cached"
STATUS_OFFLINE = "Detail: offline"
STATUS_LOADING = "Detail: loading finer tiles"

NOTE_OFF = "Finer detail is off - enable it to load sharper terrain online"
NOTE_ONLINE = "Online: finer detail loads as you zoom and is cached"
NOTE_NO_CONNECTION = "Offline: bundled map detail only (no connection; cached detail is still used)"


def detail_status(enabled: bool, state: str, have_online_data: bool, loading: bool = False) -> str:
    """The short "Detail: ..." line for the map corner.

    * fetching switched off: ``Detail: bundled``;
    * the connection failed (and nothing finer is in the view): ``Detail: offline``;
    * finer data (downloaded now or cached earlier) are on screen: ``Detail: online tiles cached``;
    * waiting for tiles: ``Detail: loading finer tiles``; otherwise ``Detail: bundled`` (zoomed out, nothing finer needed)."""
    if not enabled:
        return STATUS_BUNDLED
    if have_online_data:
        return STATUS_CACHED
    if state == "offline":
        return STATUS_OFFLINE
    if loading:
        return STATUS_LOADING
    return STATUS_BUNDLED


def mode_note(enabled: bool, state: str) -> str:
    """The note on the Map page: whether finer detail can be fetched (same inputs as :func:`detail_status`)."""
    if not enabled:
        return NOTE_OFF
    if state == "offline":
        return NOTE_NO_CONNECTION
    return NOTE_ONLINE


# ------------------------------------------------------------------------------------------------ web-mercator tiles

def lonlat_to_tile(lon: float, lat: float, z: int) -> Tuple[int, int]:
    n = 2 ** z
    lat = max(-85.05112878, min(85.05112878, lat))
    x = int((lon + 180.0) / 360.0 * n)
    y = int((1.0 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2.0 * n)
    return max(0, min(n - 1, x)), max(0, min(n - 1, y))


def tile_bounds(z: int, x: int, y: int) -> Tuple[float, float, float, float]:
    """``(west, south, east, north)`` of a tile in degrees."""
    n = 2.0 ** z

    def lat(yy: float) -> float:
        return math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * yy / n))))
    return (x / n * 360.0 - 180.0, lat(y + 1), (x + 1) / n * 360.0 - 180.0, lat(y))


def tiles_for_view(bbox: Sequence[float], z: int, max_tiles: int = 48) -> List[Tuple[int, int, int]]:
    """Tiles ``(z, x, y)`` covering *bbox* ``(west, south, east, north)`` (clipped to the world; the dateline-crossing view
    is the caller's job), nearest the centre first, at most *max_tiles*."""
    w, s, e, n = (float(v) for v in bbox)
    w, e = max(-180.0, w), min(180.0, e)
    s, n = max(-85.0, s), min(85.0, n)
    if e <= w or n <= s:
        return []
    x0, y1 = lonlat_to_tile(w, s, z)
    x1, y0 = lonlat_to_tile(e - 1e-9, n, z)
    tiles = [(z, x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1)]
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    tiles.sort(key=lambda t: (t[1] - cx) ** 2 + (t[2] - cy) ** 2)
    return tiles[:max_tiles]
