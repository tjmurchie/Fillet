"""Crisp, multi-size skull icon helper (W42).

The skull used to be loaded from one 891x1013 non-square raster, leaving the
downscaling to the window manager / a single scaledToHeight call.  Here the
QIcon carries many pre-scaled square sizes (Lanczos, see w42_make_skull_icons.py)
so every consumer (title bar _NET_WM_ICON, taskbar, status bar, dialogs) gets
an exact-size bitmap.  skull_pixmap() is devicePixelRatio aware.
"""
from __future__ import annotations

from pathlib import Path
from typing import List, Optional

from qtpy.QtCore import Qt
from qtpy.QtGui import QIcon, QPixmap

_RES = Path(__file__).parent / "resources"
_DIR = _RES / "skull_icons"
_FALLBACK = [_RES / "bear_skull.png", _RES / "logo.png"]

_icon_cache: Optional[QIcon] = None


def available_sizes() -> List[int]:
    """Pixel sizes of the shipped pre-scaled skull PNGs, ascending."""
    out = []
    if _DIR.is_dir():
        for p in _DIR.glob("skull_*.png"):
            try:
                out.append(int(p.stem.split("_", 1)[1]))
            except ValueError:
                pass
    return sorted(out)


def skull_icon() -> QIcon:
    """QIcon with every pre-scaled size (16..512); falls back to the big raster."""
    global _icon_cache
    if _icon_cache is not None:
        return _icon_cache
    icon = QIcon()
    sizes = available_sizes()
    if sizes:
        for s in sizes:
            icon.addFile(str(_DIR / f"skull_{s}.png"))
    else:
        for p in _FALLBACK:
            if p.exists():
                icon.addFile(str(p))
                break
    _icon_cache = icon
    return icon


def skull_pixmap(logical_size: int, dpr: float = 1.0) -> QPixmap:
    """Square skull pixmap of ``logical_size`` logical px at device ratio ``dpr``.

    Uses the smallest shipped asset >= the needed device size and, only if not an
    exact match, resamples with SmoothTransformation.  Result carries devicePixelRatio.
    """
    dev = max(1, int(round(logical_size * dpr)))
    sizes = available_sizes()
    pm = QPixmap()
    if sizes:
        pick = next((s for s in sizes if s >= dev), sizes[-1])
        pm = QPixmap(str(_DIR / f"skull_{pick}.png"))
    if pm.isNull():
        for p in _FALLBACK:
            if p.exists():
                pm = QPixmap(str(p))
                break
    if pm.isNull():
        return pm
    if pm.width() != dev or pm.height() != dev:
        pm = pm.scaled(dev, dev, Qt.KeepAspectRatio, Qt.SmoothTransformation)
    pm.setDevicePixelRatio(dpr)
    return pm
