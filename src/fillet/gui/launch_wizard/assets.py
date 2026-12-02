"""Branding assets of the launch wizard: where they are, which one is used for what, and small Qt loaders.

The picture files live in ``fillet/gui/resources`` (package data, shared with the main window). Every lookup returns
``None`` when a file is missing or unreadable, so a missing asset only removes the picture, never raises. The path
helpers need no Qt; the loaders import Qt lazily and refuse to touch pixmaps before a ``QGuiApplication`` exists.

This module deliberately has no relative imports so it can be loaded on its own.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

RESOURCES_PACKAGE = "fillet.gui"
RESOURCES_FOLDER = "resources"

# Candidate file names in order of preference (the first one that exists is used).
ICON_FILES = ("fillet_wizard_icon_full.png", "fillet_app_icon_rounded_transparent.png", "fillet_app_icon_simple-web.png", "logo.png")
LOGO_FILES = ("fillet_wizard_icon_full.png", "logo.png", "fillet_app_icon_simple-web.png")
SPLASH_FILES = ("fillet_full_logo_splash_no-underwriting.png", "fillet_app_splash-vertical_simple-web.png.png", "splash.png",
                "fillet_app_splash_simple-web.png", "banner.png")
BANNER_FILES = ("banner.png", "fillet_app_splash_simple-web.png")
ALL_ASSET_NAMES = tuple(sorted(set(ICON_FILES + LOGO_FILES + SPLASH_FILES + BANNER_FILES)))

# The square window icon: the borderless source picture, the sizes it is rendered at, and the outline drawn around it.
ICON_SOURCE_FILE = "fillet_wizard_icon_source.png"
ICON_SIZES = (16, 24, 32, 48, 64, 128, 256)
ICON_BORDER_COLOUR = "#0078d7"      # the wizard's accent colour (style.py, default theme)
ICON_BORDER_FULL_PX = 6             # outline width of the full-size picture (about 1254 px)


def icon_variant_name(size: int) -> str:
    return "fillet_wizard_icon_%d.png" % int(size)


def icon_border_px(size: int) -> int:
    """Outline width in pixels for an icon of *size* pixels: 1 up to 32 px, 2 from 48 px."""
    return 1 if int(size) <= 32 else 2

SPLASH_MS = 4500            # how long the start-up picture stays up (GUI and wizard splash; the one place to change it)
SPLASH_SCREEN_FRACTION = 0.38
ENV_AUTOCLOSE = "FILLET_WIZARD_AUTOCLOSE_MS"
ENV_NO_SPLASH = "FILLET_WIZARD_NO_SPLASH"
_TRUE = ("1", "true", "yes", "on")


# ----------------------------------------------------------------------------------------------- paths (no Qt)

def resources_dir() -> Path:
    """Folder that holds the picture files (``fillet/gui/resources``)."""
    try:
        from importlib import resources
        folder = Path(str(resources.files(RESOURCES_PACKAGE).joinpath(RESOURCES_FOLDER)))
        if folder.is_dir():
            return folder
    except Exception:       # noqa: BLE001 - fall back to the location relative to this file
        pass
    return Path(__file__).resolve().parent.parent / RESOURCES_FOLDER


def asset_path(names: Sequence[str]) -> Optional[Path]:
    """The first of *names* that exists as a file in the resources folder, else ``None``."""
    folder = resources_dir()
    for name in names:
        candidate = folder / name
        try:
            if candidate.is_file():
                return candidate
        except OSError:
            continue
    return None


def icon_path() -> Optional[Path]:
    return asset_path(ICON_FILES)


def logo_path() -> Optional[Path]:
    return asset_path(LOGO_FILES)


def splash_path() -> Optional[Path]:
    return asset_path(SPLASH_FILES)


def banner_path() -> Optional[Path]:
    return asset_path(BANNER_FILES)


def splash_enabled(environ: Optional[Mapping[str, str]] = None) -> bool:
    """False when the splash must not show: ``FILLET_WIZARD_AUTOCLOSE_MS`` is set (smoke runs, screenshots) or
    ``FILLET_WIZARD_NO_SPLASH`` is a true value."""
    env = os.environ if environ is None else environ
    if str(env.get(ENV_AUTOCLOSE, "")).strip():
        return False
    return str(env.get(ENV_NO_SPLASH, "")).strip().lower() not in _TRUE


# ------------------------------------------------------------------------------------------------- Qt loaders

def _have_gui_app() -> bool:
    try:
        from qtpy.QtGui import QGuiApplication
        return QGuiApplication.instance() is not None
    except Exception:       # noqa: BLE001
        return False


def load_pixmap(path: Optional[Path]) -> Any:
    """A ``QPixmap`` of *path*, or ``None`` (no path, no application yet, unreadable file)."""
    if path is None or not _have_gui_app():
        return None
    try:
        from qtpy.QtGui import QPixmap
        pm = QPixmap(str(path))
    except Exception:       # noqa: BLE001
        return None
    return None if pm.isNull() else pm


def scaled_height(path: Optional[Path], height: int) -> Any:
    """The picture scaled to *height* pixels (smooth), or ``None``."""
    pm = load_pixmap(path)
    if pm is None:
        return None
    from qtpy.QtCore import Qt
    return pm.scaledToHeight(int(height), Qt.TransformationMode.SmoothTransformation)


def scaled_box(path: Optional[Path], width: int, height: int) -> Any:
    """The picture scaled to fit inside *width* x *height*, keeping its shape, or ``None``."""
    pm = load_pixmap(path)
    if pm is None:
        return None
    from qtpy.QtCore import Qt
    return pm.scaled(int(width), int(height), Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation)


def logo_pixmap(height: int = 56) -> Any:
    return scaled_height(logo_path(), height)


def render_icon_image(source: Any, size: Optional[int] = None, border_px: Optional[int] = None, colour: str = ICON_BORDER_COLOUR) -> Any:
    """A ``QImage`` of the square picture *source* (a ``QImage``) scaled smoothly to *size* pixels (the source size when
    ``None``) with a square outline of *border_px* pixels drawn inside the edge (outline width by size when ``None``)."""
    from qtpy.QtCore import Qt
    from qtpy.QtGui import QColor, QImage, QPainter
    full = int(source.width()) if size is None else int(size)
    if border_px is None:
        border_px = ICON_BORDER_FULL_PX if size is None else icon_border_px(full)
    img = source.convertToFormat(QImage.Format.Format_ARGB32)
    if full != img.width() or full != img.height():
        img = img.scaled(full, full, Qt.AspectRatioMode.IgnoreAspectRatio, Qt.TransformationMode.SmoothTransformation)
    img = img.convertToFormat(QImage.Format.Format_ARGB32)
    painter = QPainter(img)
    try:
        painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Source)
        fill = QColor(colour)
        w = int(border_px)
        painter.fillRect(0, 0, full, w, fill)
        painter.fillRect(0, full - w, full, w, fill)
        painter.fillRect(0, 0, w, full, fill)
        painter.fillRect(full - w, 0, w, full, fill)
    finally:
        painter.end()
    return img


def icon_source_path() -> Optional[Path]:
    return asset_path((ICON_SOURCE_FILE,))


def window_icon() -> Any:
    """A ``QIcon`` of the application icon (square picture with an accent outline, drawn at every size in
    ``ICON_SIZES``), or ``None``."""
    if not _have_gui_app():
        return None
    try:
        from qtpy.QtGui import QIcon, QImage, QPixmap
        icon = QIcon()
        source_file = icon_source_path()
        source = QImage(str(source_file)) if source_file is not None else QImage()
        if not source.isNull():
            for size in ICON_SIZES:
                icon.addPixmap(QPixmap.fromImage(render_icon_image(source, size)))
        else:
            path = icon_path()
            if path is None:
                return None
            icon = QIcon(str(path))
    except Exception:       # noqa: BLE001
        return None
    return None if icon.isNull() else icon


def apply_window_icon(widget: Any) -> bool:
    """Give *widget* the application icon. True when an icon was set."""
    icon = window_icon()
    if icon is None:
        return False
    try:
        widget.setWindowIcon(icon)
    except Exception:       # noqa: BLE001
        return False
    return True


def apply_wizard_pixmaps(wizard: Any) -> bool:
    """Set the watermark picture of a ``QWizard`` (shown by the wizard styles that have a watermark area).
    The header banner is left alone: the pages draw their own titles and a banner would add a header strip to each page."""
    pm = scaled_height(logo_path(), 220)
    if pm is None:
        return False
    try:
        from qtpy.QtWidgets import QWizard
        wizard.setPixmap(QWizard.WizardPixmap.WatermarkPixmap, pm)
    except Exception:       # noqa: BLE001
        return False
    return True
