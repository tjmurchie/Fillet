"""The window icon files: square picture with a thin accent outline, one file per size (Qt-free, needs Pillow)."""
import os
from pathlib import Path

import pytest

PIL = pytest.importorskip("PIL.Image")

from fillet.gui.launch_wizard import assets  # noqa: E402

RESOURCES = Path(assets.__file__).resolve().parents[1] / "resources"
ICON = RESOURCES / "fillet_wizard_icon_full.png"
SOURCE = RESOURCES / assets.ICON_SOURCE_FILE
ACCENT = tuple(int(assets.ICON_BORDER_COLOUR[i:i + 2], 16) for i in (1, 3, 5))


def test_icon_asset_exists_and_is_preferred():
    assert ICON.is_file() and SOURCE.is_file()
    assert assets.ICON_FILES[0] == ICON.name
    assert assets.LOGO_FILES[0] == ICON.name
    assert assets.icon_path().name == ICON.name


def test_source_is_square_and_has_no_outline():
    im = PIL.open(SOURCE).convert("RGB")
    w, h = im.size
    assert w == h and w >= 1000
    assert im.getpixel((0, 0)) != ACCENT and im.getpixel((w // 2, 0)) != ACCENT


def test_full_size_icon_has_an_accent_outline_on_all_four_edges():
    im = PIL.open(ICON).convert("RGB")
    w, h = im.size
    n = assets.ICON_BORDER_FULL_PX
    for xy in ((0, 0), (w - 1, h - 1), (w // 2, 0), (w // 2, h - 1), (0, h // 2), (w - 1, h // 2),
               (n - 1, h // 2), (w // 2, n - 1)):
        assert im.getpixel(xy) == ACCENT, xy
    assert im.getpixel((n, h // 2)) != ACCENT           # the outline is thin, the picture starts right after it


@pytest.mark.parametrize("size", assets.ICON_SIZES)
def test_each_size_file_exists_with_the_right_outline_width(size):
    f = RESOURCES / assets.icon_variant_name(size)
    assert f.is_file()
    im = PIL.open(f).convert("RGB")
    assert im.size == (size, size)
    n = assets.icon_border_px(size)
    assert n == (1 if size <= 32 else 2)
    mid = size // 2
    for k in range(n):
        assert im.getpixel((k, mid)) == ACCENT and im.getpixel((size - 1 - k, mid)) == ACCENT
        assert im.getpixel((mid, k)) == ACCENT and im.getpixel((mid, size - 1 - k)) == ACCENT
    assert im.getpixel((n, mid)) != ACCENT or im.getpixel((mid, n)) != ACCENT


def test_copies_match_the_original_logo_files_when_those_are_present():
    other = Path(os.environ.get("FILLET_TEST_OTHER_LOGOS") or os.path.join(os.sep, "nonexistent-fillet-test-data", "OtherLogos"))
    pairs = (("Fillet_simple_square.png", assets.ICON_SOURCE_FILE),
             ("fillet_full_logo_splash_no-underwriting.png", assets.SPLASH_FILES[0]))
    if not other.is_dir():
        pytest.skip("original logo folder not available")
    for original, copy in pairs:
        assert (other / original).read_bytes() == (RESOURCES / copy).read_bytes()


def test_original_logo_folder_files_are_not_replaced():
    """The new files were copied, not moved: the older pictures remain in the resources folder."""
    for name in ("fillet_app_icon_rounded_transparent.png", "logo.png", "fillet_app_splash-vertical_simple-web.png.png"):
        assert (RESOURCES / name).is_file()
