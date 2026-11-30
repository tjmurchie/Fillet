"""Offscreen check that the wizard window carries a non-null icon."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_API", "pyqt5")
import pytest  # noqa: E402

qtwidgets = pytest.importorskip("qtpy.QtWidgets")

from fillet.gui.launch_wizard import assets  # noqa: E402


def test_window_icon_non_null_and_has_pixmap():
    app = qtwidgets.QApplication.instance() or qtwidgets.QApplication([])
    icon = assets.window_icon()
    assert icon is not None and not icon.isNull()
    pm = icon.pixmap(64, 64)
    assert not pm.isNull()
    accent = pm.toImage().pixelColor(0, 0)
    assert accent.name() == assets.ICON_BORDER_COLOUR and accent.alpha() == 255
    sizes = sorted(s.width() for s in icon.availableSizes())
    assert sizes == sorted(assets.ICON_SIZES)
    for size in (16, 32, 48, 256):
        img = icon.pixmap(size, size).toImage()
        edge = img.pixelColor(size // 2, 0)
        assert edge.name() == assets.ICON_BORDER_COLOUR and edge.alpha() == 255
        assert img.pixelColor(size - 1, size // 2).name() == assets.ICON_BORDER_COLOUR
    # the outline is thin: 1 px at 32 px and below, 2 px from 48 px
    assert icon.pixmap(32, 32).toImage().pixelColor(1, 16).name() != assets.ICON_BORDER_COLOUR
    assert icon.pixmap(64, 64).toImage().pixelColor(1, 32).name() == assets.ICON_BORDER_COLOUR
    assert icon.pixmap(64, 64).toImage().pixelColor(2, 32).name() != assets.ICON_BORDER_COLOUR
    w = qtwidgets.QWidget()
    assert assets.apply_window_icon(w)
    assert not w.windowIcon().isNull()
    assert app is not None
