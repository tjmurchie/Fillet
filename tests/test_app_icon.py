"""W42: skull icon is multi-size and crisp (run alone: Qt)."""
import re
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

pytest.importorskip("qtpy")
from qtpy.QtGui import QGuiApplication, QImage  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui import app_icon  # noqa: E402

GUI = Path(app_icon.__file__).parent
SRC = GUI / "resources" / "bear_skull.png"


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _lum_on_dark(qimg):
    qimg = qimg.convertToFormat(QImage.Format_RGBA8888)
    w, h = qimg.width(), qimg.height()
    ptr = qimg.constBits()
    ptr.setsize(w * h * 4)
    a = np.frombuffer(ptr, dtype=np.uint8, count=w * h * 4).reshape(h, w, 4)
    a = a.astype(np.float32) / 255
    bg = 0.1
    return (a[..., :3].mean(-1) * a[..., 3] + bg * (1 - a[..., 3]))


def _grad(l):
    gy, gx = np.gradient(l)
    return float(np.hypot(gx, gy).mean())


def _nn_baseline(dev):
    im = Image.open(SRC).convert("RGBA")
    side = max(im.size)
    sq = Image.new("RGBA", (side, side), (0, 0, 0, 0))
    sq.paste(im, ((side - im.width) // 2, (side - im.height) // 2))
    nn = np.asarray(sq.resize((dev, dev), Image.NEAREST), dtype=np.float32) / 255
    return nn[..., :3].mean(-1) * nn[..., 3] + 0.1 * (1 - nn[..., 3]), sq


def test_icon_has_many_sizes(qapp):
    ic = app_icon.skull_icon()
    sizes = {s.width() for s in ic.availableSizes()}
    assert len(sizes) >= 5
    for need in (16, 22, 24, 32, 48, 64, 128, 256):
        assert need in sizes


@pytest.mark.parametrize("logical", [16, 24, 32, 48])
@pytest.mark.parametrize("dpr", [1.0, 2.0])
def test_pixmap_crisp_vs_nearest(qapp, logical, dpr):
    pm = app_icon.skull_pixmap(logical, dpr)
    dev = int(logical * dpr)
    assert pm.width() == dev and pm.height() == dev
    assert pm.devicePixelRatio() == dpr
    l = _lum_on_dark(pm.toImage())
    nn, sq = _nn_baseline(dev)
    ref = np.asarray(sq.resize((dev, dev), Image.BOX), dtype=np.float32) / 255
    ref = ref[..., :3].mean(-1) * ref[..., 3] + 0.1 * (1 - ref[..., 3])
    # keeps edge contrast (not blurred away) relative to the area-average reference
    assert _grad(l) >= 0.85 * _grad(ref)
    # and is closer to the ideal area-average than nearest-neighbour is
    assert np.mean((l - ref) ** 2) < np.mean((nn - ref) ** 2)


def test_all_instances_use_helper():
    app_src = (GUI / "app.py").read_text()
    mw_src = (GUI / "main_window.py").read_text()
    assert "skull_icon" in app_src
    assert not re.search(r"QIcon\(str\(logo_path\)\)", app_src)
    assert "skull_pixmap" in mw_src
    assert "bear_skull.png\"" not in mw_src.split("skull_pixmap")[1][:400]
