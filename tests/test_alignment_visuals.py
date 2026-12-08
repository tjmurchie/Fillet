"""Alignment window visuals: orange aligned reads, taller rows, merged blocks when zoomed out.  Offscreen (Qt)."""
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).parent))

import pytest

pytest.importorskip("qtpy")
from qtpy.QtGui import QColor, QImage
from qtpy.QtWidgets import QApplication

from alnview_helpers import write_fillet
from alnview_window_helpers import window_payloads
from fillet.alnview.lod import BLOCKS_BELOW_PX_PER_BP, DEPTH_BELOW_PX_PER_BP
from fillet.alnview.provider import AlignmentProvider
from fillet.gui.alignment_canvas import AlignmentCanvas
from fillet.gui.alignment_options import ROW_PX, ViewOptions
from fillet.gui.alignment_palette import current_palette

ACC = "REF1.1"


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture()
def canvas(app, tmp_path):
    _genome, pls = window_payloads(800, with_strand=True)
    f = write_fillet(tmp_path / "w.fillet", pls)
    prov = AlignmentProvider(f)
    prov.ensure_index()
    c = AlignmentCanvas()
    c.resize(1100, 700)
    c.set_context(prov, "100", None, ACC)
    yield c
    prov.close()


def _render(c) -> QImage:
    img = QImage(1100, 700, QImage.Format_ARGB32)
    img.fill(QColor("white"))
    c.render(img)
    return img


def _has_colour(img: QImage, col: QColor, tol: int = 6) -> bool:
    for y in range(0, img.height(), 2):
        for x in range(0, img.width(), 2):
            q = QColor(img.pixel(x, y))
            if abs(q.red() - col.red()) <= tol and abs(q.green() - col.green()) <= tol and abs(q.blue() - col.blue()) <= tol:
                return True
    return False


def test_renders_at_several_zoom_levels(canvas):
    for lo, hi in ((0, 20000), (5000, 7500), (5000, 5300), (5000, 5100)):
        canvas.set_view(lo, hi)
        img = _render(canvas)
        assert not img.isNull()


def test_block_mode_when_zoomed_out_and_reads_when_zoomed_in(canvas):
    canvas.set_view(5000, 7500)                          # ~0.4 px/bp: between the depth view and the read view
    ppb = canvas.plot_w / canvas.span
    assert DEPTH_BELOW_PX_PER_BP <= ppb < BLOCKS_BELOW_PX_PER_BP
    _render(canvas)
    st = canvas.draw_stats
    assert st["block_mode"] and 0 < st["blocks"] <= st["visible"] and not st["sampled"]
    canvas.set_view(5000, 5300)
    assert canvas.plot_w / canvas.span >= BLOCKS_BELOW_PX_PER_BP
    _render(canvas)
    assert not canvas.draw_stats["block_mode"] and canvas.draw_stats["blocks"] == 0


def test_blocks_merge_reads(canvas):
    canvas.set_view(5000, 7500)
    _render(canvas)
    assert canvas.draw_stats["blocks"] < canvas.draw_stats["visible"]


def test_aligned_segment_is_orange(canvas):
    pal = current_palette("light")
    assert pal.aligned.hue() == QColor("#e8710a").hue() and 20 <= pal.aligned.hue() <= 40
    for theme in ("light", "dark"):
        p = current_palette(theme)
        for other in (p.ct, p.ga, p.insertion, p.mismatch, p.deletion):
            assert abs(p.aligned.hue() - other.hue()) > 12 or other.saturation() < 40     # not confusable with a mismatch colour
        assert p.plus.rgb() == p.aligned.rgb() and p.minus.rgb() != p.plus.rgb()
    canvas.set_view(5000, 5300)
    img = _render(canvas)
    assert _has_colour(img, canvas._palette_fn(None).plus) or _has_colour(img, canvas._palette_fn(None).minus)


def test_row_height_default_is_taller():
    assert ROW_PX["Normal"][0] >= 12 and ViewOptions().row_height == "Normal"
    assert ROW_PX["Compact"][0] < ROW_PX["Normal"][0] < ROW_PX["Expanded"][0]
