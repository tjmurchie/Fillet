"""Evidence-tier symbols: one module defines the MetaMerge shape set (hexagon, pentagon, square, diamond, triangle, X)."""
import os

import pytest

from fillet import tier_symbols as TS


def test_shape_names_follow_metamerge_set():
    assert [TS.SHAPE_NAMES[t] for t in (1, 2, 3, 4, 5, 6)] == ["hexagon", "pentagon", "square", "diamond", "triangle", "X"]
    assert TS.SHAPE_NAMES[0] == TS.SHAPE_NAMES[6]


def test_vertex_counts_decrease_with_tier():
    assert [len(TS.polygon(t)) for t in (1, 2, 3, 4, 5)] == [6, 5, 4, 4, 3]
    assert TS.polygon(6) is None and TS.polygon(0) is None
    for t in (1, 2, 3, 4, 5):
        assert all(abs(x) <= 1.0 and abs(y) <= 1.0 for x, y in TS.polygon(t))


def test_palette_fills_distinct_and_t1_is_gold():
    for name in ("A", "B"):
        pal = TS.PALETTES[name]
        assert pal[1] == "#F5C400"
        assert len(set(pal.values())) == 5
    assert TS.DEFAULT_PALETTE == "A"
    assert TS.fill_colour(6) is None


def test_text_glyphs_are_metamerge_lookalikes():
    assert TS.TEXT_GLYPHS == {1: "⬢", 2: "⬟", 3: "■", 4: "◆", 5: "▲", 6: "✕", 0: "✕"}


def test_stored_badge_column_is_unchanged():
    from fillet.evidence_tier import BADGES
    assert BADGES == {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕", 6: "✕"}


def test_svg_symbol():
    s = TS.svg_symbol(1, 14)
    assert "<polygon" in s and "#F5C400" in s and TS.OUTLINE in s
    assert "<line" in TS.svg_symbol(6, 14) and TS.FLAG_RED in TS.svg_symbol(6, 14)
    assert TS.svg_symbol(None) == ""


def test_matplotlib_helper_draws_every_tier():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    for t in (1, 2, 3, 4, 5, 6, 0):
        TS.plot_tier_symbol(ax, t, 0, t, 12)
    assert len(ax.collections) == 7
    assert len(TS.legend_handles()) == 6
    plt.close(fig)


def test_qt_pixmap_has_outline_and_fill():
    pytest.importorskip("qtpy")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    pm = TS.tier_pixmap(1, 32, dpr=1.0)
    img = pm.toImage()
    c = img.pixelColor(img.width() // 2, img.height() // 2)
    assert (c.red(), c.green(), c.blue()) == (0xF5, 0xC4, 0x00)   # gold fill at the centre
    assert img.pixelColor(0, 0).alpha() == 0                        # transparent corner
    flag = TS.tier_pixmap(6, 32).toImage()
    assert any(flag.pixelColor(x, x).red() > 150 and flag.pixelColor(x, x).green() < 100 for x in range(8, 24))
    assert app is not None
