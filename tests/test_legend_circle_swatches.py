"""Legend swatches: every colour entry in every colour mode is the circular node shape (consistent with the tree), drawn with
the tree's own outline constants; every swatch row keeps its tool-tip.  Run in its own process (Qt)."""
from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.main_window import ColorLegendPanel  # noqa: E402

MODES = ("tier", "support", "damage", "blank", "posterior", "sample", "simulation", "simulation_flat")


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


def _html_of(panel) -> str:
    captured = []
    orig = panel._text.setHtml
    panel._text.setHtml = lambda h: (captured.append(h), orig(h))[1]
    try:
        panel.update_legend({"S1": QColor("#3498e0"), "S2": QColor("#e08028")}, {"S1": "unset", "S2": "unset"})
    finally:
        panel._text.setHtml = orig
    return captured[-1]


@pytest.mark.parametrize("mode", MODES)
def test_every_mode_uses_circle_swatches_only(mode):
    panel = ColorLegendPanel()
    panel.set_color_mode(mode)
    html = _html_of(panel)
    assert "bgcolor=" not in html                      # no square table-cell swatches left
    assert "display:inline-block" not in html
    assert 'src="swatch:circle/' in html               # sample rows exist in every mode, so circles are always present
    assert any(n.startswith("swatch:circle/") for n in panel._img_names)


@pytest.mark.parametrize("mode", MODES)
def test_every_circle_swatch_row_keeps_its_tooltip(mode):
    panel = ColorLegendPanel()
    panel.set_color_mode(mode)
    html = _html_of(panel)
    rows = [r for r in re.findall(r"<tr.*?</tr>", html, flags=re.S) if "swatch:circle/" in r]
    assert rows
    for r in rows:
        assert 'title="' in r and 'title=""' not in r, r[:120]


def test_tier_mode_circle_is_the_tier_fill_colour_beside_the_glyph():
    from fillet import tier_symbols as ts
    panel = ColorLegendPanel()
    panel.set_color_mode("tier")
    panel.set_badge_counts({("tier", 1): 4, ("tier", 3): 9})
    for t in (1, 3):
        assert f"swatch:circle/{ts.fill_colour(t)}" in panel._img_names
    html = panel._text.toHtml()
    assert 'src="badge:tier/1"' in html


def test_neutral_entry_uses_the_live_border_colour():
    from fillet.gui.main_window import C_BORDER
    panel = ColorLegendPanel()
    panel.set_color_mode("posterior")
    assert f"swatch:circle/{C_BORDER.name()}" in panel._img_names


def test_outline_constants_are_shared_between_tree_and_legend():
    from fillet.gui import legend_widgets, tree_graphics as tg
    assert legend_widgets.NODE_OUTLINE_DARKER is tg.NODE_OUTLINE_DARKER
    assert legend_widgets.NODE_OUTLINE_WIDTH is tg.NODE_OUTLINE_WIDTH
    src = Path(tg.__file__).read_text(encoding="utf-8")
    assert "darker(140), 1.2" not in src               # no private copy of the node outline in the tree either
    assert src.count("NODE_OUTLINE_DARKER") >= 5
    import inspect
    assert "darker(150)" not in inspect.getsource(legend_widgets.circle_swatch_image)


def test_threshold_labels_with_a_less_than_sign_are_shown_in_full():
    panel = ColorLegendPanel()
    panel.set_color_mode("posterior")
    assert "Mean posterior ≤ 0.84 (red)" in panel._text.toPlainText()
    from fillet.gui import tree_graphics as tg
    tg.set_spoke_context(None)
    panel.set_color_mode("damage")
    assert "Very low or no excess: < 1%" in panel._text.toPlainText()


def test_swatch_rim_is_the_tree_rim():
    from fillet.gui.legend_widgets import circle_swatch_image
    from fillet.gui.tree_graphics import NODE_OUTLINE_DARKER
    img = circle_swatch_image("#50b840", 12, 1.0)
    fill = QColor("#50b840")
    rim = fill.darker(NODE_OUTLINE_DARKER)
    mid = img.pixelColor(img.width() // 2, img.height() // 2)
    assert abs(mid.red() - fill.red()) <= 2 and abs(mid.green() - fill.green()) <= 2
    # some pixel on the rim row is dominated by the darker rim colour
    ys = img.height() // 2
    edge = [img.pixelColor(x, ys) for x in range(img.width()) if img.pixelColor(x, ys).alpha() > 0]
    assert any(abs(c.green() - rim.green()) <= 25 and c.green() < fill.green() - 20 for c in edge)
