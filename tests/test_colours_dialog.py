"""Tests for fillet.gui.colours_dialog -- confirms the "Tier Colors" category
actually mutates the live tree-graphics singletons.

2026-09 audit finding (M21): _apply_custom_colours() referenced
`tg._TIER_NODE_COLORS`, an attribute that has never existed on
fillet.gui.tree_graphics (the real module-level dict is `_AUTH_TIER_COLORS`).
Every call raised AttributeError, which was silently swallowed by a bare
`except Exception: pass` wrapping that block -- so choosing custom "Tier
Colors" in the Colours dialog appeared to work (no error shown) but never
actually changed the tree's authenticity-tier node colours.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")

import fillet.gui.tree_graphics as tg  # noqa: E402
from fillet.gui.colours_dialog import _apply_custom_colours  # noqa: E402
from qtpy.QtWidgets import QApplication, QTreeWidgetItem  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _reset_tier_colors():
    """Restore tg._AUTH_TIER_COLORS to its documented defaults after mutating it."""
    from fillet import tier_symbols as ts   # defaults = the tier-symbol palette (tree fill == symbol colour)
    defaults = {t: ts.fill_colour(t) for t in (1, 2, 3, 4, 5)}
    defaults[0] = defaults[6] = ts.FLAG_RED
    for idx, hexval in defaults.items():
        tg._AUTH_TIER_COLORS[idx].setNamedColor(hexval)


def test_apply_custom_colours_updates_tier_colors():
    """Applying a 'tier_*' colour override must actually mutate
    tg._AUTH_TIER_COLORS in place (the real attribute name)."""
    try:
        _apply_custom_colours({"tier_1": "#123456"})
        assert tg._AUTH_TIER_COLORS[1].name() == "#123456"
    finally:
        _reset_tier_colors()


def test_apply_custom_colours_updates_all_tiers():
    tier_map = {
        "tier_1": (1, "#111111"),
        "tier_2": (2, "#222222"),
        "tier_3": (3, "#333333"),
        "tier_4": (4, "#444444"),
        "tier_5": (5, "#555555"),
        "tier_0": (0, "#666666"),
    }
    try:
        colours = {key: hexval for key, (_idx, hexval) in tier_map.items()}
        _apply_custom_colours(colours)
        for key, (idx, hexval) in tier_map.items():
            assert tg._AUTH_TIER_COLORS[idx].name() == hexval
    finally:
        _reset_tier_colors()


def test_colours_dialog_has_no_stray_tier_node_colors_reference():
    """Guard against the typo reappearing: the module must not reference the
    nonexistent `_TIER_NODE_COLORS` name anywhere."""
    import inspect
    import fillet.gui.colours_dialog as cd

    source = inspect.getsource(cd)
    assert "_TIER_NODE_COLORS" not in source
    assert not hasattr(tg, "_TIER_NODE_COLORS")


def test_apply_custom_colours_propagates_to_top_taxa_panel_rendering():
    """A tier colour changed via the Colours dialog must actually change what
    a live TopTaxaPanel row paints, not just mutate an isolated dict nothing
    else reads.

    top_taxa_panel.py binds its own `_TIER_COLORS` directly to
    `tg._AUTH_TIER_COLORS` (same dict, same QColor objects), specifically so
    a live customization here propagates without re-importing anything. The
    other cross-module check (test_top_taxa_panel.py's
    ``test_matches_tree_graphics_auth_tier_colors_for_every_tier``) only
    compares the two palettes' *default* values -- it would keep passing even
    if a future refactor swapped in an independent copy that merely starts
    out equal, which would silently stop propagating customisation (the same
    "stale local copy" bug shape as the original tier 0/5 swap, just on the
    write side instead of the read side). This test would catch that
    regression because it exercises the actual live-update path end to end.
    """
    from fillet.gui.top_taxa_panel import TopTaxaPanel

    try:
        _apply_custom_colours({"tier_1": "#123456"})
        panel = TopTaxaPanel()
        item = QTreeWidgetItem()
        node = {
            "taxid": "1", "name": "Test", "rank": "species",
            "metrics": {"hard_reads": 10, "authenticity_tier": 1},
        }
        panel._fill_item(item, node)
        assert item.foreground(3).color().name() == "#123456", (
            "TopTaxaPanel row did not pick up the dialog-applied tier 1 "
            "colour -- customisation is not actually propagating"
        )
    finally:
        _reset_tier_colors()
