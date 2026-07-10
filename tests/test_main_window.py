"""Tests for fillet.gui.main_window -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): tier 0
("Rejected") is a real, meaningful classification (relic_lca.py) computed
alongside a real authenticity_badge for every tier including 0 -- but
several places in this file collapsed "no tier assessed" and "genuinely
rejected tier 0" into the same falsy/blank representation, making a
rejected/contaminant-flagged taxon indistinguishable from one that was
never assessed at all (same bug class already found and fixed across
analysis_panel.py and tree_graphics.py this session).
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.main_window import (  # noqa: E402
    TaxonDetailPanel,
    TaxaDataTable,
    _support_color,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestDetailPanelTierZero:
    def test_tier_zero_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "1", "name": "RejectedTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 0, "authenticity_badge": "X", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" in panel._field_labels

    def test_tier_one_still_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "2", "name": "GoodTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 1, "authenticity_badge": "★", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" in panel._field_labels

    def test_no_tier_data_and_no_damage_omits_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "3", "name": "Unassessed", "rank": "species",
            "metrics": {"by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" not in panel._field_labels


class TestDataTableTierFormat:
    def _tier_cell(self, table, metrics):
        cols = [key for _, key, _ in table._COLS]
        idx = cols.index("authenticity_tier")
        row = table._extract_row({"name": "X", "rank": "species", "taxid": "1"}, metrics, [])
        return row[idx]

    def test_tier_zero_renders_as_zero_not_blank(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {"authenticity_tier": 0})
        assert display == "0"
        assert numeric == 0.0

    def test_tier_one_renders_normally(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {"authenticity_tier": 1})
        assert display == "1"
        assert numeric == 1.0

    def test_missing_tier_renders_blank(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {})
        assert display == ""


class TestSupportColorDeadFlag:
    def test_low_read_support_still_flags_red(self):
        assert _support_color(["low_read_support"], 5) is not None

    def test_dead_phylo_isolated_flag_no_longer_referenced(self):
        """phylo_isolated was never a real flag (relic_lca.py never writes
        it) -- a node carrying only that flag string must be colored by the
        normal read-count-based scale, not forced red, since nothing in the
        real pipeline ever produces this flag."""
        from qtpy.QtGui import QColor
        red = _support_color(["low_read_support"], 5)
        result = _support_color(["phylo_isolated"], 150)
        assert result.name() != red.name()
