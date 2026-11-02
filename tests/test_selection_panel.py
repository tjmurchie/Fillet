"""Tests for fillet.gui.selection_panel.

2026-10 audit finding: "Top N by reads" had zero virtual-node awareness
(unlike tree_graphics.py's established 10+-site is_virtual_node convention),
so on real aDNA data it returned almost entirely pseudo-nodes (the
__unclassified__ branch and its children) instead of real taxa -- their
cumulative hard_reads rolls up a huge total, so they dominate the top of any
plain reads-sorted list.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.selection_panel import SelectionPanel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _real_node(reads: int, rank: str = "species") -> dict:
    return {"rank": rank, "metrics": {"hard_reads": reads}}


def _virtual_node(reads: int, category: str = "no_hits") -> dict:
    return {
        "rank": "virtual", "is_virtual_node": True, "virtual_category": category,
        "metrics": {"hard_reads": reads},
    }


class TestTopNByReadsExcludesVirtualNodes:
    def test_virtual_nodes_never_appear_in_top_n(self):
        panel = SelectionPanel()
        # A huge-cumulative-reads __unclassified__ subtree alongside a few
        # real, much-smaller taxa -- exactly the real-world shape that made
        # "Top 10" return pseudo-nodes instead of real taxa.
        panel.set_node_map({
            "unclassified": _virtual_node(500_000, "no_hits"),
            "em_demoted": _virtual_node(200_000, "em_demoted"),
            "real_A": _real_node(900),
            "real_B": _real_node(500),
            "real_C": _real_node(100),
        })
        got = []
        panel.selection_changed.connect(lambda taxids: got.append(taxids))
        panel._qs_top_n(10)

        assert got, "expected selection_changed to fire"
        taxids = got[0]
        assert "unclassified" not in taxids
        assert "em_demoted" not in taxids
        assert set(taxids) == {"real_A", "real_B", "real_C"}

    def test_top_n_still_respects_the_n_limit_and_read_order(self):
        panel = SelectionPanel()
        panel.set_node_map({
            "virtual": _virtual_node(999_999),
            "A": _real_node(900), "B": _real_node(500), "C": _real_node(100),
            "D": _real_node(50), "E": _real_node(10),
        })
        got = []
        panel.selection_changed.connect(lambda taxids: got.append(taxids))
        panel._qs_top_n(3)

        assert got[0] == ["A", "B", "C"]


class TestOtherQuickSelectsExcludeVirtualNodes:
    """Every quick-select is a "select these taxa" action; the virtual
    buckets (leaves with huge read totals and direct reads) must not be
    swept into any of them."""

    def _panel(self):
        panel = SelectionPanel()
        virtual = _virtual_node(500_000)
        virtual["metrics"]["direct_hard_reads"] = 500_000
        real = _real_node(900)
        real["metrics"]["direct_hard_reads"] = 900
        panel.set_node_map({"__unclassified__": virtual, "real_A": real})
        got = []
        panel.selection_changed.connect(lambda taxids: got.append(taxids))
        return panel, got

    @pytest.mark.parametrize("action", [
        "_qs_all", "_qs_leaves", "_qs_direct_reads", "_qs_clade_reads",
        "_qs_by_reads_threshold", "_qs_invert",
    ])
    def test_quick_select_omits_virtual_node(self, action):
        panel, got = self._panel()
        getattr(panel, action)()
        assert got and got[0] == ["real_A"]
