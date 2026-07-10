"""Tests for fillet.gui.auth_panel -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): tier 0
("Rejected") is a real, meaningful classification (relic_lca.py) -- but
load_node() tested truthiness (`if tier:`) at two sites, treating tier 0 the
same as "no tier data at all" (the exact same bug class already found and
fixed in analysis_panel.py, main_window.py, and community_engine.py this
session). The tier badge never showed for a rejected taxon, and the "Tier"
metric row showed "-" instead of "T0 Rejected".
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.auth_panel import AuthenticationPanel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _node(tier=None, taxid="1", name="TestTaxon"):
    metrics = {"by_sample": {}}
    if tier is not None:
        metrics["authenticity_tier"] = tier
    return {"taxid": taxid, "name": name, "metrics": metrics}


class TestTierBadgeVisibility:
    def test_tier_zero_shows_badge_not_hides_it(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=0))
        assert panel._tier_badge.isHidden() is False
        assert panel._tier_badge.text() == "T0 Rejected"

    def test_tier_one_shows_badge(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=1))
        assert panel._tier_badge.isHidden() is False
        assert panel._tier_badge.text() == "T1 Excellent"

    def test_no_tier_data_hides_badge(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=None))
        assert panel._tier_badge.isHidden() is True
