"""Tests for fillet.gui.top_taxa_panel.

2026-07-23: this panel's 4-column table ("Name"/"Rank"/"Reads"/"T") had no
header tooltips at all (only a couple of per-cell tooltips existed).

2026-07-24 (Item 11b): the static "Filter:" label was replaced with a
rank-cutoff combo (same label-collapsing pattern as Assembly Candidates'
Sample/Kingdom/Genome-type combos), and the flat per-kingdom QTableWidget was
converted into an expandable family -> genus -> species QTreeWidget, mirroring
Assembly Candidates' own species-row lazy-expand pattern one tier deeper (a
species row's own expand fetches its genus/family assembly-readiness lineage
stats via assembly_readiness.get_lineage_assembly_stats).
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication, QLabel  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402

from fillet.gui.top_taxa_panel import TopTaxaPanel, _RANK_TIERS  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _node(taxid, name, rank, reads=100, tier=1, children=None):
    return {
        "taxid": taxid, "name": name, "rank": rank,
        "metrics": {"hard_reads": reads, "authenticity_tier": tier},
        "children": children or [],
    }


def _family_genus_species_tree():
    """root -> Metazoa (33208) -> TestFamily -> TestGenus -> TestSpecies."""
    species = _node("1000", "TestSpecies", "species", reads=500)
    genus = _node("100", "TestGenus", "genus", reads=500, children=[species])
    family = _node("10", "TestFamily", "family", reads=500, children=[genus])
    metazoa = _node("33208", "Metazoa", "kingdom", reads=500, children=[family])
    return _node("1", "root", "no rank", reads=500, children=[metazoa])


class TestHeaderTooltips:
    def test_every_header_has_a_tooltip(self):
        panel = TopTaxaPanel()
        node = _node("1", "TestTaxon", "species")
        tree = panel._make_tree([node], tier_idx=0)
        for col in range(tree.columnCount()):
            assert tree.headerItem().toolTip(col) != "", f"column {col} has no tooltip"


class TestRankCutoffCombo:
    """The old static QLabel("Filter:") was replaced with a rank-cutoff combo
    whose own current value ("Family"/"Genus"/"Species") already conveys what
    it controls -- no separate label needed."""

    def test_no_standalone_filter_label_remains(self):
        panel = TopTaxaPanel()
        labels = panel.findChildren(QLabel)
        assert "Filter:" not in {lbl.text() for lbl in labels}

    def test_rank_combo_has_a_tooltip(self):
        panel = TopTaxaPanel()
        assert panel._rank_combo.toolTip() != ""

    def test_rank_combo_options_match_rank_tiers(self):
        panel = TopTaxaPanel()
        labels = [panel._rank_combo.itemText(i) for i in range(panel._rank_combo.count())]
        assert labels == [label for label, _ranks in _RANK_TIERS]

    def test_default_cutoff_is_family(self):
        panel = TopTaxaPanel()
        assert panel._rank_combo.currentText() == "Family"
        assert panel._rank_cutoff_idx == 0

    def test_changing_cutoff_rebuilds_rows_at_the_new_tier(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        assert panel._all_rows["Animals"][0]["rank"] == "family"

        panel._rank_combo.setCurrentIndex(1)  # "Genus"
        assert panel._rank_cutoff_idx == 1
        assert panel._all_rows["Animals"][0]["rank"] == "genus"


class TestFamilyGenusSpeciesDrilldown:
    def test_top_level_rows_are_family_by_default(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        assert tree.topLevelItemCount() == 1
        top = tree.topLevelItem(0)
        assert top.text(0) == "TestFamily"
        assert top.childCount() == 1  # dummy placeholder only, not fetched yet

    def test_expanding_family_reveals_genus_children(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=0)
        assert top.childCount() == 1
        assert top.child(0).text(0) == "TestGenus"

    def test_expanding_genus_reveals_species_children(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=0)
        genus_item = top.child(0)
        panel._on_tree_item_expanded(genus_item, tier_idx=1)
        assert genus_item.childCount() == 1
        assert genus_item.child(0).text(0) == "TestSpecies"

    def test_re_expanding_does_not_refetch(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=0)
        panel._on_tree_item_expanded(top, tier_idx=0)  # collapse/re-expand
        assert top.childCount() == 1
        assert top.child(0).text(0) == "TestGenus"

    def test_no_deeper_data_shows_a_real_message_not_a_crash(self):
        # A family with no genus-rank descendant anywhere in its subtree.
        family_only = _node("10", "LonelyFamily", "family", reads=10,
                             children=[_node("11", "NoRankChild", "no rank", reads=10)])
        tree_data = _node("1", "root", "no rank", children=[family_only])
        panel = TopTaxaPanel()
        panel.load_tree(tree_data, ["s1"])
        tree = panel._make_tree(panel._all_rows["Other"], tier_idx=0)
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=0)
        assert top.childCount() == 1
        assert "no genus-level data" in top.child(0).text(0).lower()


class TestSpeciesTierAssemblyStatsExpand:
    """The species-tier leaf's own expand fetches genus/family
    assembly-readiness lineage stats -- exactly the same
    get_lineage_assembly_stats() call assembly_panel.py's species rows use."""

    def _candidate(self, **overrides):
        from types import SimpleNamespace
        base = dict(
            taxon_id="100", taxon_name="TestGenus", tier="A",
            direct_reads=250, est_depth=3.2, est_breadth_pct=61.0,
        )
        base.update(overrides)
        return SimpleNamespace(**base)

    def test_no_db_path_shows_a_message_not_a_crash(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=2)  # cutoff = Species
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=2)
        assert top.childCount() == 1
        assert "database" in top.child(0).text(0).lower()

    def test_expanding_species_fetches_and_shows_genus_family_stats(self, monkeypatch):
        import fillet.assembly_readiness as ar
        genus_cand = self._candidate(taxon_id="100", taxon_name="TestGenus", tier="A")
        family_cand = self._candidate(taxon_id="10", taxon_name="TestFamily", tier="B")
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": genus_cand, "family": family_cand},
        )
        panel = TopTaxaPanel()
        panel.set_db_path("irrelevant.fillet")
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=2)  # cutoff = Species
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=2)
        assert top.childCount() == 2
        labels = {top.child(i).text(0) for i in range(top.childCount())}
        assert any("Genus" in lbl and "TestGenus" in lbl for lbl in labels)
        assert any("Family" in lbl and "TestFamily" in lbl for lbl in labels)

    def test_no_lineage_data_shows_a_real_message(self, monkeypatch):
        import fillet.assembly_readiness as ar
        monkeypatch.setattr(ar, "get_lineage_assembly_stats", lambda *a, **k: {"genus": None, "family": None})
        panel = TopTaxaPanel()
        panel.set_db_path("irrelevant.fillet")
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=2)
        top = tree.topLevelItem(0)
        panel._on_tree_item_expanded(top, tier_idx=2)
        assert top.childCount() == 1
        assert "no" in top.child(0).text(0).lower()


class TestClickSelectsTaxonInMainTree:
    def test_clicking_family_row_emits_its_taxid(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        top = tree.topLevelItem(0)
        captured = []
        panel.navigate_requested.connect(captured.append)
        panel._on_row_clicked(top, 0)
        assert captured == ["10"]

    def test_clicking_dummy_placeholder_emits_nothing(self):
        panel = TopTaxaPanel()
        panel.load_tree(_family_genus_species_tree(), ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        dummy = tree.topLevelItem(0).child(0)
        captured = []
        panel.navigate_requested.connect(captured.append)
        panel._on_row_clicked(dummy, 0)
        assert captured == []


class TestSetDbPath:
    def test_stores_db_path(self):
        panel = TopTaxaPanel()
        panel.set_db_path("/some/path.fillet")
        assert panel._db_path == "/some/path.fillet"

    def test_none_becomes_empty_string(self):
        panel = TopTaxaPanel()
        panel.set_db_path(None)
        assert panel._db_path == ""


class TestTierColorsMatchCanonicalPalette:
    """_TIER_COLORS (used for the "T" column badge foreground) must agree
    with the SAME tier's colour everywhere else in the GUI (tree_graphics.py's
    _AUTH_TIER_COLORS, which analysis_panel.py's own _TIER_COLORS already
    matches) -- otherwise a flagged (tier 0) taxon renders with a neutral grey
    badge while a merely-thin-evidence (tier 5) taxon renders in alarm red,
    exactly backwards from what the colour is supposed to communicate. This is
    the same class of tier-0/tier-5 colour inversion already found and fixed
    in tree_graphics.py's own inline spider-glyph dict."""

    def test_tier_0_is_red_not_grey(self):
        from fillet.gui.top_taxa_panel import _TIER_COLORS

        assert QColor(_TIER_COLORS[0]).name().lower() == "#d62728", (
            "tier 0 (rejected/flagged) must be red (tier-symbol X red), matching "
            "tree_graphics.py's _AUTH_TIER_COLORS[0]"
        )

    def test_tier_5_is_grey_not_red(self):
        from fillet.gui.top_taxa_panel import _TIER_COLORS

        assert QColor(_TIER_COLORS[5]).name().lower() == "#8c8c8c", (
            "tier 5 (present only, minimal evidence) must be the tier-symbol grey, "
            "matching tree_graphics.py's _AUTH_TIER_COLORS[5]"
        )

    def test_matches_tree_graphics_auth_tier_colors_for_every_tier(self):
        from fillet.gui.top_taxa_panel import _TIER_COLORS
        from fillet.gui.tree_graphics import _AUTH_TIER_COLORS

        for tier in range(6):
            assert QColor(_TIER_COLORS[tier]).name() == _AUTH_TIER_COLORS[tier].name(), (
                f"tier {tier}: top_taxa_panel._TIER_COLORS "
                f"({QColor(_TIER_COLORS[tier]).name()}) disagrees with "
                f"tree_graphics._AUTH_TIER_COLORS ({_AUTH_TIER_COLORS[tier].name()})"
            )

    def test_row_fill_uses_canonical_tier_color(self):
        """End-to-end: a species row with tier 0 must actually be painted
        red, not the old swapped dark-grey, when the tree is populated and
        filled in via _fill_item."""
        panel = TopTaxaPanel()
        tree_data = _family_genus_species_tree()
        # root -> Metazoa -> TestFamily -> TestGenus -> TestSpecies
        species_node = tree_data["children"][0]["children"][0]["children"][0]["children"][0]
        # Flag the species leaf as tier 0 (rejected/flagged).
        species_node["metrics"]["authenticity_tier"] = 0
        panel.load_tree(tree_data, ["s1"])
        tree = panel._make_tree(panel._all_rows["Animals"], tier_idx=0)
        family_item = tree.topLevelItem(0)
        panel._on_tree_item_expanded(family_item, tier_idx=0)
        genus_item = family_item.child(0)
        panel._on_tree_item_expanded(genus_item, tier_idx=1)
        species_item = genus_item.child(0)
        # _on_tree_item_expanded's genus->species leaf fetch already ran
        # _fill_item on the species row (tier 0) -- check its foreground
        # directly reflects tier 0's canonical red, not the old inverted grey.
        assert species_item.foreground(3).color().name() == "#d62728"
