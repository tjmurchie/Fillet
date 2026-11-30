"""Tests for fillet.gui.tree_graphics -- pure-Python (non-Qt-display) logic only:
_LayoutNode construction, TaxonGraphicsTree._build_tooltip (a @staticmethod
callable without instantiating the QGraphicsView), and _smart_collapse_node.
Follows the same headless-import pattern already used by test_alignment_panel.py.

2026-07 audit findings covered here (found during a GUI data-binding audit --
Tyler: "make sure all of the info that appears in the GUI is directly linked
properly to the real data in the files"):
1. _build_tooltip read m.get("mean_breadth")/m.get("unique_refs")/m.get("rpm")
   -- none of which are real field names ever written into a taxon's metrics
   dict (the real names are mean_reference_breadth/unique_references/
   reads_per_million) -- so the "Mean breadth"/"Unique refs"/"RPM" tooltip
   rows never appeared regardless of the real underlying value.
2. _FLAG_DESCRIPTIONS was built from a stale flag vocabulary (low_complexity,
   high_blank, stack_concentration, conflicted, missing_damage) that
   relic_lca.py's summarize_assignments() never actually writes -- 12 of the
   14 real flags had no description entry, falling back to showing the raw
   internal flag string in the tooltip.
3. _smart_collapse_node's _CRITICAL set included "phylo_isolated", a flag
   name relic_lca.py never writes -- dead, always-false code that made
   low_read_support the only flag this check ever actually caught.
"""
from __future__ import annotations

import pytest

from fillet.gui.tree_graphics import (
    TaxonGraphicsTree, _LayoutNode, _build_layout_tree, _metric_color,
    _node_passes_support, _smart_collapse_node,
)


def _make_node(metrics=None, flags=None, taxid="9", name="Test", rank="species"):
    data = {
        "taxid": taxid, "name": name, "rank": rank,
        "flags": flags or [],
        "metrics": metrics or {},
        "children": [],
    }
    return _LayoutNode(data, depth=0, parent=None)


class TestBuildTooltipFieldNames:
    def test_mean_breadth_reads_real_field_name(self):
        node = _make_node(metrics={"mean_reference_breadth": 0.55, "by_sample": {}})
        html = TaxonGraphicsTree._build_tooltip(node)
        assert "Mean breadth" in html
        assert "0.550" in html

    def test_unique_refs_reads_real_field_name(self):
        node = _make_node(metrics={"unique_references": 7, "by_sample": {}})
        html = TaxonGraphicsTree._build_tooltip(node)
        assert "Unique refs" in html
        assert ">7<" in html

    def test_rpm_reads_real_field_name(self):
        node = _make_node(metrics={"reads_per_million": 12.3, "by_sample": {}})
        html = TaxonGraphicsTree._build_tooltip(node)
        assert "RPM" in html
        assert "12.30" in html

    def test_absent_fields_omit_rows(self):
        node = _make_node(metrics={"by_sample": {}})
        html = TaxonGraphicsTree._build_tooltip(node)
        assert "Mean breadth" not in html
        assert "Unique refs" not in html
        assert "RPM" not in html


class TestFlagDescriptions:
    """_FLAG_DESCRIPTIONS must cover the real flag vocabulary relic_lca.py's
    summarize_assignments() actually writes (grepped every flags.append(...)
    call there), not a stale/renamed set."""

    REAL_FLAGS = [
        "negative_control_overlap", "conflicted_reads_present", "low_read_support",
        "no_reference_length_for_breadth", "low_reference_breadth",
        "stacked_locus_warning", "high_ses_warning", "single_reference_species",
        "incongruent_with_dominant", "user_contaminant",
        "stacking_present_but_supported", "short_reference_unassessable",
        "windows_rank_promoted", "short_fragment_only",
    ]

    def test_every_real_flag_has_a_description(self):
        descs = TaxonGraphicsTree._FLAG_DESCRIPTIONS
        missing = [f for f in self.REAL_FLAGS if f not in descs]
        assert not missing, f"Missing tooltip descriptions for real flags: {missing}"

    def test_stale_flag_names_removed(self):
        descs = TaxonGraphicsTree._FLAG_DESCRIPTIONS
        for stale in ("low_complexity", "high_blank", "stack_concentration", "conflicted", "missing_damage"):
            assert stale not in descs


class TestSmartCollapseCriticalFlags:
    def test_low_read_support_flag_prevents_good_status(self):
        node = _make_node(flags=["low_read_support"])
        node.reads = 100  # plenty of reads, but the flag alone should matter
        assert _smart_collapse_node(node, min_reads=1, large_tree=False, depth_cap=99) is False

    def test_dead_phylo_isolated_flag_no_longer_referenced(self):
        """phylo_isolated was never a real flag (relic_lca.py never writes
        it) -- a node carrying that string as its only flag must NOT be
        treated as critical, since nothing in the real pipeline ever
        produces it and it shouldn't silently force node expansion."""
        node = _make_node(flags=["phylo_isolated"])
        node.reads = 100
        assert _smart_collapse_node(node, min_reads=1, large_tree=False, depth_cap=99) is True


class TestVirtualNodeSurvivesSupportFilter:
    """2026-07 audit finding: _node_passes_support() (the function actually used
    to prune leaves in _build_layout_tree) never checked is_virtual_node, unlike
    a separate, dead _passes_support_filter() method elsewhere in this file that
    already documented the intended behavior ("always show the unclassified
    branch"). Virtual leaves (the synthetic __no_hits__ etc. children of the
    "Unclassified & Excluded" branch) have no real mean_damage/mean_posterior
    (always 0) and no authenticity_tier -- every "moderate"/"confident"/"high"
    preset requires reads/damage/posterior/tier thresholds a virtual leaf can
    never clear, so the whole branch silently vanished under any filter
    stricter than "all", with no indication it was filtered rather than empty.
    """

    def _virtual_leaf(self, reads=0):
        data = {
            "taxid": "__no_hits__", "name": "No hits", "rank": "no rank",
            "is_virtual_node": True, "virtual_category": "no_hits",
            "flags": [], "metrics": {"hard_reads": reads, "by_sample": {}}, "children": [],
        }
        return _LayoutNode(data, depth=1, parent=None)

    def _real_leaf(self, reads=0):
        data = {
            "taxid": "9", "name": "Real taxon", "rank": "species",
            "flags": [], "metrics": {"hard_reads": reads, "by_sample": {}}, "children": [],
        }
        return _LayoutNode(data, depth=1, parent=None)

    @pytest.mark.parametrize("sf", ["moderate", "confident", "high", "flagged"])
    def test_virtual_leaf_passes_every_filter_level(self, sf):
        node = self._virtual_leaf(reads=0)
        assert _node_passes_support(node, sf) is True

    @pytest.mark.parametrize("sf", ["moderate", "confident", "high"])
    def test_real_leaf_with_same_weak_metrics_still_fails(self, sf):
        # Confirms the fix didn't accidentally weaken real filtering --
        # only is_virtual_node nodes get the bypass.
        node = self._real_leaf(reads=0)
        assert _node_passes_support(node, sf) is False

    def test_virtual_branch_survives_build_layout_tree_pruning(self):
        data = {
            "taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 500, "by_sample": {}},
            "children": [
                {
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "no rank", "is_virtual_node": True,
                    "metrics": {"hard_reads": 5, "by_sample": {}},
                    "children": [
                        {
                            "taxid": "__no_hits__", "name": "No hits",
                            "rank": "no rank", "is_virtual_node": True,
                            "metrics": {"hard_reads": 5, "by_sample": {}},
                            "children": [],
                        },
                    ],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {"hard_reads": 3, "by_sample": {}},  # too few reads for "high"
                    "children": [],
                },
            ],
        }
        root = _build_layout_tree(data, support_filter="high")
        assert root is not None
        child_taxids = {c.taxid for c in root.children}
        assert "__unclassified__" in child_taxids, "virtual branch was pruned"
        assert "9" not in child_taxids, "low-read real taxon should still be pruned"
        virtual_branch = next(c for c in root.children if c.taxid == "__unclassified__")
        assert len(virtual_branch.children) == 1
        assert virtual_branch.children[0].taxid == "__no_hits__"

    def test_virtual_branch_survives_real_production_selected_samples_pruning(self):
        """2026-10 audit finding: the test above calls _build_layout_tree with
        selected_samples=None (the default) -- but selected_samples() only
        ever returns None for a zero-sample file, so EVERY real production
        load passes an explicit sample list, which this test didn't cover.
        viewer_sqlite._build_virtual_nodes() emits virtual-node metrics with
        NO by_sample key at all (confirmed directly in that function); when
        selected_samples is a real list, node.by_sample filters the (empty)
        by_sample_raw dict to {}, so node.reads became 0 and the unrelated
        read-based prune ("if node.reads == 0 and not node.children") a few
        lines below silently deleted the whole virtual branch -- a SEPARATE,
        earlier pruning site than _node_passes_support's own is_virtual_node
        bypass, which never even got reached."""
        data = {
            "taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 500, "by_sample": {"S1": {"hard_reads": 500}}},
            "children": [
                {
                    # Real production shape: no "by_sample" key at all.
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "virtual", "is_virtual_node": True,
                    "metrics": {"hard_reads": 5, "weighted_reads": 0.0, "direct_hard_reads": 5},
                    "children": [
                        {
                            "taxid": "__no_hits__", "name": "No alignments",
                            "rank": "virtual", "is_virtual_node": True,
                            "metrics": {"hard_reads": 5, "weighted_reads": 0.0, "direct_hard_reads": 5},
                            "children": [],
                        },
                    ],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {"hard_reads": 500, "by_sample": {"S1": {"hard_reads": 500}}},
                    "children": [],
                },
            ],
        }
        root = _build_layout_tree(data, selected_samples=["S1"], support_filter="all")
        assert root is not None
        child_taxids = {c.taxid for c in root.children}
        assert "__unclassified__" in child_taxids, "virtual branch was pruned with a real selected_samples list"
        assert "9" in child_taxids
        virtual_branch = next(c for c in root.children if c.taxid == "__unclassified__")
        assert len(virtual_branch.children) == 1
        assert virtual_branch.children[0].taxid == "__no_hits__"
        assert virtual_branch.reads == 5  # full count shown, not scoped to selected_samples


class TestTierZeroDoesNotBypassSupportFilters:
    """2026-10 audit finding (chunk 30): _node_passes_support()'s tier check
    was `tier > lvl["tier"]` -- tier 0 ("flagged"/rejected, relic_lca.py's
    worst classification) is numerically SMALLER than every real threshold
    (3/4/5), so it always satisfied this comparison and passed "Confident"/
    "High" filters real tier 4/5 taxa correctly failed. Fixed with an
    explicit tier==0 check, while preserving the "all"/"minimal"/"low"
    presets' own lvl["tier"]==99 "no tier constraint" sentinel."""

    def _node(self, tier, reads=100, damage=0.5, posterior=0.95):
        data = {
            "taxid": "9", "name": "Flagged taxon", "rank": "species",
            "flags": [], "children": [],
            "metrics": {
                "hard_reads": reads, "authenticity_tier": tier,
                "mean_damage_score": damage, "mean_posterior": posterior,
                "by_sample": {},
            },
        }
        return _LayoutNode(data, depth=1, parent=None)

    @pytest.mark.parametrize("sf", ["moderate", "confident", "high"])
    def test_tier_zero_fails_real_confidence_thresholds(self, sf):
        node = self._node(tier=0)
        assert _node_passes_support(node, sf) is False

    @pytest.mark.parametrize("sf", ["all", "minimal", "low"])
    def test_tier_zero_still_passes_no_tier_constraint_presets(self, sf):
        # These presets deliberately impose no tier floor at all (lvl["tier"]
        # == 99) -- a flagged taxon must still show up under "All"/"Minimal"/
        # "Low", same as any other taxon meeting their (lower) read bar.
        node = self._node(tier=0)
        assert _node_passes_support(node, sf) is True

    def test_real_tier_one_still_passes_confident(self):
        # Regression guard: the fix must not weaken real tier filtering.
        node = self._node(tier=1)
        assert _node_passes_support(node, "confident") is True

    def test_real_tier_five_still_fails_confident(self):
        node = self._node(tier=5)
        assert _node_passes_support(node, "confident") is False


class TestLayoutNodeTierFallbackIsWorstWins:
    """_LayoutNode.__init__'s per-sample tier fallback (used when a node's
    aggregate metrics have no top-level authenticity_tier) picks the WORST
    sample's tier, ranked by tier_rank() so flagged tier 0 is the worst."""

    def _node_with_by_sample_tiers(self, tiers_by_sample):
        data = {
            "taxid": "9", "name": "Test", "rank": "species", "flags": [], "children": [],
            "metrics": {
                "by_sample": {
                    sid: {"authenticity_tier": t} for sid, t in tiers_by_sample.items()
                },
            },
        }
        return _LayoutNode(data, depth=0, parent=None)

    def test_flagged_tier_in_any_sample_wins(self):
        node = self._node_with_by_sample_tiers({"S1": 1, "S2": 0})
        assert node.authenticity_tier == 0

    def test_all_flagged_stays_flagged(self):
        node = self._node_with_by_sample_tiers({"S1": 0, "S2": 0})
        assert node.authenticity_tier == 0

    def test_weakest_real_tier_wins_when_none_is_flagged(self):
        node = self._node_with_by_sample_tiers({"S1": 2, "S2": 5, "S3": 1})
        assert node.authenticity_tier == 5

    def test_badge_comes_from_the_worst_sample(self):
        data = {
            "taxid": "9", "name": "Test", "rank": "species", "flags": [], "children": [],
            "metrics": {"by_sample": {
                "S1": {"authenticity_tier": 1, "authenticity_badge": "best"},
                "S2": {"authenticity_tier": 4, "authenticity_badge": "weak"},
            }},
        }
        node = _LayoutNode(data, depth=0, parent=None)
        assert (node.authenticity_tier, node.authenticity_badge) == (4, "weak")


class TestSimulationColorMode:
    """Phase E: 'colour by simulation truth' -- _LayoutNode picks up the
    simulation_* fields ViewerDB.payload() attaches, and _metric_color()'s
    "simulation" branch maps each dominant category to the dedicated palette
    from main_window.py (Tyler, 2026-07-13: a fresh palette, not the existing
    tier colours -- confirmed exact category->colour mapping here)."""

    @pytest.fixture(autouse=True)
    def _pin_theme(self):
        # C_BORDER/C_DIM are module-level QColor singletons that apply_theme()
        # mutates in place -- another test module elsewhere in the suite may
        # leave them on a non-default theme. Pin to Dark Navy (the hardcoded
        # hex values below assume it) so this test is order-independent.
        from fillet.gui.main_window import apply_theme
        apply_theme("Dark Navy")
        yield
        apply_theme("Dark Navy")

    def _node_with_category(self, category):
        return _make_node(metrics={
            "simulation_category": category, "simulation_n_simulated": 10,
            "simulation_recall": 0.8, "simulation_divergence": 0.0,
            "simulation_mean_tas": 0.8, "by_sample": {},
        })

    def test_layout_node_picks_up_simulation_fields(self):
        node = self._node_with_category("TP_exact")
        assert node.simulation_category == "TP_exact"
        assert node.simulation_n_simulated == 10
        assert node.simulation_recall == pytest.approx(0.8)
        assert node.simulation_mean_tas == pytest.approx(0.8)

    def test_no_simulation_data_is_none_not_a_stale_default(self):
        node = _make_node(metrics={"by_sample": {}})
        assert node.simulation_category is None

    @pytest.mark.parametrize("category,expected_name", [
        ("TP_exact", "#36af88"),
        ("TP_conservative", "#1f936d"),
        ("pTP", "#097250"),
        ("near_TP", "#6baa08"),
        ("FP_moderate", "#a86e00"),
        ("FP_severe", "#b40005"),
        ("TN", "#4c53a8"),
        ("unclassified", "#7890a0"),
    ])
    def test_each_category_maps_to_its_own_colour(self, category, expected_name):
        node = self._node_with_category(category)
        color = _metric_color(node, "simulation")
        assert color.name() == expected_name

    def test_non_simulated_taxon_gets_the_neutral_border_colour_not_a_category_colour(self):
        # A taxon that was never a simulated taxon at all is distinct from
        # "unclassified" (which means it WAS simulated but got no call) --
        # must not collapse to the same colour as either real category.
        node = _make_node(metrics={"by_sample": {}})
        color = _metric_color(node, "simulation")
        assert color.name() == "#2c3a4a"  # C_BORDER

    def _node_with_specificity(self, category, specificity):
        return _make_node(metrics={
            "simulation_category": category, "simulation_fp_specificity": specificity,
            "simulation_n_simulated": 10, "simulation_recall": 0.8,
            "simulation_divergence": 0.0, "simulation_mean_tas": 0.8, "by_sample": {},
        })

    @pytest.mark.parametrize("category,specificity,expected_name", [
        ("FP_moderate", "species", "#a86e00"),
        ("FP_moderate", "ancestral", "#cba55b"),
        ("FP_severe", "species", "#b40005"),
        ("FP_severe", "ancestral", "#dc6366"),
    ])
    def test_fp_specificity_variant_takes_priority_over_base_category_colour(
        self, category, specificity, expected_name,
    ):
        node = self._node_with_specificity(category, specificity)
        assert node.simulation_fp_specificity == specificity
        color = _metric_color(node, "simulation")
        assert color.name() == expected_name

    def test_missing_specificity_falls_back_to_base_category_colour(self):
        # Older data / a category with no specificity concept (e.g. TP_exact)
        # must still resolve via the base _SIM_CATEGORY_COLORS lookup, not crash
        # or silently show C_BORDER.
        node = self._node_with_category("FP_moderate")
        assert node.simulation_fp_specificity is None
        color = _metric_color(node, "simulation")
        assert color.name() == "#a86e00"


# ─── Qt-requiring tests below (mini spider-glyph tier colours) ─────────────────
# 2026-07 audit finding: _draw_spider_node's own inline tier-colour dict had
# tier 0 ("Rejected") and tier 5 ("Uncertain") swapped relative to
# _AUTH_TIER_COLORS (also used by auth_panel.py's _TIER_COLORS) -- a flagged
# taxon's mini spider glyph showed grey instead of red.
import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402
from unittest.mock import MagicMock  # noqa: E402

from fillet.gui.tree_graphics import _NodeItem, _AUTH_TIER_COLORS  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _spider_node_item(tier):
    data = {
        "taxid": "9", "name": "Test", "rank": "species", "flags": [],
        "metrics": {"authenticity_tier": tier, "by_sample": {}}, "children": [],
    }
    layout_node = _LayoutNode(data, depth=0, parent=None)
    item = _NodeItem(layout_node, radius=10.0, color=QColor("#888888"), sample_colors={})
    item._spider_vals = [0.5] * 7
    return item


def _poly_edge_color_names(painter):
    """Colours of every pen set on the painter (v4: the data-polygon edge carries the tier colour; the
    old tier-coloured border circle became the split C/A ring)."""
    return {c.args[0].color().name() for c in painter.setPen.call_args_list
            if c.args and hasattr(c.args[0], "color")}


class TestSpiderNodeTierColours:
    def test_tier_zero_uses_the_canonical_red_not_grey(self):
        item = _spider_node_item(tier=0)
        painter = MagicMock()
        item._draw_spider_node(painter, r=10.0)
        assert _poly_edge_color_names(painter) & {_AUTH_TIER_COLORS[0].name()}

    def test_tier_five_uses_the_canonical_blue_grey_not_red(self):
        item = _spider_node_item(tier=5)
        painter = MagicMock()
        item._draw_spider_node(painter, r=10.0)
        assert _poly_edge_color_names(painter) & {_AUTH_TIER_COLORS[5].name()}

    def test_tiers_one_through_four_match_canonical_palette(self):
        for tier in (1, 2, 3, 4):
            item = _spider_node_item(tier=tier)
            painter = MagicMock()
            item._draw_spider_node(painter, r=10.0)
            assert _poly_edge_color_names(painter) & {_AUTH_TIER_COLORS[tier].name()}


class TestSpiderNodeNaNRadiusIsNeutralNotTheFloor:
    """Round-2 fix (2026-09-24): _draw_spider_node's data-polygon radius
    mapping (max(0.05, v) * r) silently collapsed a NaN spoke value ("not
    applicable/unmeasurable" -- see authenticity_spokes.metrics_to_values's
    docstring, e.g. Coverage on a coordinate-free ancestor-only row) to the
    near-zero floor, since every comparison against NaN is False. That made
    the mini tree-node spider glyph visually pinch in at that vertex exactly
    as if the evidence were genuinely near-zero, the opposite of
    "unmeasurable". Confirms the fix: a NaN spoke now draws at a FIXED
    neutral radius (shared with spider_widget.py's own NA constant), distinct
    from the old floor."""

    def _polygon_vertex_radii(self, item, r=10.0):
        import math as _math
        painter = MagicMock()
        item._draw_spider_node(painter, r=r)
        # The data polygon is the LAST drawPolygon() call (after the 3 web
        # ring polygons drawn earlier in the same method).
        poly = painter.drawPolygon.call_args_list[-1].args[0]
        return [_math.hypot(poly[i].x(), poly[i].y()) for i in range(len(poly) - 1)]

    def test_nan_spoke_uses_the_neutral_na_radius_not_the_old_floor(self):
        from fillet.gui.tree_graphics import _SPIDER_NA_RADIUS_FRAC

        item = _spider_node_item(tier=1)
        item._spider_vals = [float("nan"), 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]
        radii = self._polygon_vertex_radii(item, r=10.0)
        assert radii[0] == pytest.approx(_SPIDER_NA_RADIUS_FRAC * 10.0)
        # fix round 2: a mid-radius (0.5) N/A vertex read like a 50% value; the
        # N/A vertex now sits at the centre sliver (the true-length convention).
        assert radii[0] < 0.2 * 10.0, "a NaN spoke must not read like a mid-radius value"

    def test_undamaged_library_damage_is_drawn_grey_hatched_not_scored(self):
        from qtpy.QtCore import Qt
        from fillet.authenticity_spokes import SpokeContext
        import fillet.gui.tree_graphics as tg
        tg.set_spoke_context(SpokeContext(library_excess=0.0))
        try:
            data = {"taxid": "9", "name": "Test", "rank": "species", "flags": [],
                    "metrics": {"authenticity_tier": 1, "by_sample": {},
                                "terminus_ct_n": 5000, "terminus_ga_n": 5000,
                                "interior_ct_rate": 0.01, "interior_ga_rate": 0.01,
                                "terminus_ct_5p": 0.01, "terminus_ga_3p": 0.01,
                                "cumulative_hard_reads": 5000, "direct_weighted_reads": 500,
                                "evidence_reads": 10},
                    "children": []}
            item = _NodeItem(_LayoutNode(data, depth=0, parent=None), radius=10.0,
                             color=QColor("#888888"), sample_colors={})
        finally:
            tg.set_spoke_context(None)
        assert item._spider_dmg_muted
        painter = MagicMock()
        item._draw_spider_node(painter, r=10.0)
        brushes = [c.args[0] for c in painter.setBrush.call_args_list if c.args]
        assert any(getattr(b, "style", lambda: None)() == Qt.BDiagPattern for b in brushes)

    def test_real_values_unaffected_by_the_nan_handling(self):
        item = _spider_node_item(tier=1)
        item._spider_vals = [0.0, 0.3, 0.7, 1.0, 0.5, 0.5, 0.5]
        radii = self._polygon_vertex_radii(item, r=10.0)
        # v4: vertices are in DISPLAY order (Damage, Blank ctrl, Coverage, Reads, Posterior, ...)
        assert radii[0] == pytest.approx(0.05 * 10.0)  # Damage: floor still applies to real 0.0
        assert radii[1] == pytest.approx(0.5 * 10.0)   # Blank ctrl
        assert radii[2] == pytest.approx(0.3 * 10.0)   # Coverage
        assert radii[3] == pytest.approx(1.0 * 10.0)   # Reads
        assert radii[4] == pytest.approx(0.7 * 10.0)   # Posterior


class TestEcoSupportBadge:
    """2026-07 audit finding: eco_support (GBIF/palaeo regional-taxa confirmation)
    was correctly computed with cross-sample fallback (_LayoutNode.eco_support)
    and copied onto _NodeItem (self._eco_support) but never actually drawn --
    no badge anywhere in the tree, unlike fos_support's fossil badge."""

    def _node_item(self, eco_support):
        data = {
            "taxid": "9", "name": "Test", "rank": "species", "flags": [],
            "metrics": {"eco_support": eco_support, "by_sample": {}}, "children": [],
        }
        layout_node = _LayoutNode(data, depth=0, parent=None)
        return _NodeItem(layout_node, radius=10.0, color=QColor("#888888"), sample_colors={})

    def test_eco_support_true_draws_globe_badge(self):
        item = self._node_item(eco_support=True)
        painter = MagicMock()
        item._paint_impl(painter)
        texts = [c.args[-1] for c in painter.drawText.call_args_list]
        assert "\U0001F30D" in texts

    def test_eco_support_false_draws_no_globe_badge(self):
        item = self._node_item(eco_support=False)
        painter = MagicMock()
        item._paint_impl(painter)
        texts = [c.args[-1] for c in painter.drawText.call_args_list]
        assert "\U0001F30D" not in texts


class TestEcoGateFlagBadge:
    """Phase 4 of the graduated-plausibility plan: extend the eco badge to also
    draw (in a different color) when eco_implausibility_flag/organelle_gap_flag
    fired -- these are mutually exclusive with eco_support=True (the flag only
    fires when eco_support is confidently False), so this is a 3-state badge:
    green (eco_support), red (gate flagged), or absent (neither)."""

    def _node_item(self, metrics):
        data = {
            "taxid": "9", "name": "Test", "rank": "species", "flags": [],
            "metrics": {**metrics, "by_sample": metrics.get("by_sample", {})}, "children": [],
        }
        layout_node = _LayoutNode(data, depth=0, parent=None)
        return _NodeItem(layout_node, radius=10.0, color=QColor("#888888"), sample_colors={})

    def test_layout_node_copies_gate_flags_and_weight(self):
        layout_node = _LayoutNode({
            "taxid": "9", "name": "Test", "rank": "species", "flags": [],
            "metrics": {
                "eco_implausibility_flag": True, "eco_implausibility_weight": 0.5,
                "organelle_gap_flag": False, "organelle_gap_weight": 1.0,
                "by_sample": {},
            }, "children": [],
        }, depth=0, parent=None)
        assert layout_node.eco_implausibility_flag is True
        assert layout_node.organelle_gap_flag is False
        assert layout_node.eco_gate_weight == pytest.approx(0.5)

    def test_layout_node_gate_weight_defaults_to_noop_when_not_flagged(self):
        layout_node = _LayoutNode({
            "taxid": "9", "name": "Test", "rank": "species", "flags": [],
            "metrics": {"by_sample": {}}, "children": [],
        }, depth=0, parent=None)
        assert layout_node.eco_implausibility_flag is False
        assert layout_node.organelle_gap_flag is False
        assert layout_node.eco_gate_weight == pytest.approx(1.0)

    def test_layout_node_gate_flag_falls_back_across_samples(self):
        layout_node = _LayoutNode({
            "taxid": "9", "name": "Test", "rank": "species", "flags": [],
            "metrics": {
                "by_sample": {
                    "S1": {"eco_implausibility_flag": False},
                    "S2": {"eco_implausibility_flag": True, "eco_implausibility_weight": 0.4},
                },
            }, "children": [],
        }, depth=0, parent=None)
        assert layout_node.eco_implausibility_flag is True
        assert layout_node.eco_gate_weight == pytest.approx(0.4)

    def test_gate_flagged_draws_globe_badge_when_eco_support_false(self):
        item = self._node_item({
            "eco_support": False, "eco_implausibility_flag": True,
            "eco_implausibility_weight": 0.5,
        })
        painter = MagicMock()
        item._paint_impl(painter)
        texts = [c.args[-1] for c in painter.drawText.call_args_list]
        assert "\U0001F30D" in texts

    def test_eco_support_true_takes_precedence_over_gate_flag(self):
        """Shouldn't happen in practice (mutually exclusive upstream), but the
        badge logic itself must not draw the globe twice if both are somehow set."""
        item = self._node_item({
            "eco_support": True, "eco_implausibility_flag": True,
            "eco_implausibility_weight": 0.5,
        })
        painter = MagicMock()
        item._paint_impl(painter)
        texts = [c.args[-1] for c in painter.drawText.call_args_list]
        assert texts.count("\U0001F30D") == 1

    def test_neither_flag_draws_no_globe_badge(self):
        item = self._node_item({"eco_support": False})
        painter = MagicMock()
        item._paint_impl(painter)
        texts = [c.args[-1] for c in painter.drawText.call_args_list]
        assert "\U0001F30D" not in texts


class TestForceShowLabelOverride:
    """2026-07-24: dense trees show many overlapping/unreadable intermediate
    labels -- collision-avoidance (above/below/left/right) and importance-
    gated visibility modes ("all"/"direct"/"direct_major") already existed,
    but there was no way to force ONE specific low-importance node's label
    to show regardless of the active mode. force_show_label (default False)
    is checked before the mode-dependent logic in _should_show_label()."""

    def _tree_with_node(self, direct_reads=0, rank="order"):
        tree = TaxonGraphicsTree()
        data = {
            "taxid": "9", "name": "Test", "rank": rank, "flags": [],
            "metrics": {"direct_hard_reads": direct_reads, "by_sample": {}}, "children": [],
        }
        node = _LayoutNode(data, depth=0, parent=None)
        return tree, node

    def test_default_is_false_and_follows_normal_visibility_rules(self):
        tree, node = self._tree_with_node(direct_reads=0, rank="species")  # not a major rank
        tree.set_label_visibility("direct")
        assert node.force_show_label is False
        assert tree._should_show_label(node) is False  # no direct reads, mode="direct"

    def test_force_show_label_overrides_direct_mode(self):
        tree, node = self._tree_with_node(direct_reads=0, rank="species")
        tree.set_label_visibility("direct")
        node.force_show_label = True
        assert tree._should_show_label(node) is True

    def test_force_show_label_overrides_direct_major_mode_for_a_minor_rank(self):
        tree, node = self._tree_with_node(direct_reads=0, rank="species")
        tree.set_label_visibility("direct_major")  # species isn't in _MAJOR_RANKS
        assert tree._should_show_label(node) is False
        node.force_show_label = True
        assert tree._should_show_label(node) is True

    def test_toggle_force_label_sets_the_flag(self):
        tree, node = self._tree_with_node()
        assert node.force_show_label is False
        tree._toggle_force_label(node, True)
        assert node.force_show_label is True
        tree._toggle_force_label(node, False)
        assert node.force_show_label is False

    def test_toggle_force_label_does_not_crash_with_no_root(self):
        tree, node = self._tree_with_node()
        assert tree._root is None
        tree._toggle_force_label(node, True)  # _relayout() must no-op safely
        assert node.force_show_label is True
