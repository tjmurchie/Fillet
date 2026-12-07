"""2026-12-03: Taxon details panel -- visible tier reason, user-set T6 text, numeric spoke strip, extra interpretation rows,
corrected tooltips, '-' for the conflicted fraction of a node with no direct reads. Each test fails on the 14de461 panel."""
from __future__ import annotations

import pytest

pytest.importorskip("qtpy")

from fillet.authenticity_spokes import SPOKE_NAMES, make_context, spoke_panel, is_na


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    yield app


C6 = dict(
    rank="species", tier_scheme="c6", authenticity_tier=2, authenticity_badge="*", tier_lines_met=5, tier_lines_assessable=6,
    tier_lines_detail="damage=met;coverage=met;posterior=met;reads=met;blank=na;robustness=met;identity=met;eco=na;damage_state=damaged",
    terminus_ct_5p=0.20, terminus_ga_3p=0.18, terminus_ct_n=400, terminus_ga_n=380, interior_ct_rate=0.012, interior_ga_rate=0.013,
    hard_reads=800, weighted_reads=790.0, cumulative_hard_reads=800, direct_hard_reads=700, direct_weighted_reads=690.0,
    mean_posterior=0.97, best_reference_breadth=0.2, evidence_reads=700, mean_pident=98.5, mean_aligned_len=45, mean_qcov=0.95,
    mean_entropy=0.5, mean_hit_uniqueness=0.9, mean_damage_score=0.06, blank_fraction=0.0, median_frag_len=48.0,
    coverage_gini=0.42, stacking_status="stack_warning", plausibility_category="extant_in_region", eco_checked=True,
    eco_support=False, conflicted_reads=5, direct_conflicted_fraction=0.1,
)


def _panel(m, ctx=None):
    from fillet.gui.main_window import TaxonDetailPanel
    p = TaxonDetailPanel()
    p._settings.remove(TaxonDetailPanel.COLLAPSE_KEY)
    if ctx is not None:
        p.set_spoke_context(ctx)
    p.show_node({"taxid": "9", "name": "Taxon", "rank": "species", "children": [], "metrics": dict(m)})
    return p


def _val(p, name):
    return p._field_values[name].text() if name in getattr(p, "_field_values", {}) else None


class TestTierRows:
    def test_t1_guard_reason_is_a_visible_row(self):
        p = _panel(dict(C6, tier_guard_reason="median fragment 120 bp is modern-length"))
        assert "capped at T2" in _val(p, "Why") and "median fragment 120 bp" in _val(p, "Why")

    def test_unmet_line_reason_is_a_visible_row(self):
        m = dict(C6, authenticity_tier=3, tier_lines_detail=C6["tier_lines_detail"].replace("coverage=met", "coverage=unmet"))
        p = _panel(m)
        assert "Why" in p._field_labels and "Coverage" in _val(p, "Why")

    def test_tier_one_has_no_why_row(self):
        p = _panel(dict(C6, authenticity_tier=1))
        assert "Why" not in p._field_labels

    def test_user_t6_marker_with_computed_tier(self):
        m = dict(C6, authenticity_tier=6, authenticity_tier_user=True, authenticity_tier_computed=2, authenticity_badge="X",
                 tier_guard_reason="short")
        p = _panel(m)
        assert "tier 6 (user-set; computed T2)" in _val(p, "Evidence tier")
        assert _val(p, "Why").startswith("computed T2:")

    def test_plain_tier_text_has_no_user_marker(self):
        p = _panel(C6)
        assert "user-set" not in _val(p, "Evidence tier")


class TestSpokeStrip:
    def test_seven_values_match_the_chart(self):
        from qtpy.QtWidgets import QLabel
        ctx = make_context(has_negative_control=False)
        p = _panel(C6, ctx)
        panel = spoke_panel(dict(C6), ctx)
        for name, v in zip(SPOKE_NAMES, panel.values):
            lab = p._inner.findChild(QLabel, "spoke_val_" + name.replace(" ", "_"))
            assert lab is not None, name
            assert lab.text() == ("N/A" if is_na(v) else f"{v:.2f}")
        # no blank in the run -> Blank ctrl is N/A, shown as N/A
        assert p._inner.findChild(QLabel, "spoke_val_Blank_ctrl").text() == "N/A"

    def test_zone_colour_follows_the_chart_zone(self):
        from fillet.gui.taxon_detail_rows import spoke_strip, ZONE_HEX
        from fillet.authenticity_spokes import zone_for
        ctx = make_context(has_negative_control=False)
        panel = spoke_panel(dict(C6), ctx)
        for cell, v in zip(spoke_strip(C6, ctx), panel.values):
            if not is_na(v):
                assert cell["colour"] == ZONE_HEX[zone_for(v)]


class TestExtraRows:
    def test_rows_present_with_data(self):
        p = _panel(C6)
        for name in ("Mean identity (%)", "Median frag. (bp)", "Coverage Gini", "Stacking status", "Interior C→T (%)",
                     "Plausibility", "Mean entropy", "Hit uniqueness"):
            assert name in p._field_labels, name
        assert _val(p, "Mean identity (%)") == "98.50"
        assert _val(p, "Median frag. (bp)") == "48"
        assert _val(p, "Stacking status") == "stack warning"

    def test_absent_rows_are_hidden_not_blank(self):
        m = {k: v for k, v in C6.items() if k not in (
            "mean_pident", "median_frag_len", "coverage_gini", "stacking_status", "interior_ct_rate", "interior_ga_rate",
            "plausibility_category", "eco_checked", "mean_entropy", "mean_hit_uniqueness")}
        p = _panel(m)
        for name in ("Mean identity (%)", "Median frag. (bp)", "Coverage Gini", "Stacking status", "Interior C→T (%)",
                     "Plausibility", "Eco support", "Mean entropy"):
            assert name not in p._field_labels, name

    def test_eco_tri_state(self):
        assert _val(_panel(dict(C6, eco_support=True)), "Eco support") == "yes"
        assert _val(_panel(dict(C6, eco_support=False, eco_checked=True)), "Eco support").startswith("checked: no")
        assert _val(_panel(dict(C6, eco_support=False, eco_checked=False)), "Eco support").startswith("not checked")

    def test_blank_rate_ratio_only_with_a_blank_in_the_run(self):
        m = dict(C6, blank_rate_ratio=0.05, negative_weighted_reads=12.0, blank_fraction=0.04)
        assert "Blank rate ratio" not in _panel(m, make_context(has_negative_control=False))._field_labels
        p = _panel(m, make_context(has_negative_control=True))
        assert "Blank rate ratio" in p._field_labels and _val(p, "Blank rate ratio").startswith("0.05")
        assert "Blank fraction" in p._field_labels

    def test_groups_fold_and_remember(self):
        from qtpy.QtWidgets import QPushButton
        p = _panel(C6)
        btn = [b for b in p._inner.findChildren(QPushButton) if b.property("group_title") == "Reads and alignment"][0]
        assert btn.text().startswith("▼")
        btn.click()
        assert btn.text().startswith("▶") and "Reads and alignment" in p._collapsed_groups()
        p._settings.remove(type(p).COLLAPSE_KEY)


class TestTooltips:
    def test_weighted_and_hard_reads_tips_say_clade_sum_no_splitting(self):
        from fillet.gui.main_window import TaxonDetailPanel as T
        assert "split a read" not in T._FIELD_TIPS["Hard reads"] and "split a read" not in T._FIELD_TIPS["Weighted reads"]
        assert "never split" in T._FIELD_TIPS["Hard reads"] or "not split" in T._FIELD_TIPS["Hard reads"]
        assert "CLADE" in T._FIELD_TIPS["Weighted reads"] and "posterior" in T._FIELD_TIPS["Weighted reads"]

    def test_mean_posterior_tip(self):
        from fillet.gui.main_window import TaxonDetailPanel as T
        tip = T._FIELD_TIPS["Mean posterior"]
        for w in ("unweighted", "clade", "0.80", "0.90", "highest"):
            assert w in tip, w
        assert "equally between two taxa" not in tip

    def test_conflicted_tips_differ(self):
        from fillet.gui.main_window import TaxonDetailPanel as T
        a, b = T._FIELD_TIPS["Conflicted reads"], T._FIELD_TIPS["Conflicted fraction"]
        assert "CLADE" in a and "DIRECT" in b and "conflicted_cross_clade" in b

    def test_blank_fraction_tip_points_to_the_rate_ratio(self):
        from fillet.gui.main_window import TaxonDetailPanel as T
        assert "Blank rate ratio" in T._FIELD_TIPS["Blank fraction"] and "Blank rate ratio" in T._FIELD_TIPS
        p = _panel(C6)
        # Blank fraction is no longer under Coverage: its row sits in the folding "Blank control" section
        from qtpy.QtWidgets import QLabel
        lbl = p._field_values["Blank fraction"]
        vbox = p._inner.layout()
        idx = [i for i in range(vbox.count()) if vbox.itemAt(i).layout() is not None
               and vbox.itemAt(i).layout().indexOf(lbl) >= 0]
        assert len(idx) == 1
        head_item = vbox.itemAt(idx[0] - 1).widget()                           # the section header right above the grid
        texts = [head_item.text()] if isinstance(head_item, QLabel) else [h.text() for h in head_item.findChildren(QLabel)]
        assert "Blank control" in texts
        assert "Blank fraction" in p._field_labels

    def test_explainer_text_no_longer_says_split(self):
        from fillet.explainers import get as _get
        e = _get("details.reads")
        assert "split shared reads" not in e.tooltip and "fraction when it could belong" not in e.short


class TestZeroDirectConflictedFraction:
    ZERO = dict(C6, direct_hard_reads=0, direct_weighted_reads=0.0, direct_conflicted_fraction=1.0, hard_reads=5000, windows_capped=True)

    def test_panel_shows_dash(self):
        p = _panel(self.ZERO)
        assert _val(p, "Conflicted fraction") == "-"

    def test_panel_unchanged_for_nodes_with_direct_reads(self):
        p = _panel(dict(C6, direct_conflicted_fraction=0.6))
        assert _val(p, "Conflicted fraction") == "60.0%  [~]"

    def test_layout_node_and_badge_ignore_stale_fraction(self):
        from fillet.gui.tree_graphics import _LayoutNode
        from fillet.badges import node_badges
        node = {"taxid": "1", "name": "root", "rank": "no rank", "children": [], "metrics": dict(self.ZERO)}
        ln = _LayoutNode(node, 0)
        assert ln.direct_conflicted_fraction == 0.0
        assert not any(b.family == "caveat" for b in node_badges(ln))
