"""Tests for fillet.gui.spider_widget -- data-binding correctness for the
spider chart's Reads spoke (metrics_to_values()) and the taxon-authenticity-
tier colour palette (_TIER_PALETTE).

The Reads spoke must not fall back through direct_weighted_reads ->
direct_hard_reads -> hard_reads. "hard_reads" is cumulative_hard_reads
(relic_lca.py rolls this up to include every descendant's reads too), not a
schema-compatible direct-reads fallback. An LCA-collapsed ancestor node with
zero reads assigned directly to it (direct_hard_reads == 0) would show a
maxed-out Reads spoke driven entirely by descendant reads it has no direct
evidence for.
"""
from __future__ import annotations

import math

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402

from fillet.gui.spider_widget import metrics_to_values


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


READS_INDEX = 3  # [v_dmg, v_coverage, v_post, v_reads, v_blank, v_comp, v_identity]
COVERAGE_INDEX = 1


class TestReadsSpokeNoCumulativeFallback:
    def test_passthrough_node_with_zero_direct_reads_shows_near_zero_spoke(self):
        """A genus/family-level LCA-collapsed node whose reads all resolved
        to child species (direct_hard_reads == 0) must NOT show a
        maxed-out Reads spoke just because its cumulative rollup is huge."""
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 0,
            "hard_reads": 50000,  # cumulative -- rolled up from descendants
            "by_sample": {},
        }
        values = metrics_to_values(metrics)
        import math
        assert math.isnan(values[READS_INDEX])   # N/A (fix round 1), still never maxed out

    def test_real_direct_reads_still_produce_a_nonzero_spoke(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 500,
            "hard_reads": 50000,
            "by_sample": {},
        }
        values = metrics_to_values(metrics)
        assert values[READS_INDEX] > 0.5  # 500 direct reads is well into the green zone


class TestTierPaletteMatchesCanonicalSemantics:
    """_TIER_PALETTE's colour for a taxon's authenticity_tier (0=rejected/
    flagged .. 5=present only/minimal evidence, per relic_lca.py's own
    ReadAssignment.authenticity_tier docstring) must agree with the SAME
    tier's colour everywhere else in the GUI (tree_graphics.py's
    _AUTH_TIER_COLORS, auth_panel.py's _TIER_COLORS) -- otherwise a flagged
    taxon renders as a neutral/grey spider chart (looking fine) while a
    merely-thin-evidence taxon renders in alarm red, exactly backwards from
    what the colour is supposed to communicate. This is the same class of
    tier-0/tier-5 colour inversion already found and fixed in
    tree_graphics.py's own inline spider-glyph dict."""

    def test_tier_0_is_red_not_grey(self):
        from fillet.gui.spider_widget import _TIER_PALETTE

        assert _TIER_PALETTE[0].name().lower() == "#d62728", (
            "tier 0 (rejected/flagged) must be red (the tier-symbol X red), matching "
            "tree_graphics.py's _AUTH_TIER_COLORS[0]"
        )

    def test_tier_5_is_grey_not_red(self):
        from fillet.gui.spider_widget import _TIER_PALETTE

        assert _TIER_PALETTE[5].name().lower() == "#8c8c8c", (
            "tier 5 (present only, minimal evidence) must be the grey of the tier-symbol palette, "
            "matching tree_graphics.py's _AUTH_TIER_COLORS[5]"
        )

    def test_matches_tree_graphics_auth_tier_colors_for_every_tier(self):
        from fillet.gui.spider_widget import _TIER_PALETTE
        from fillet.gui.tree_graphics import _AUTH_TIER_COLORS

        for tier in range(6):
            assert _TIER_PALETTE[tier].name() == _AUTH_TIER_COLORS[tier].name(), (
                f"tier {tier}: spider_widget._TIER_PALETTE "
                f"({_TIER_PALETTE[tier].name()}) disagrees with "
                f"tree_graphics._AUTH_TIER_COLORS ({_AUTH_TIER_COLORS[tier].name()})"
            )


class TestMultiSelectionPaintColourNotFalseTier0:
    """2026-10 audit finding: `_paint()`'s data-polygon fill used
    `tier = self._tier or 0`. `set_nodes()` sets `self._tier = None` for a
    multi-taxon selection (there's no single tier to show), but `None or 0`
    coerces that to the literal int 0 -- a REAL _TIER_PALETTE key (tier 0 =
    rejected/flagged, red), not a miss that falls through to _DEFAULT_FILL.
    So selecting 2+ taxa with a genuinely good authenticity tier painted the
    spider chart in tier-0 alarm red regardless of their real tier, while the
    single-selection tier badge a few lines below (which never had this `or 0`
    coercion) rendered correctly. Verified by spying on _TIER_PALETTE.get to
    see what key _paint() actually looks up, not just reading the source."""

    def test_multi_selection_paint_looks_up_none_not_zero(self, monkeypatch):
        from qtpy.QtGui import QPixmap, QPainter
        import fillet.gui.spider_widget as sw_mod

        w = sw_mod.SpiderGraphWidget()
        m1 = {"authenticity_tier": 2, "evidence_reads": 50}
        m2 = {"authenticity_tier": 3, "evidence_reads": 80}
        w.set_nodes([m1, m2])
        assert w._tier is None  # precondition: this is the multi-selection path

        calls = []

        class _SpyDict(dict):
            def get(self, key, default=None):
                calls.append(key)
                return super().get(key, default)

        monkeypatch.setattr(sw_mod, "_TIER_PALETTE", _SpyDict(sw_mod._TIER_PALETTE))

        pix = QPixmap(200, 200)
        p = QPainter(pix)
        w._paint(p, pix.rect())
        p.end()

        assert None in calls, (
            f"expected the data-polygon fill lookup to query None (falling "
            f"through to _DEFAULT_FILL) for a multi-selection, but it queried "
            f"{calls} -- 0 would mean it's still painting tier-0 red"
        )
        assert 0 not in calls, (
            "must not query the real tier-0 (rejected/red) palette entry "
            "during a multi-selection, where there is no single real tier"
        )


class TestSetNodeTierFallbackIsWorstWins:
    """set_node()'s by_sample tier fallback takes the WORST sample's tier
    (tier 0 = flagged/rejected counts as the worst), matching the payload
    rollup, so one clean sample cannot hide a flagged one."""

    def test_flagged_tier_from_another_sample_wins(self):
        import fillet.gui.spider_widget as sw_mod

        w = sw_mod.SpiderGraphWidget()
        w.set_node({
            "by_sample": {
                "S1": {"authenticity_tier": 1},
                "S2": {"authenticity_tier": 0},
            },
        })
        assert w._tier == 0

    def test_weakest_real_tier_wins(self):
        import fillet.gui.spider_widget as sw_mod

        w = sw_mod.SpiderGraphWidget()
        w.set_node({"by_sample": {"S1": {"authenticity_tier": 1}, "S2": {"authenticity_tier": 3}}})
        assert w._tier == 3

    def test_falls_back_to_tier_zero_only_when_it_is_the_only_value(self):
        import fillet.gui.spider_widget as sw_mod

        w = sw_mod.SpiderGraphWidget()
        w.set_node({
            "by_sample": {
                "S1": {"authenticity_tier": 0},
                "S2": {"authenticity_tier": 0},
            },
        })
        assert w._tier == 0


class TestCoverageNaNRendersAsNeutralNotWorst:
    """Round-2 fix (2026-09-24): Cluster 2d's Coverage-NaN sentinel
    (metrics_to_values returning float("nan") for a coordinate-free row's
    Coverage spoke, instead of the old misleading 0.5) was never matched by a
    rendering-side fix. Before this fix, `_zone_name(nan)` fell through to
    "red" (every real comparison against NaN is False) and
    `max(0.025, nan) == 0.025` pinned the polygon vertex to the near-zero
    floor -- so every ancestor-only node in a real file (33-90% of rows, per
    the round-2 real-data census) rendered its Coverage spoke as a red
    MINIMUM wedge, the opposite of "unmeasurable". This class confirms the
    fix: NaN gets a distinct neutral colour/radius, not the worst-zone one."""

    def test_zone_fill_for_nan_is_neutral_not_red(self):
        from fillet.gui.spider_widget import _zone_fill, _C_NA, _ZONE_SOLID

        c = _zone_fill(float("nan"))
        na = QColor(_C_NA)
        na.setAlpha(52)
        assert c.name() == na.name() and c.alpha() == na.alpha()
        assert c.name() != _ZONE_SOLID["red"].name(), (
            "a NaN (unmeasurable) spoke must not render in the same colour "
            "as a genuinely bad (red-zone) real value"
        )

    def test_zone_solid_for_nan_is_neutral_not_red(self):
        from fillet.gui.spider_widget import _zone_solid, _C_NA, _ZONE_SOLID

        assert _zone_solid(float("nan")).name() == _C_NA.name()
        assert _zone_solid(float("nan")).name() != _ZONE_SOLID["red"].name()

    def test_zone_fill_and_solid_unaffected_for_real_values(self):
        """The fix must not change rendering for any REAL (non-NaN) spoke
        value -- only the NaN sentinel path is new."""
        from fillet.gui.spider_widget import _zone_fill, _zone_solid, _ZONE_SOLID

        for v in (0.0, 0.1, 0.5, 0.85, 1.0):
            expected_solid = _ZONE_SOLID[
                "green" if v >= 0.8 else "yellow_green" if v >= 0.6
                else "yellow" if v >= 0.4 else "orange" if v >= 0.2 else "red"
            ]
            assert _zone_solid(v).name() == expected_solid.name()
            fc = _zone_fill(v)
            assert fc.name() == expected_solid.name() and fc.alpha() == 52

    def test_spoke_radius_frac_for_nan_is_fixed_neutral_not_the_floor(self):
        from fillet.gui.spider_widget import _spoke_radius_frac, _NA_RADIUS_FRAC

        assert _spoke_radius_frac(float("nan")) == _NA_RADIUS_FRAC
        # Distinct from the near-zero floor a raw max(0.025, nan) would give.
        assert _NA_RADIUS_FRAC != 0.025

    def test_spoke_radius_frac_unaffected_for_real_values(self):
        from fillet.gui.spider_widget import _spoke_radius_frac

        assert _spoke_radius_frac(0.0) == 0.025          # floor still applies
        assert _spoke_radius_frac(0.7) == 0.7             # real value passes through
        assert _spoke_radius_frac(1.0) == 1.0

    def test_tree_graphics_mini_spider_uses_same_na_radius_not_the_floor(self):
        """tree_graphics.py's own mini spider-glyph radius mapping must agree
        with spider_widget.py's on what "N/A" looks like (imports the SAME
        constant/helper rather than re-deriving its own)."""
        from fillet.gui.tree_graphics import _SPIDER_NA_RADIUS_FRAC, _spider_is_na
        from fillet.gui.spider_widget import _NA_RADIUS_FRAC, _is_na

        assert _SPIDER_NA_RADIUS_FRAC == _NA_RADIUS_FRAC
        assert _spider_is_na is _is_na


class TestSetNodesNaNAwareAveraging:
    """Round-2 fix: SpiderGraphWidget.set_nodes()'s per-spoke average
    (sum(...)/n) is not NaN-aware in ordinary float arithmetic
    (nan + x == nan for any x) -- a multi-taxon selection containing even ONE
    coordinate-free row used to blank the Coverage spoke for the ENTIRE
    averaged group, hiding every other selected row's real Coverage value."""

    def test_one_na_row_no_longer_poisons_the_group_average(self):
        from fillet.gui.spider_widget import SpiderGraphWidget

        w = SpiderGraphWidget()
        # Two rows with real, measurable coverage-relevant fields, one
        # coordinate-free row (evidence_reads == 0 -> Coverage spoke NaN).
        m_good_a = {
            "evidence_reads": 100, "best_reference_breadth": 0.8,
            "mean_windows_per_ref": 8.0, "coverage_gini": 0.1, "stack_concentration": 0.05,
        }
        m_good_b = {
            "evidence_reads": 100, "best_reference_breadth": 0.6,
            "mean_windows_per_ref": 6.0, "coverage_gini": 0.2, "stack_concentration": 0.1,
        }
        m_na = {"evidence_reads": 0}
        w.set_nodes([m_good_a, m_good_b, m_na])
        assert w._values is not None
        assert not math.isnan(w._values[COVERAGE_INDEX]), (
            "the group average must still show a real Coverage value from "
            "the 2 measurable rows, not NaN poisoned by the 1 N/A row"
        )
        # Sanity: matches the mean of ONLY the two measurable rows' Coverage
        # spoke values (the NA row is excluded from the average, not zeroed).
        v_a = metrics_to_values(m_good_a)[COVERAGE_INDEX]
        v_b = metrics_to_values(m_good_b)[COVERAGE_INDEX]
        assert w._values[COVERAGE_INDEX] == pytest.approx((v_a + v_b) / 2.0)

    def test_all_na_rows_average_to_na_not_a_fabricated_number(self):
        from fillet.gui.spider_widget import SpiderGraphWidget

        w = SpiderGraphWidget()
        w.set_nodes([{"evidence_reads": 0}, {"evidence_reads": 0}])
        assert math.isnan(w._values[COVERAGE_INDEX]), (
            "if EVERY node in the selection is N/A for a spoke, the group "
            "average must legitimately report N/A too, not a fabricated 0"
        )

    def test_other_spokes_unaffected_by_one_na_row(self):
        """Only the spoke that's actually NaN for a given row should be
        excluded from that row's contribution -- other spokes for the same
        row must still be averaged in normally."""
        from fillet.gui.spider_widget import SpiderGraphWidget

        w = SpiderGraphWidget()
        m_a = {"evidence_reads": 0, "direct_hard_reads": 500, "direct_weighted_reads": 500.0}
        m_b = {"evidence_reads": 0, "direct_hard_reads": 500, "direct_weighted_reads": 500.0}
        w.set_nodes([m_a, m_b])
        # Both rows are coordinate-free (Coverage NaN for both -> group NaN,
        # confirmed above by the all-NaN test), but the Reads spoke has real
        # data in both and must average normally, unaffected by Coverage's NaN.
        assert w._values[READS_INDEX] == pytest.approx(metrics_to_values(m_a)[READS_INDEX])
