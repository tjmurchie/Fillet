"""badges.py: the node-badge data model (derivation rules, level of detail, counts, wording) and the shared glyph painter
(used by BOTH the tree strip and the Legend), plus the badge settings helpers. No emoji, no font dependency."""
from __future__ import annotations

import hashlib
from unittest.mock import MagicMock

import pytest

from fillet import badges as bd

qtpy = pytest.importorskip("qtpy")
from qtpy.QtGui import QImage, QPainter  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _node(**kw):
    base = dict(is_virtual_node=False, authenticity_tier=3, authenticity_badge="x", fos_support=False, eco_support=False,
                eco_implausibility_flag=False, organelle_gap_flag=False, eco_gate_weight=1.0,
                direct_conflicted_fraction=0.0, direct_reads=10, deconvolution_sensitivity=None, taxid="9")
    base.update(kw)
    return base


def _keys(node, mark=""):
    return [b.key for b in bd.node_badges(node, mark)]


# ---------------------------------------------------------------------------------------------- derivation rules
class TestDerivation:
    def test_tier_needs_badge_string_and_tier(self):
        assert _keys(_node()) == [("tier", 3)]
        assert _keys(_node(authenticity_badge="")) == []
        assert _keys(_node(authenticity_tier=None)) == []

    def test_legacy_tier_zero_is_the_flagged_tier_six(self):
        assert _keys(_node(authenticity_tier=0)) == [("tier", 6)]

    def test_virtual_nodes_carry_no_badges(self):
        assert _keys(_node(is_virtual_node=True, fos_support=True, direct_conflicted_fraction=0.9), "rejected") == []

    def test_review_marks_keep_their_four_state_strings(self):
        for st in ("reviewed", "uncertain", "rejected", "contaminant"):
            assert ("review", st) in _keys(_node(), st)
        assert not [k for k in _keys(_node(), "nonsense") if k[0] == "review"]
        assert not [k for k in _keys(_node(), "") if k[0] == "review"]

    def test_context_priority_flagged_then_fossil_then_regional(self):
        assert ("context", "regional") in _keys(_node(eco_support=True))
        assert ("context", "fossil") in _keys(_node(fos_support=True))
        assert ("context", "fossil") in _keys(_node(fos_support=True, eco_support=True))     # fossil covers both
        assert ("context", "flagged") in _keys(_node(eco_implausibility_flag=True))
        assert ("context", "flagged") in _keys(_node(organelle_gap_flag=True))

    def test_flagged_is_never_hidden_by_regional_or_fossil(self):
        # multi-sample aggregation: flagged in one sample, regional/fossil in another -> the warning wins
        for kw in (dict(eco_support=True), dict(fos_support=True), dict(eco_support=True, fos_support=True)):
            ctx = [k for k in _keys(_node(eco_implausibility_flag=True, **kw)) if k[0] == "context"]
            assert ctx == [("context", "flagged")], kw
            ctx = [k for k in _keys(_node(organelle_gap_flag=True, **kw)) if k[0] == "context"]
            assert ctx == [("context", "flagged")], kw

    def test_flagged_with_regional_detail_and_attention(self):
        b = [x for x in bd.node_badges(_node(eco_support=True, eco_implausibility_flag=True)) if x.family == "context"][0]
        assert b.attention and "regional list in another sample" in b.detail

    def test_only_one_context_badge_per_node(self):
        k = _keys(_node(fos_support=True, eco_support=True, eco_implausibility_flag=True))
        assert len([x for x in k if x[0] == "context"]) == 1

    def test_flagged_detail_mentions_severity_and_fossil(self):
        b = [x for x in bd.node_badges(_node(eco_implausibility_flag=True, eco_gate_weight=0.4, fos_support=True))
             if x.family == "context"][0]
        assert b.attention and "0.60" in b.detail and "fossil" in b.detail

    def test_conflicted_threshold_direct_reads_and_virtual(self):
        assert ("caveat", "conflicted") in _keys(_node(direct_conflicted_fraction=0.5))
        assert not [k for k in _keys(_node(direct_conflicted_fraction=0.49)) if k[0] == "caveat"]
        assert not [k for k in _keys(_node(direct_conflicted_fraction=0.9, direct_reads=0)) if k[0] == "caveat"]

    def test_deconvolved_and_both(self):
        assert ("caveat", "deconvolved") in _keys(_node(deconvolution_sensitivity="high"))
        assert ("caveat", "both") in _keys(_node(deconvolution_sensitivity="high", direct_conflicted_fraction=0.7))

    def test_strip_order_is_tier_review_context_caveat(self):
        k = _keys(_node(eco_support=True, direct_conflicted_fraction=0.8), "reviewed")
        assert [f for f, _s in k] == ["tier", "review", "context", "caveat"]

    def test_attention_flags(self):
        att = {b.key: b.attention for b in bd.node_badges(
            _node(eco_implausibility_flag=True, direct_conflicted_fraction=0.8), "rejected")}
        assert att[("review", "rejected")] and att[("context", "flagged")] and att[("caveat", "conflicted")]
        assert not att[("tier", 3)]
        assert not bd.node_badges(_node(eco_support=True), "reviewed")[1].attention

    def test_works_on_a_real_layout_node_with_cross_sample_fallbacks(self):
        from fillet.gui.tree_graphics import _LayoutNode
        ln = _LayoutNode({"taxid": "9", "name": "T", "rank": "species", "flags": [], "metrics": {
            "authenticity_tier": 2, "authenticity_badge": "x", "direct_hard_reads": 5, "hard_reads": 5,
            "by_sample": {"S1": {"eco_support": True}, "S2": {"direct_conflicted_fraction": 0.8}}}, "children": []},
            depth=0, parent=None)
        assert [b.key for b in bd.node_badges(ln)] == [("tier", 2), ("context", "regional"), ("caveat", "conflicted")]


# ---------------------------------------------------------------------------------------------- level of detail
class TestVisibleBadges:
    def _all(self):
        return bd.node_badges(_node(eco_support=True, direct_conflicted_fraction=0.8), "uncertain")

    def test_auto_overview_keeps_tier_and_attention_only(self):
        v = bd.visible_badges(self._all(), bd.FAMILIES, "auto", overview=True, focused=False)
        assert [b.key for b in v] == [("tier", 3), ("caveat", "conflicted")]

    def test_auto_zoomed_in_or_focused_shows_everything(self):
        assert len(bd.visible_badges(self._all(), bd.FAMILIES, "auto", overview=False, focused=False)) == 4
        assert len(bd.visible_badges(self._all(), bd.FAMILIES, "auto", overview=True, focused=True)) == 4

    def test_always_all_ignores_overview(self):
        assert len(bd.visible_badges(self._all(), bd.FAMILIES, "all", overview=True, focused=False)) == 4

    def test_warnings_only_ignores_focus_and_zoom(self):
        v = bd.visible_badges(self._all(), bd.FAMILIES, "warnings", overview=False, focused=True)
        assert [b.key for b in v] == [("tier", 3), ("caveat", "conflicted")]

    def test_hidden_shows_nothing(self):
        assert bd.visible_badges(self._all(), bd.FAMILIES, "hidden", overview=False, focused=True) == []

    def test_families_filter(self):
        v = bd.visible_badges(self._all(), {"review", "context"}, "all")
        assert [b.family for b in v] == ["review", "context"]

    def test_unknown_detail_mode_falls_back_to_auto(self):
        assert bd.clean_detail("bogus") == "auto" and bd.clean_detail(None) == "auto"

    def test_overview_threshold(self):
        assert bd.is_overview(0.6) and not bd.is_overview(1.0) and not bd.is_overview(bd.OVERVIEW_ZOOM)


# ---------------------------------------------------------------------------------------------- counts and wording
class TestCountsAndLegend:
    def test_count_states_counts_nodes_per_entry(self):
        nodes = [_node(taxid="1", eco_support=True), _node(taxid="2", eco_support=True, authenticity_tier=1),
                 _node(taxid="3", direct_conflicted_fraction=0.9)]
        c = bd.count_states(nodes, {"1": "rejected"})
        assert c[("tier", 3)] == 2 and c[("tier", 1)] == 1
        assert c[("context", "regional")] == 2 and c[("caveat", "conflicted")] == 1
        assert c[("review", "rejected")] == 1 and ("review", "reviewed") not in c

    def test_legend_covers_every_state_with_a_label(self):
        for fam in bd.FAMILIES:
            title, expl, entries = bd.LEGEND[fam]
            assert title and expl
            assert [s for s, _l in entries] == list(bd.STATES[fam])
            assert all(lab for _s, lab in entries)

    def test_wording_has_no_emoji_or_globe_or_leaf(self):
        for fam in bd.FAMILIES:
            title, expl, entries = bd.LEGEND[fam]
            for s in [title, expl] + [lab for _x, lab in entries]:
                assert all(ord(ch) < 0x2000 for ch in s), s
                assert "globe" not in s.lower() and "leaf" not in s.lower()


# ---------------------------------------------------------------------------------------------- settings helpers
class TestSettingsHelpers:
    def test_families_round_trip(self):
        assert bd.families_from_setting(bd.families_to_setting({"review", "tier"})) == frozenset({"tier", "review"})

    def test_defaults_when_missing_or_garbled(self):
        assert bd.families_from_setting(None) == frozenset(bd.FAMILIES)
        assert bd.families_from_setting("xx,yy") == frozenset(bd.FAMILIES)
        assert bd.families_from_setting("") == frozenset()            # explicitly none
        assert bd.families_from_setting(["tier", "caveat"]) == frozenset({"tier", "caveat"})   # QSettings lists

    def test_size_and_intensity_clamp(self):
        assert bd.clamp_size(1) == bd.SIZE_MIN and bd.clamp_size(99) == bd.SIZE_MAX
        assert bd.clamp_size("x") == bd.DEFAULT_SIZE == 12
        assert bd.clamp_intensity(0) == bd.INTENSITY_MIN and bd.clamp_intensity(500) == bd.INTENSITY_MAX
        assert bd.clamp_intensity(None) == bd.DEFAULT_INTENSITY

    def test_strip_width(self):
        assert bd.strip_width(0, 12) == 0.0
        assert bd.strip_width(1, 12) == 12.0
        assert bd.strip_width(3, 12) == 3 * 12 + 2 * bd.SLOT_GAP


# ---------------------------------------------------------------------------------------------- painter geometry
ALL = [(f, s) for f in bd.FAMILIES for s in bd.STATES[f]]


def _bytes(img):
    ptr = img.constBits()
    if hasattr(ptr, "setsize"):          # PyQt: sip.voidptr needs its size
        ptr.setsize(img.sizeInBytes())
    return bytes(ptr)


def _bbox_alpha(img):
    xs, ys = [], []
    for y in range(img.height()):
        for x in range(img.width()):
            if img.pixelColor(x, y).alpha() > 40:
                xs.append(x)
                ys.append(y)
    return (min(xs), min(ys), max(xs), max(ys)) if xs else None


class TestPainter:
    @pytest.mark.parametrize("size", [9, 12, 20])
    def test_every_glyph_paints_something_at_every_size(self, size):
        for fam, st in ALL:
            img = bd.badge_image(fam, st, size, 1.0)
            assert _bbox_alpha(img) is not None, (fam, st, size)

    def test_glyphs_are_all_pixel_distinct(self):
        digests = {}
        for fam, st in ALL:
            d = hashlib.sha1(_bytes(bd.badge_image(fam, st, 12, 2.0))).hexdigest()
            assert d not in digests, f"{(fam, st)} looks identical to {digests[d]}"
            digests[d] = (fam, st)

    @pytest.mark.parametrize("size", [9, 12, 20])
    def test_glyph_fits_its_cell(self, size):
        """bounding box of a drawn glyph stays inside size + halo (no glyph spills into the neighbouring slot)."""
        for fam, st in ALL:
            img = bd.badge_image(fam, st, size, 1.0)
            x0, y0, x1, y1 = _bbox_alpha(img)
            w, h = x1 - x0 + 1, y1 - y0 + 1
            assert w <= size * 1.2 + 3 and h <= size * 1.2 + 3, (fam, st, size, w, h)
            assert w >= size * 0.6 and h >= size * 0.6, (fam, st, size, w, h)

    def test_painter_never_draws_text(self):
        """No drawText at all (so no emoji and no font dependency)."""
        p = MagicMock()
        for fam, st in ALL:
            bd.paint_badge(p, fam, st, 10.0, 10.0, 12.0)
        assert p.drawText.call_count == 0 and p.drawStaticText.call_count == 0

    def test_badge_image_is_cached_and_dpr_aware(self):
        a = bd.badge_image("review", "reviewed", 14, 2.0)
        assert a is bd.badge_image("review", "reviewed", 14, 2.0)
        assert a.devicePixelRatio() == 2.0 and a.width() == int(round((14 + 4) * 2.0))

    def test_paint_strip_advances_by_size_plus_gap(self):
        img = QImage(200, 30, QImage.Format_ARGB32_Premultiplied)
        img.fill(0)
        p = QPainter(img)
        bl = bd.node_badges(_node(eco_support=True, direct_conflicted_fraction=0.8), "reviewed")
        w = bd.paint_strip(p, bl, 4.0, 15.0, 12.0)
        p.end()
        assert w == pytest.approx(bd.strip_width(len(bl), 12.0))

    def test_tier_glyph_delegates_to_tier_symbols(self):
        from fillet import tier_symbols as ts
        img = QImage(40, 40, QImage.Format_ARGB32_Premultiplied)
        img.fill(0)
        p = QPainter(img)
        bd.paint_badge(p, "tier", 1, 20, 20, 12.0)
        p.end()
        ref = QImage(40, 40, QImage.Format_ARGB32_Premultiplied)
        ref.fill(0)
        q = QPainter(ref)
        ts.paint_tier_symbol(q, 20, 20, 12.0 * 1.15, 1)
        q.end()
        assert _bytes(img) == _bytes(ref)

    def test_png_path_for_tooltips(self):
        import os
        pth = bd.badge_png_path("caveat", "both", 14)
        assert pth and os.path.exists(pth)
        assert "<img" in bd.html_img("caveat", "both", 14)


class TestSvg:
    def test_every_badge_has_an_svg(self):
        for fam, st in ALL:
            s = bd.svg_badge(fam, st, 14)
            assert s.startswith("<svg") and "</svg>" in s, (fam, st)
        assert len({bd.svg_badge(f, s, 14) for f, s in ALL}) == len(ALL)


class TestDocsDescribeTheRealBadges:
    """The badge docs must not mention badges that do not exist (the old 'green leaf'), emoji or a 'globe' icon."""

    def test_no_leaf_globe_or_emoji_badge_wording_in_docs_and_sources(self):
        import pathlib
        import re
        root = pathlib.Path(__file__).resolve().parent.parent
        files = [root / "README.md", root / "FILLET_MANUAL.md", root / "docs" / "GETTING_STARTED.md",
                 root / "docs" / "EXPLAINERS_GENERATED.md", root / "src/fillet/explainers_content_a.py",
                 root / "src/fillet/explainers_content_b.py", root / "src/fillet/badges.py",
                 root / "src/fillet/gui/tree_graphics.py"]
        files += list((root / "src/fillet/data/help").rglob("*.md")) + [root / "src/fillet/data/help/help_map.toml"]
        bad = []
        pat = re.compile(r"green leaf|leaf badge|red-globe|teal globe|red globe|purple bone|[\U0001F300-\U0001FAFF]")
        for f in files:
            if not f.exists():
                continue
            for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
                if f.name == "README.md" and "pronounced" in line:
                    continue          # the maple-leaf emoji in the name pronunciation is not a badge
                if pat.search(line):
                    bad.append(f"{f.name}:{i}: {line.strip()[:90]}")
        assert not bad, bad
