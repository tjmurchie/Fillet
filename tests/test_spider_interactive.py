"""W3 (2026-11-25): interactive spider chart (hover highlight / tooltips / click popups), the shared
popup content in authenticity_spokes, and the evidence-tier wording (wording only; no tier maths)."""
from __future__ import annotations

import math

import pytest

from fillet.authenticity_spokes import (
    SPOKE_NAMES, SPOKE_DOCS, SpokeContext, make_context, spoke_panel, spoke_popup_content, spoke_hover_text,
    evidence_lines, tier_mismatch_hint, robustness_terms, identity_penalty_factor, c_score, _split_doc,
    PopupContent, BLANK_CALIBRATION_NOTE,
)

KEYS = list(SPOKE_NAMES) + ["C", "A", "eco", "tier"]
SECTIONS = ["Technical details: What it measures", "Technical details: This taxon",
            "Technical details: Why the score is what it is", "Technical details: How to interpret it"]   # W13: expert block
PLAIN_SECTIONS = ["In short", "What is this?", "How is it measured here?"]


def base(**kw):
    m = dict(rank="species", terminus_ct_5p=0.20, terminus_ga_3p=0.18, terminus_ct_n=400, terminus_ga_n=380,
             interior_ct_rate=0.01, interior_ga_rate=0.01, hard_reads=800, weighted_reads=800.0,
             cumulative_hard_reads=800, cumulative_weighted_reads=800.0, direct_hard_reads=700,
             direct_weighted_reads=700.0, mean_posterior=0.97, best_reference_breadth=0.2, evidence_reads=700,
             mean_pident=99.0, mean_aligned_len=45, mean_qcov=0.95, mean_entropy=0.5, mean_damage_score=0.06,
             n_support_lines=4, authenticity_tier=1, blank_fraction=0.0)
    m.update(kw)
    return m


def blank_case(b, ratio, reads=5000):
    m = base(hard_reads=reads, weighted_reads=float(reads), cumulative_hard_reads=reads,
             cumulative_weighted_reads=float(reads), direct_hard_reads=reads, blank_rate_ratio=ratio,
             negative_weighted_reads=float(b), terminus_ct_5p=0.4, terminus_ga_3p=0.4, terminus_ct_n=2000,
             terminus_ga_n=2000)
    return m, make_context(has_negative_control=True)


# ── popup content == spoke_panel numbers ─────────────────────────────────────

class TestPopupNumbersEqualPanel:
    @pytest.mark.parametrize("b,ratio", [(3, 3.0), (10, 3.0), (20, 3.0), (200, 30.0), (200, 0.2), (3, 0.05)])
    def test_readme_blank_rows(self, b, ratio):
        m, ctx = blank_case(b, ratio)
        p = spoke_panel(m, ctx)
        for k in SPOKE_NAMES:
            c = spoke_popup_content(p, m, ctx, k)
            v = p.values[SPOKE_NAMES.index(k)]
            assert (math.isnan(c.value) and math.isnan(v)) or c.value == v
            assert f"{v:.2f}" in c.headline
        assert spoke_popup_content(p, m, ctx, "C").value == p.ca.C
        assert spoke_popup_content(p, m, ctx, "A").value == p.ca.A
        assert f"{p.ca.A:.2f}" in spoke_popup_content(p, m, ctx, "A").headline

    def test_blank_veto_text_matches_cap(self):
        m, ctx = blank_case(20, 3.0)
        p = spoke_panel(m, ctx)
        assert p.ca.capped
        txt = spoke_popup_content(p, m, ctx, "Blank ctrl").text()
        assert "CAPPED" in txt and f"{p.ca.A:.2f}" in txt
        a_txt = spoke_popup_content(p, m, ctx, "A").text()
        assert "Blank veto" in a_txt

    @pytest.mark.parametrize("key", KEYS)
    def test_four_sections_every_key(self, key):
        m = base(blank_rate_ratio=0.5, negative_weighted_reads=12.0)
        ctx = make_context(has_negative_control=True)
        c = spoke_popup_content(spoke_panel(m, ctx), m, ctx, key)
        titles = [t for t, _ in c.sections]
        assert titles[:3] == PLAIN_SECTIONS
        assert all(t in titles for t in SECTIONS)
        for t in SECTIONS:
            assert c.section(t), (key, t)
        assert c.title and c.headline and c.one_line

    def test_robustness_and_identity_parts_equal_panel(self):
        m = base(mean_entropy=0.9, mean_hit_uniqueness=0.8)
        ctx = SpokeContext()
        p = spoke_panel(m, ctx)
        assert robustness_terms(m)["value"] == pytest.approx(p.values[5])
        assert identity_penalty_factor(p.values, m) is not None
        # the factor equals what c_score applies
        d = dict(zip(SPOKE_NAMES, p.values))
        with_id = c_score(p.values, m)
        no_id = c_score(p.values, None)
        assert with_id == pytest.approx(no_id * identity_penalty_factor(p.values, m))
        _ = d

    def test_identity_no_penalty_above_species(self):
        m = base(rank="genus")
        p = spoke_panel(m, SpokeContext())
        assert identity_penalty_factor(p.values, m) is None
        assert "NO penalty" in spoke_popup_content(p, m, SpokeContext(), "Identity").text()

    def test_split_doc_roundtrip(self):
        for k, doc in SPOKE_DOCS.items():
            head, rest = _split_doc(doc)
            assert (head + (" " + rest if rest else "")) == doc, k

    def test_damage_inputs_in_popup(self):
        m = base()
        p = spoke_panel(m, SpokeContext())
        t = spoke_popup_content(p, m, SpokeContext(), "Damage").text()
        for s in ("C->T", "G->A", "95% lower bound", "observations", "supported", "Library damage"):
            assert s in t


# ── states: scored / N/A / not scored / legacy / blank ──────────────────────

class TestPopupStates:
    def test_na_blank_no_blank_in_run(self):
        m = base()
        ctx = make_context(has_negative_control=False)
        p = spoke_panel(m, ctx)
        c = spoke_popup_content(p, m, ctx, "Blank ctrl")
        assert c.state == "na" and "N/A" in c.headline and math.isnan(c.value)
        assert "no blank" in c.text().lower()
        hv = spoke_hover_text(p, m, "Blank ctrl")
        assert "N/A" in hv and "no blank" in hv

    def test_blank_present_scored(self):
        m, ctx = blank_case(10, 0.05)
        p = spoke_panel(m, ctx)
        c = spoke_popup_content(p, m, ctx, "Blank ctrl")
        assert c.state == "scored" and "r_lo" in c.text() and "evidence weight" in c.text()

    def test_damage_na_full_udg(self):
        m = base()
        ctx = make_context(udg_treatment="full")
        p = spoke_panel(m, ctx)
        c = spoke_popup_content(p, m, ctx, "Damage")
        assert c.state == "na" and "full UDG" in c.text()

    def test_damage_not_scored_no_reference(self):
        m = base(terminus_ct_5p=0.01, terminus_ga_3p=0.01)
        ctx = make_context()
        ctx.library_reference_excess = 0.0
        ctx.library_damaged = False
        ctx.library_excess = 0.0
        p = spoke_panel(m, ctx)
        assert p.ca.damage_state == "no_reference"
        c = spoke_popup_content(p, m, ctx, "Damage")
        assert c.state == "not_scored" and c.state_text == "not judged"
        assert "not judged" in spoke_hover_text(p, m, "Damage")

    def test_damage_against_below_library(self):
        m = base(terminus_ct_5p=0.012, terminus_ga_3p=0.012, terminus_ct_n=3000, terminus_ga_n=3000)
        ctx = make_context()
        ctx.library_reference_excess = 0.15
        ctx.library_damaged = True
        p = spoke_panel(m, ctx)
        if p.ca.damage_state == "below_library":
            c = spoke_popup_content(p, m, ctx, "Damage")
            assert c.state_text == "against"

    def test_legacy_file_marks_approximation(self):
        m = base()
        for k in ("terminus_ct_n", "terminus_ga_n", "interior_ct_rate", "interior_ga_rate"):
            m.pop(k)
        p = spoke_panel(m, SpokeContext())
        assert p.approximate
        c = spoke_popup_content(p, m, SpokeContext(), "Damage")
        assert c.approximate and "approximate" in c.text()
        assert "~" in p.labels[0]

    def test_c_partial_no_coverage(self):
        m = base(evidence_reads=0)
        p = spoke_panel(m, SpokeContext())
        assert p.ca.c_partial
        c = spoke_popup_content(p, m, SpokeContext(), "C")
        assert "partial" in c.state_text and "PARTIAL" in c.text()

    def test_a_dash_when_nothing_judged(self):
        m = base(terminus_ct_n=0, terminus_ga_n=0, evidence_reads=700)
        ctx = make_context(has_negative_control=False, udg_treatment="full")
        p = spoke_panel(m, ctx)
        assert math.isnan(p.ca.A)
        c = spoke_popup_content(p, m, ctx, "A")
        assert c.state == "na" and "dash" in c.text()

    def test_merged_multisample_uses_pooled_note(self):
        s1, s2 = base(), base(hard_reads=500)
        m = dict(s1, by_sample={"S1": s1, "S2": s2})
        p = spoke_panel(m, SpokeContext())
        t = spoke_popup_content(p, m, SpokeContext(), "Damage").text()
        assert "pooled over 2 samples" in t

    def test_eco_states_explained(self):
        m = base()
        ctx = SpokeContext()
        ctx.regional_provided = True
        p = spoke_panel(dict(m, eco_checked=False), ctx)
        t = spoke_popup_content(p, dict(m, eco_checked=False), ctx, "eco").text()
        assert "not checked" in t and "no record" in t
        for cat in ("native", "nearby", "broad", "fossil"):
            assert cat in t


class TestNoCrash:
    @pytest.mark.parametrize("key", KEYS)
    def test_missing_metrics(self, key):
        c = spoke_popup_content(None, None, None, key)
        assert isinstance(c, PopupContent) and c.sections
        c2 = spoke_popup_content(spoke_panel({}, None), {}, None, key)
        assert isinstance(c2, PopupContent) and c2.sections
        assert isinstance(spoke_hover_text(None, None, key), str)
        assert isinstance(spoke_hover_text(spoke_panel({}, None), {}, key), str)

    def test_averaged_selection_no_panel(self):
        c = spoke_popup_content(None, None, None, "Coverage", value=0.5)
        assert "avg 0.50" in c.headline and c.banded


# ── evidence-tier content ────────────────────────────────────────────────────

class TestTierContent:
    def test_lines_list_and_count(self):
        m = base()
        ctx = make_context(has_negative_control=True)
        lines = evidence_lines(m, ctx)
        assert len(lines) == 7
        assert [met for _l, met, _d in lines][:4] == [True, True, True, True]
        t = spoke_popup_content(spoke_panel(m, ctx), m, ctx, "tier").text()
        assert "4/7" in t and "Damage proxy" in t and "NOT an authenticity verdict" in t

    def test_blank_line_not_assessable_without_blank(self):
        lines = evidence_lines(base(), make_context(has_negative_control=False))
        assert lines[3][1] is None and "no blank" in lines[3][2]

    def test_hint_when_tier_good_but_a_na_or_c_low(self):
        m = base(terminus_ct_n=0, terminus_ga_n=0)
        ctx = make_context(has_negative_control=False, udg_treatment="full")
        p = spoke_panel(m, ctx)
        assert math.isnan(p.ca.A)
        assert "A is not assessed" in tier_mismatch_hint(1, p)
        assert tier_mismatch_hint(3, p) == "" and tier_mismatch_hint(0, p) == ""
        assert "Hint" in spoke_hover_text(p, dict(m, authenticity_tier=2), "tier", ctx=ctx)

    def test_no_hint_when_c_and_a_fine(self):
        m, ctx = blank_case(1, 0.01)
        p = spoke_panel(m, ctx)
        if not math.isnan(p.ca.A) and p.ca.C >= 0.5:
            assert tier_mismatch_hint(1, p) == ""


# ── widget: hit testing / hover / click / Esc ───────────────────────────────

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import QPointF, QPoint, QSize, Qt, QEvent  # noqa: E402
from qtpy.QtGui import QMouseEvent  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def make_widget(m=None, ctx=None):
    from fillet.gui.spider_widget import SpiderGraphWidget
    w = SpiderGraphWidget()
    w.setMinimumHeight(0)
    w.setMaximumHeight(16777215)
    w.resize(QSize(340, 240))
    m = m if m is not None else base(blank_rate_ratio=0.5, negative_weighted_reads=12.0)
    ctx = ctx if ctx is not None else make_context(has_negative_control=True)
    w.set_node(m, "taxon", ctx)
    return w


def _move(w, x, y):
    ev = QMouseEvent(QEvent.MouseMove, QPointF(x, y), Qt.NoButton, Qt.NoButton, Qt.NoModifier)
    w.mouseMoveEvent(ev)


class TestHitTesting:
    def test_each_wedge_and_label_zone(self):
        from fillet.gui.spider_widget import _spoke_xy, _SPOKE_NAMES
        w = make_widget()
        cx, cy, R = w._geometry(w.width(), w.height())
        for i, n in enumerate(_SPOKE_NAMES):
            for frac in (0.35, 0.7, 0.95):
                x, y = _spoke_xy(cx, cy, frac * R, i)
                assert w.hit_test(QPointF(x, y)) == n, (n, frac)
            # on the spoke's label
            x, y = _spoke_xy(cx, cy, R + 24, i)
            assert w.hit_test(QPointF(x, y)) == n

    def test_ring_arc_maps_to_group(self):
        from fillet.gui.spider_widget import _spoke_xy, _SPOKE_NAMES, _SPOKE_GROUP, _RING_GAP, _RING_W
        w = make_widget()
        cx, cy, R = w._geometry(w.width(), w.height())
        for i, n in enumerate(_SPOKE_NAMES):
            x, y = _spoke_xy(cx, cy, R + _RING_GAP + _RING_W / 2, i)
            assert w.hit_test(QPointF(x, y)) == _SPOKE_GROUP[n]

    def test_header_zones_and_tier_chip_upper_right(self):
        w = make_widget()
        hl = w._header_layout(float(w.width()))
        assert w.hit_test(hl["rect_c"].center()) == "C"
        assert w.hit_test(hl["rect_a"].center()) == "A"
        assert hl["eco"] is not None
        assert w.hit_test(hl["eco"][2].center()) == "eco"
        chip = w._tier_chip_rect(float(w.width()))
        assert chip is not None
        assert w.hit_test(chip.center()) == "tier"
        assert w.hit_test(QPointF(*w._geometry(w.width(), w.height())[:2])) != "tier"   # the centre is spokes only
        assert w.hit_test(QPointF(w.width() - 2, w.height() - 2)) is None
        cx = w.width() / 2.0
        assert w.hit_test(QPointF(cx, 2)) is None or w.hit_test(QPointF(cx, 2)) in ("C", "A", "eco")

    def test_empty_widget_has_no_hits(self):
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.resize(300, 200)
        assert w.hit_test(QPointF(150, 100)) is None
        assert w.open_popup("Damage") is None

    def test_multi_selection_has_no_tier_or_eco_zone(self):
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.setMinimumHeight(0)
        w.setMaximumHeight(16777215)
        w.resize(340, 240)
        w.set_nodes([base(), base(hard_reads=300)], SpokeContext())
        cx, cy, R = w._geometry(340, 240)
        assert w.hit_test(QPointF(cx, cy)) is None or w.hit_test(QPointF(cx, cy)) in SPOKE_NAMES
        assert w.hit_test(QPointF(cx + 8, cy + 1)) in SPOKE_NAMES      # no centre "tier" zone for an average
        pu = w.open_popup("Damage")
        assert pu is not None and "avg" in pu.content.headline
        pu.close()


class TestHoverAndClick:
    def test_hover_sets_highlight_cursor_and_clears(self):
        from fillet.gui.spider_widget import _spoke_xy
        w = make_widget()
        cx, cy, R = w._geometry(w.width(), w.height())
        x, y = _spoke_xy(cx, cy, 0.6 * R, 1)
        _move(w, x, y)
        assert w._hover == "Coverage" and w._hover_spokes() == {"Coverage"}
        assert w.cursor().shape() == Qt.PointingHandCursor
        img = w.grab()                      # painting with a hover active must not raise
        assert not img.isNull()
        w.leaveEvent(QEvent(QEvent.Leave))
        assert w._hover is None and w.cursor().shape() != Qt.PointingHandCursor

    def test_group_hover_highlights_group(self):
        w = make_widget()
        hl = w._header_layout(float(w.width()))
        c = hl["rect_c"].center()
        _move(w, c.x(), c.y())
        assert w._hover == "C" and w._hover_spokes() == {"Coverage", "Reads", "Posterior", "Robustness", "Identity"}
        a = hl["rect_a"].center()
        _move(w, a.x(), a.y())
        assert w._hover_spokes() == {"Damage", "Blank ctrl"}
        for k in ("eco", "tier"):
            w._set_hover(k)
            assert w._hover_spokes() == set()
            assert not w.grab().isNull()

    def test_tooltips_match_popup_numbers(self):
        w = make_widget()
        for k in KEYS:
            tt = w.hover_tooltip(k)
            assert tt and ("Click" in tt)
        v = w._panel.values[0]
        assert f"{v:.2f}" in w.hover_tooltip("Damage")

    def test_click_opens_popup_and_esc_closes(self):
        from fillet.gui.spider_widget import _spoke_xy
        w = make_widget()
        w.show()
        cx, cy, R = w._geometry(w.width(), w.height())
        x, y = _spoke_xy(cx, cy, 0.6 * R, 0)
        QTest.mouseClick(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(x), int(y)))
        pu = w._popup
        assert pu is not None and pu.isVisible() and pu.content.key == "Damage"
        QTest.keyClick(pu, Qt.Key_Escape)
        assert not pu.isVisible()
        w.hide()

    @pytest.mark.parametrize("key", KEYS)
    def test_popup_for_every_key_and_sizing(self, key):
        w = make_widget()
        pu = w.open_popup(key)
        assert pu is not None and pu.isVisible()
        assert pu.height() <= 820 and 460 <= pu.width() <= 860
        assert pu.grab().width() > 0
        from fillet.gui.spoke_popup import content_html
        html = content_html(pu.content)
        for t in [x[len("Technical details: "):] for x in SECTIONS] + PLAIN_SECTIONS:
            assert t in html
        pu.close()

    def test_popup_refreshes_on_new_node_and_hides_on_clear(self):
        w = make_widget()
        pu = w.open_popup("Reads")
        assert "800" in pu.content.value_text
        w.set_node(base(cumulative_weighted_reads=4000.0, cumulative_hard_reads=4000, direct_weighted_reads=3900.0), "t2",
                   make_context())
        assert pu.isVisible() and "4.0k" in pu.content.value_text
        w.clear()
        assert not pu.isVisible()

    def test_missing_metrics_node_clickable(self):
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.setMinimumHeight(0)
        w.setMaximumHeight(16777215)
        w.resize(340, 240)
        w.set_node({}, "empty", None)
        for k in KEYS:
            pu = w.open_popup(k)
            assert pu is not None
            pu.close()

    def test_tier_badge_label_n_of_7_painted_without_error(self):
        w = make_widget(base(n_support_lines=3, authenticity_tier=2))
        assert not w.grab().isNull()


# ── evidence-tier wording (wording only) ─────────────────────────────────────

class TestTierWording:
    def test_tree_tier_labels(self):
        from fillet.gui.tree_graphics import TaxonGraphicsTree
        labels = TaxonGraphicsTree._TIER_LABELS
        assert set(labels) == {0, 1, 2, 3, 4, 5, 6}   # W24: 6 = flagged (c6), 0 = flagged (older files)
        for t, s in labels.items():
            low = s.lower()
            assert "authentic" not in low and "modern" not in low, s
            assert "evidence" in low
        assert "at least one line met" in labels[4].lower()
        assert "every assessable evidence line met" in labels[1].lower()

    def test_legend_tiers(self):
        from fillet.gui.main_window import ColorLegendPanel
        tiers = ColorLegendPanel._AUTH_TIERS
        assert [t[0] for t in tiers] == [1, 2, 3, 4, 5, 6]   # W24: flagged is tier 6 in the c6 legend
        for _t, _s, _c, label in tiers:
            assert "authentic" not in label.lower() and "Evidence tier" in label

    def test_menu_and_old_preset_keys(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            texts = [a.text() for a in win._sel_menu.actions()] + [a.text() for a in win._sel_tier_menu.actions()]
            assert any("evidence" in t and "tier" in t for t in texts), texts
            assert not any("Authentic" in t or "well-suppor" in t.lower() for t in texts)
            for key, want in (("t1", 1), ("t1_t2", 2), ("t1_t3", 3)):
                win._set_evidence_filter(max_tier=6, min_reads=0)
                assert win.apply_preset(key), key
                assert win.evidence_filter()[0] == want, key
            for old in ("authenticated", "well_supported", "well-supported"):
                assert win.apply_preset(old) is False, old       # the old Well-supported preset no longer exists
            assert win.apply_preset("nonexistent") is False
            assert win.apply_preset("flagged") and win._support_key == "flagged"
        finally:
            win.close()
            win.deleteLater()

    def test_docs_do_not_say_tiers_1_to_4_or_authentic_t2(self):
        import pathlib
        root = pathlib.Path(__file__).resolve().parent.parent
        design = (root / "docs" / "DESIGN.md").read_text()
        assert "tiers (1–4)" not in design and "Authenticity tiers (1" not in design
        gs = (root / "docs" / "GETTING_STARTED.md").read_text()
        assert "Highest authenticity" not in gs and "Not authenticated" not in gs
        man = (root / "FILLET_MANUAL.md").read_text()
        assert "Detected but not authenticated" not in man and "may be modern contamination or FP" not in man

    def test_blank_note_constant_untouched(self):
        assert "b=20 ratio 3 -> A 0.19" in BLANK_CALIBRATION_NOTE
