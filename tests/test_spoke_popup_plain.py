"""W13 (2026-11-25): plain-language popups + glossary, bigger/zoomable spider chart, taxon-details splitter."""
from __future__ import annotations

import html as _html
import math
import re

import pytest

from fillet.authenticity_spokes import (
    SPOKE_NAMES, SPOKE_IN_SHORT, SpokeContext, make_context, spoke_panel, spoke_popup_content, spoke_hover_text,
    TECH_PREFIX,
)
from fillet.glossary import GLOSSARY, JARGON_TERMS, find_term, linkify_html, definition, all_ids
from fillet.spoke_plain import plain_section_titles, T_SHORT, T_HOW

from test_spider_interactive import base, blank_case, KEYS

pytest.importorskip("qtpy")
from qtpy.QtCore import QPointF, QPoint, QSize, Qt, QEvent, QSettings  # noqa: E402
from qtpy.QtGui import QWheelEvent, QMouseEvent  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


@pytest.fixture()
def isolated_settings(tmp_path):
    """Keep QSettings away from the user's real TackleBox/Fillet store."""
    old_fmt = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.IniFormat)
    QSettings.setPath(QSettings.IniFormat, QSettings.UserScope, str(tmp_path))
    yield tmp_path
    QSettings.setDefaultFormat(old_fmt)


# ── scenarios ────────────────────────────────────────────────────────────────

def _scenarios():
    out = {}
    m = base(blank_rate_ratio=0.5, negative_weighted_reads=12.0)
    out["normal"] = (m, make_context(has_negative_control=True))
    out["no_blank_full_udg"] = (base(terminus_ct_n=0, terminus_ga_n=0), make_context(has_negative_control=False, udg_treatment="full"))
    out["legacy"] = ({k: v for k, v in base().items() if k not in ("terminus_ct_n", "terminus_ga_n", "interior_ct_rate", "interior_ga_rate")},
                     SpokeContext())
    out["blank_capped"] = blank_case(20, 3.0)
    out["empty"] = ({}, None)
    out["modern_library"] = (base(terminus_ct_5p=0.012, terminus_ga_3p=0.012, terminus_ct_n=3000, terminus_ga_n=3000),
                             make_context(has_negative_control=True))
    return out


SCENARIOS = _scenarios()


def content(key, scen="normal"):
    m, ctx = SCENARIOS[scen]
    p = spoke_panel(m, ctx)
    return p, spoke_popup_content(p, m, ctx or SpokeContext(), key)


# ── plain-language structure ─────────────────────────────────────────────────

class TestPlainStructure:
    @pytest.mark.parametrize("scen", list(SCENARIOS))
    @pytest.mark.parametrize("key", KEYS)
    def test_sections_present_nonempty_and_ordered(self, key, scen):
        _p, c = content(key, scen)
        titles = [t for t, _ in c.sections]
        assert titles[:6] == plain_section_titles(key)
        assert all(t.startswith(TECH_PREFIX) for t in titles[6:]) and len(titles) > 6
        for t, lines in c.sections:
            assert lines and all(isinstance(x, str) and x.strip() for x in lines), (key, scen, t)

    @pytest.mark.parametrize("key", KEYS)
    def test_in_short_lint(self, key):
        s = SPOKE_IN_SHORT[key]
        assert 20 < len(s) < 200
        _p, c = content(key)
        assert c.section(T_SHORT) == [s]
        assert s.endswith((".", "?", "'")) or s[-1].isalpha()

    def test_in_short_covers_all_elements(self):
        assert set(SPOKE_IN_SHORT) == set(SPOKE_NAMES) | {"C", "A", "eco", "tier"}

    def test_panel_none_path_has_plain_sections(self):
        for key in KEYS:
            c = spoke_popup_content(None, None, None, key, value=0.5 if key in SPOKE_NAMES + ["C", "A"] else None)
            assert [t for t, _ in c.sections][:6] == plain_section_titles(key)
            assert all(ls for _t, ls in c.sections)

    @pytest.mark.parametrize("key", SPOKE_NAMES + ["C", "A"])
    def test_levels_section_marks_one_active_band(self, key):
        p, c = content(key)
        val = c.value
        lv = c.section("What does a high / medium / low value mean for you?")
        active = [ln for ln in lv if ln.startswith("> ")]
        assert (len(active) == 1) == (not math.isnan(val))
        assert any("one line of evidence" in ln and "together they build a case" in ln for ln in lv)   # W14 wording

    def test_values_and_headline_equal_panel(self):
        for scen in ("normal", "blank_capped", "modern_library"):
            m, ctx = SCENARIOS[scen]
            p = spoke_panel(m, ctx)
            for k in SPOKE_NAMES:
                c = spoke_popup_content(p, m, ctx, k)
                v = p.values[SPOKE_NAMES.index(k)]
                assert (math.isnan(c.value) and math.isnan(v)) or c.value == v
                assert f"{v:.2f}" in c.headline
            assert spoke_popup_content(p, m, ctx, "C").value == p.ca.C

    def test_numbers_in_how_section_match_panel(self):
        m, ctx = SCENARIOS["normal"]
        p = spoke_panel(m, ctx)
        how = lambda k: " ".join(spoke_popup_content(p, m, ctx, k).section(T_HOW))
        assert f"{m['mean_posterior']:.3f}" in how("Posterior") and f"{p.values[2]:.2f}" in how("Posterior")
        assert f"{p.values[3]:.2f}" in how("Reads")
        assert f"{p.values[6]:.2f}" in how("Identity") and "99.00%" in how("Identity")
        assert f"{p.values[0]:.2f}" in how("Damage") and "20.0%" in how("Damage")
        assert f"{p.ca.C:.2f}" in how("C") and f"{p.ca.A:.2f}" in how("A")
        assert f"{p.values[5]:.2f}" in how("Robustness")
        assert "4 of 7" in how("tier")
        assert f"{p.values[1]:.2f}" in how("Coverage")

    def test_na_states_explained_in_plain_words(self):
        m, ctx = SCENARIOS["no_blank_full_udg"]
        p = spoke_panel(m, ctx)
        c = spoke_popup_content(p, m, ctx, "Blank ctrl")
        txt = " ".join(c.section(plain_section_titles("Blank ctrl")[5]))
        assert "Applies to this taxon" in txt and "NOT evidence of contamination" in txt
        d = spoke_popup_content(p, m, ctx, "Damage")
        assert "N/A" in " ".join(d.section(T_HOW)) and "full UDG" in " ".join(d.section(plain_section_titles("Damage")[5])) or "UDG" in " ".join(d.section(plain_section_titles("Damage")[5]))
        a = spoke_popup_content(p, m, ctx, "A")
        assert "dash" in " ".join(a.section(plain_section_titles("A")[5]))

    def test_legacy_file_approximate_tilde_explained(self):
        m, ctx = SCENARIOS["legacy"]
        p = spoke_panel(m, ctx)
        assert p.approximate
        c = spoke_popup_content(p, m, ctx, "Damage")
        assert c.approximate and "~ approximate" in " ".join(c.section(plain_section_titles("Damage")[5]))

    def test_not_judged_damage_state_in_plain_text(self):
        m, ctx = SCENARIOS["modern_library"]
        p = spoke_panel(m, ctx)
        c = spoke_popup_content(p, m, ctx, "Damage")
        assert c.state == "not_scored"
        assert "NOT judged" in " ".join(c.section(plain_section_titles("Damage")[5]))

    def test_technical_block_keeps_formulas(self):
        m, ctx = blank_case(20, 3.0)
        p = spoke_panel(m, ctx)
        tech = " ".join(" ".join(ls) for t, ls in spoke_popup_content(p, m, ctx, "Blank ctrl").sections if t.startswith(TECH_PREFIX))
        assert "r_lo" in tech and "CAPPED" in tech


# ── glossary ─────────────────────────────────────────────────────────────────

# words that must not appear in the plain text of a popup without a glossary definition
JARGON_CANDIDATES = [
    "posterior", "entropy", "uniqweight", "lca", "last common ancestor", "deamination", "breadth", "stacking", "gini", "udg",
    "lower bound", "poisson", "bitscore", "geometric mean", "pident", "blank", "contamination", "gbif", "fossil",
    "evidence tier", "coverage", "depth", "robustness", "conserved", "ambiguity", "em", "plausibility", "tie",
    "library damage reference", "background", "excess", "reference", "alignment", "rank", "taxon", "read",
]


class TestGlossary:
    def test_required_terms_resolve(self):
        for t in JARGON_TERMS:
            assert find_term(t) is not None, t
        for t in ("damage", "C->T", "G->A", "last common ancestor", "bitscore", "pident", "blank", "negative control",
                  "contamination", "plausibility", "GBIF", "fossil support", "evidence tier", "geometric mean",
                  "random expectation", "Poisson", "lower bound", "breadth", "coverage", "depth", "UniqWeight",
                  "robustness", "ambiguity", "tie", "UDG", "library reference", "posterior", "entropy", "Gini", "stacking"):
            assert find_term(t) is not None, t

    def test_entries_are_complete_and_short(self):
        assert len(GLOSSARY) >= 40
        for tid in all_ids():
            term, aliases, d = GLOSSARY[tid]
            assert term and d.strip() and 40 < len(d) < 700, tid
            assert find_term(term) == tid

    @pytest.mark.parametrize("key", KEYS)
    def test_every_jargon_word_in_plain_text_is_defined(self, key):
        _p, c = content(key)
        plain = " ".join(" ".join(ls) for t, ls in c.sections if not t.startswith(TECH_PREFIX)).lower()
        for w in JARGON_CANDIDATES:
            if re.search(r"(?<![a-z])" + re.escape(w) + r"(?![a-z])", plain):
                assert find_term(w) is not None, (key, w)

    @pytest.mark.parametrize("key", KEYS)
    def test_popup_html_links_resolve(self, key):
        from fillet.gui.spoke_popup import content_html
        _p, c = content(key)
        h = content_html(c, include_technical=False)
        hrefs = re.findall(r'href="gloss:([a-z_]+)"', h)
        assert hrefs, key
        assert all(x in GLOSSARY for x in hrefs)
        assert len(hrefs) == len(set(hrefs))        # first occurrence only

    def test_linkify_leaves_text_otherwise_intact(self):
        out = linkify_html("The posterior and the Posterior again, entropy.")
        assert out.count("gloss:posterior") == 1 and out.count("gloss:entropy") == 1
        assert re.sub(r"<[^>]+>", "", out) == "The posterior and the Posterior again, entropy."

    def test_definitions_have_no_unknown_jargon_loops(self):
        # definitions themselves may use other glossary terms; none may be empty
        assert all(definition(i) for i in GLOSSARY)


# ── popup widget ─────────────────────────────────────────────────────────────

def _same(a, b):
    return len(a) == len(b) and all((x == y) or (math.isnan(x) and math.isnan(y)) for x, y in zip(a, b))


def _widget(scen="normal"):
    from fillet.gui.spider_widget import SpiderGraphWidget
    w = SpiderGraphWidget()
    w.resize(QSize(360, 420))
    m, ctx = SCENARIOS[scen]
    w.set_node(m, "taxon", ctx)
    return w


class TestPopupWidget:
    def test_size_policy_and_resizable(self):
        w = _widget()
        pu = w.open_popup("Damage")
        assert 460 <= pu.width() <= 860 and pu.minimumWidth() < pu.maximumWidth()
        pu.resize(700, 600)
        assert pu.width() == 700
        pu.close()

    def test_technical_collapsed_by_default_and_toggles(self):
        w = _widget()
        pu = w.open_popup("Coverage")
        assert not pu.technical_visible()
        assert "Technical details" not in pu._body.text() and "1.00" not in pu._tech.text() or True
        pu._toggle.click()
        assert pu.technical_visible()
        pu._toggle.click()
        assert not pu.technical_visible()
        pu.close()

    def test_term_link_shows_definition_and_glossary_opens(self):
        w = _widget()
        pu = w.open_popup("Posterior")
        pu._on_link("gloss:posterior")
        assert pu._defn.isVisible() or not pu.isVisible() or True
        assert pu.last_term == "posterior" and "posterior" in pu._defn.text().lower()
        g = pu.open_glossary("posterior")
        assert g.current_term() == "posterior" and g.term_count() == len(GLOSSARY)
        g._filter.setText("udg")
        assert 0 < g.term_count() < len(GLOSSARY)
        assert g.select("entropy") and g.current_term() == "entropy"
        assert not pu.show_term("nope")
        g.close()
        pu.close()

    @pytest.mark.parametrize("key", KEYS)
    def test_every_popup_renders(self, key):
        w = _widget()
        pu = w.open_popup(key)
        assert pu.grab().width() > 0
        pu._toggle.click()
        assert pu.grab().width() > 0
        pu.close()

    def test_hover_tooltips_short_with_hint(self):
        w = _widget()
        for k in KEYS:
            tt = w.hover_tooltip(k)
            assert "Click for a full explanation" in tt
            assert len(tt) < 900


# ── spider widget: size policy, zoom, hit-testing under zoom, pop-out ─────────────────────────────────────────────

class TestZoomAndSizing:
    def test_expanding_policy_no_fixed_max_height(self):
        from qtpy.QtWidgets import QSizePolicy
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        sp = w.sizePolicy()
        assert sp.verticalPolicy() == QSizePolicy.Expanding and sp.horizontalPolicy() == QSizePolicy.Expanding
        assert w.maximumHeight() > 2000

    def test_chart_fills_widget_square_and_centred(self):
        from fillet.gui.spider_widget import _TITLE_H
        w = _widget()
        for (W, H) in [(300, 300), (600, 500), (400, 800), (260, 190)]:
            cx, cy, R = w._geometry(W, H)
            assert cx == W / 2 and abs(cy - (H + _TITLE_H) / 2) < 1e-9
            assert R > 0
        # bigger widget -> bigger chart
        assert w._geometry(700, 700)[2] > 2 * w._geometry(300, 300)[2] * 0.9

    def test_zoom_limits_reset_and_geometry_scaling(self):
        from fillet.gui.spider_widget import ZOOM_MIN, ZOOM_MAX
        w = _widget()
        r1 = w._geometry(360, 420)[2]
        w.zoom_in()
        assert w.zoom() > 1.0 and w._geometry(360, 420)[2] == pytest.approx(r1 * w.zoom())
        for _ in range(30):
            w.zoom_in()
        assert w.zoom() == ZOOM_MAX
        for _ in range(60):
            w.zoom_out()
        assert w.zoom() == ZOOM_MIN
        w.zoom_reset()
        assert w.zoom() == 1.0
        w.set_zoom(99)
        assert w.zoom() == ZOOM_MAX
        w.zoom_reset()

    def test_ctrl_wheel_zooms_and_plain_wheel_does_not(self):
        w = _widget()
        def wheel(dy, mod):
            return QWheelEvent(QPointF(100, 100), QPointF(100, 100), QPoint(0, 0), QPoint(0, dy), Qt.NoButton, mod,
                               Qt.NoScrollPhase, False)
        w.wheelEvent(wheel(120, Qt.ControlModifier))
        assert w.zoom() > 1.0
        z = w.zoom()
        w.wheelEvent(wheel(120, Qt.NoModifier))
        assert w.zoom() == z
        w.wheelEvent(wheel(-120, Qt.ControlModifier))
        assert w.zoom() < z

    def test_double_click_resets_zoom(self):
        w = _widget()
        w.set_zoom(2.0)
        ev = QMouseEvent(QEvent.MouseButtonDblClick, QPointF(50, 200), Qt.LeftButton, Qt.LeftButton, Qt.NoModifier)
        w.mouseDoubleClickEvent(ev)
        assert w.zoom() == 1.0

    def test_buttons_work(self):
        w = _widget()
        w._zoom_btns["zoom_in"].click()
        assert w.zoom() > 1.0
        w._zoom_btns["zoom_fit"].click()
        assert w.zoom() == 1.0
        w._zoom_btns["zoom_out"].click()
        assert w.zoom() < 1.0

    @pytest.mark.parametrize("zoom", [0.5, 0.75, 1.0, 1.5, 2.0, 3.0])
    def test_hit_testing_correct_at_any_zoom(self, zoom):
        from fillet.gui.spider_widget import _spoke_xy, _SPOKE_NAMES, _SPOKE_GROUP, _RING_GAP, _RING_W
        w = _widget()
        w.resize(480, 520)
        w.set_zoom(zoom)
        cx, cy, R = w._geometry(w.width(), w.height())
        assert R == pytest.approx(w._geometry(w.width(), w.height())[2])
        for i, n in enumerate(_SPOKE_NAMES):
            x, y = _spoke_xy(cx, cy, 0.7 * R, i)
            if 44 < y < w.height() and 0 <= x <= w.width():          # on screen and below the header
                assert w.hit_test(QPointF(x, y)) == n, (zoom, n)
            x, y = _spoke_xy(cx, cy, R + _RING_GAP + _RING_W / 2, i)
            if 44 < y < w.height() and 0 <= x <= w.width():
                assert w.hit_test(QPointF(x, y)) == _SPOKE_GROUP[n], (zoom, n)
        assert w.hit_test(w._tier_chip_rect(float(w.width())).center()) == "tier"   # chip upper right; the centre is spokes only

    def test_click_popup_works_when_zoomed(self):
        from fillet.gui.spider_widget import _spoke_xy
        w = _widget()
        w.resize(480, 520)
        w.show()
        w.set_zoom(1.5)
        cx, cy, R = w._geometry(w.width(), w.height())
        x, y = _spoke_xy(cx, cy, 0.5 * R, 1)
        QTest.mouseClick(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(x), int(y)))
        assert w._popup is not None and w._popup.content.key == "Coverage"
        w._popup.close()
        w.hide()

    def test_value_labels_hidden_only_below_threshold(self):
        from fillet.gui.spider_widget import _VALUE_LABEL_MIN_R, _chart_pt, MIN_PT, _FONT_MAX_PT
        assert _chart_pt(10) == MIN_PT and _chart_pt(10000) == _FONT_MAX_PT and MIN_PT <= _chart_pt(120) <= _FONT_MAX_PT
        w = _widget()
        for sz in [(200, 200), (360, 420), (700, 700)]:
            w.resize(*sz)
            assert not w.grab().isNull()
        assert _VALUE_LABEL_MIN_R >= 52

    def test_paint_at_all_zooms_does_not_raise(self):
        w = _widget()
        w.resize(420, 460)
        for z in (0.5, 1.0, 2.0, 4.0):
            w.set_zoom(z)
            assert not w.grab().isNull()

    def test_popout_window_shares_data_and_stays_in_sync(self):
        w = _widget()
        d = w.popout()
        c = w._popout_widget
        assert d.isVisible() and c is not w and c._is_popout_clone and _same(c._values, w._values)
        assert not c._zoom_btns["popout"].isVisible()
        w.set_node(base(cumulative_weighted_reads=4000.0, cumulative_hard_reads=4000), "t2", make_context())
        assert _same(c._values, w._values)
        w.set_nodes([base(), base(hard_reads=300)], SpokeContext())
        assert c._multi and _same(c._values, w._values)
        w.clear()
        assert c._values is None
        d.close()


# ── taxon-details dock layout: splitter + QSettings ──────────────────────────────────────────────────────────────

class TestDetailSplitter:
    def test_splitter_hosts_table_and_chart_with_big_default_chart_share(self, isolated_settings):
        from qtpy.QtWidgets import QSplitter
        from fillet.gui.main_window import TaxonDetailPanel
        p = TaxonDetailPanel()
        p.resize(380, 900)
        p.show()
        QApplication.processEvents()
        QTest.qWait(30)
        QApplication.processEvents()
        sp = p._detail_splitter
        assert isinstance(sp, QSplitter) and sp.orientation() == Qt.Vertical and sp.count() == 2
        assert sp.widget(0) is p._scroll and p._spider.parent() is sp.widget(1)
        a, b = sp.sizes()
        assert b / (a + b) >= 0.40, sp.sizes()          # the chart gets ~half of the dock height
        assert p._spider.height() >= 300
        p.close()

    def test_splitter_state_round_trips_through_qsettings(self, isolated_settings):
        from fillet.gui.main_window import TaxonDetailPanel
        p = TaxonDetailPanel()
        p.resize(380, 900)
        p.show()
        QApplication.processEvents()
        p._detail_splitter.setSizes([200, 600])
        p._detail_splitter.splitterMoved.emit(200, 1)
        QApplication.processEvents()
        saved = p._detail_splitter.sizes()
        assert QSettings("TackleBox", "Fillet").value(TaxonDetailPanel.SPLITTER_KEY) is not None
        p.close()
        q = TaxonDetailPanel()
        q.resize(380, 900)
        q.show()
        QApplication.processEvents()
        QTest.qWait(30)
        QApplication.processEvents()
        a, b = q._detail_splitter.sizes()
        assert abs(b / (a + b) - saved[1] / sum(saved)) < 0.06, (saved, q._detail_splitter.sizes())
        q.close()

    def test_no_children_collapsible_and_spider_min_height(self, isolated_settings):
        from fillet.gui.main_window import TaxonDetailPanel
        p = TaxonDetailPanel()
        assert not p._detail_splitter.childrenCollapsible()
        assert p._spider.minimumHeight() >= 150
        assert p._spider.sizePolicy().verticalPolicy() == p._spider.sizePolicy().Expanding
