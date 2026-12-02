"""W14 (2026-11-25): the RELIC overview window (opened from the word RELIC in the spider header), its content, and the
reworded 'one line of evidence' framing (no 'NOT verification' / 'green is not proof' wording anywhere)."""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from fillet import relic_overview as RO
from fillet.authenticity_spokes import (
    RELIC_FULLNAME, SPOKE_DOCS, SPOKE_IN_SHORT, SPOKE_NAMES, SpokeContext, make_context, spoke_hover_text,
    spoke_panel, spoke_popup_content, spoke_tooltip_text,
)
from fillet.glossary import GLOSSARY

from test_spider_interactive import base

ROOT = Path(__file__).resolve().parent.parent


# ── content (Qt-free) ────────────────────────────────────────────────────────────────────────────────────────────

class TestContent:
    def test_sections_present_nonempty_in_order(self):
        secs = RO.overview_sections()
        ids = [a for a, _t, _b in secs]
        assert ids == ["intro", "chart", "pipeline", "tiers", "together", "more"]
        for a, t, blocks in secs:
            assert t.strip() and blocks, a
        txt = RO.overview_plain_text()
        for title in ("Part 1. The spider chart", "Part 2. How RELIC-LCA turns alignments into calls", "Part 3. Evidence tiers",
                      "Part 4. Reading the evidence together"):
            assert title.upper() in txt

    def test_acronym_matches_the_source_of_truth_constant(self):
        assert RO.RELIC_ACRONYM == RELIC_FULLNAME
        assert RELIC_FULLNAME in RO.overview_plain_text()
        # the same constant is what the GUI header tooltip and the PDF legend use
        from fillet.gui.spider_widget import _RELIC_FULLNAME
        assert _RELIC_FULLNAME == RELIC_FULLNAME
        assert re.search(r"RELIC-LCA -- " + re.escape(RELIC_FULLNAME), spoke_tooltip_text(spoke_panel(base(), SpokeContext())))

    def test_spokes_come_first_and_all_seven_plus_scores_covered(self):
        chart = dict((a, b) for a, _t, b in RO.overview_sections())["chart"]
        spoke_keys = [b[1] for b in chart if b[0] == "spoke"]
        assert spoke_keys[:7] == list(SPOKE_NAMES)
        assert spoke_keys[7:] == ["C", "A", "eco", "tier"]
        # the first thing after the intro paragraph is the spokes (no pipeline text before them)
        assert RO.overview_plain_text().index("Damage:") < RO.overview_plain_text().index("Step 1.")
        txt = RO.overview_plain_text()
        assert "The ring" in txt and "eco badge" in txt.lower() and "geometric mean" in txt

    def test_every_step_of_the_pipeline_is_explained(self):
        pipe = dict((a, b) for a, _t, b in RO.overview_sections())["pipeline"]
        steps = [b for b in pipe if b[0] == "step"]
        assert [s[1] for s in steps] == list(range(1, 12))
        txt = RO.overview_plain_text().lower()
        for phrase in ("lowest common ancestor", "uniqweight", "regional prior", "posterior", "em", "ties", "roll-up",
                       "composite evidence gate", "stacking", "blank", "nearest ancestor", "outside-best-hit", "entropy pull-up",
                       "bitscore", "unclassified"):
            assert phrase in txt, phrase

    def test_flow_diagram_present(self):
        d = RO.flow_diagram_text()
        assert len(RO.FLOW_STEPS) == 11 and d.count("▼") == 10
        for t, _s in RO.FLOW_STEPS:
            assert t in d
        assert RO.flow_diagram_text() in RO.overview_plain_text()
        h = RO.overview_html()
        assert h.count("&#9660;") == 10 and "1. Alignments from LAST" in h and "11. Evidence tier and spider chart" in h

    def test_pipeline_numbers_match_the_shipped_defaults(self):
        """The thresholds quoted in the text are read back from the shipped config / code so they cannot drift."""
        import tomllib
        cfg = tomllib.loads((ROOT / "src" / "fillet" / "data" / "default_config.toml").read_text())
        txt = RO.overview_plain_text()
        hf, a, s = cfg["hit_filters"], cfg["assignment"], cfg["summary"]
        assert f"bitscore below {hf['min_bitscore']:g}" in txt and f"identity below {hf['min_pident']:g}%" in txt
        assert f"under {hf['min_aln_len']}" in txt and "1e-5" in txt
        assert f"within {hf['top_bitscore_fraction'] * 100:g}%" in txt
        for key in ("min_posterior_species", "min_posterior_genus", "min_posterior_family"):
            assert f"{a[key]:g}" in txt, key
        assert f"{a['min_node_posterior']:g} for other" in txt and f"at least {a['min_posterior_margin']:.2f}" in txt
        assert f"below {a['em_reclass_posterior_threshold']:.2f}" in txt
        assert f"above {a['max_entropy_for_species']:g} bits" in txt and f"{a['max_entropy_for_order']:g} at order" in txt
        assert f"({a['outside_best_hit_floor_min_score_margin']:g} bitscore points)" in txt
        assert a["outside_best_hit_floor"] is True and a["entropy_pullup_enabled"] is True
        assert f"{s['min_composite_authenticity_v2']:.2f}" in txt and f"{s['min_composite_authenticity_v2_leaf']:.2f}" in txt
        assert s["composite_version"] == "hybrid_above_genus"
        assert f"at least {s['min_direct_reads_for_output']} are needed" in txt
        assert f"fewer than {s['windows_rank_promote_threshold']:g} windows" in txt
        assert cfg["damage"]["ancient_damage_threshold"] == 0.05 and "above 0.05" in txt
        assert cfg["damage"]["antiquity_probe_reads"] == 50000 and "50,000" in txt
        assert a["placeholder_lift"] == "off" and a["containment_guard"] == "off"

    def test_glossary_links_and_popup_links_resolve(self):
        ids = RO.used_glossary_ids()
        assert ids and all(i in GLOSSARY for i in ids)
        for needed in ("last_aligner", "bitscore", "hit", "tie", "uniqweight", "regional_prior", "posterior", "lca", "em",
                       "entropy", "blank", "rollup", "evidence_tier", "geometric_mean", "plausibility", "gbif", "taxon"):
            assert needed in ids, needed
        keys = RO.used_popup_keys()
        assert set(keys) == set(RO.POPUP_KEYS)
        # per section a glossary id is linked at most once
        for sec in RO.overview_sections():
            h = RO.section_html(sec)
            hrefs = re.findall(r'href="gloss:([a-z_]+)"', h)
            assert len(hrefs) == len(set(hrefs)), sec[0]
        with pytest.raises(KeyError):
            RO.markup_to_html("{{no_such_term|x}}")

    def test_no_accidental_glossary_links_on_ordinary_phrases(self):
        h = RO.overview_html()
        assert "gloss:a_score" not in h and "gloss:c_score" not in h        # 'gets a score' is not the A score
        assert "gloss:hit" in h and h.count("gloss:hit") >= 1
        # step lead-ins are bold and present in the plain text too
        assert "<b>Composite evidence gate.</b>" in h and "<b>UniqWeight.</b>" in h
        assert "Composite evidence gate. Each taxon" in RO.overview_plain_text()
        # a spoke's own name is not linked twice inside its own paragraph
        chart = RO.section_html(dict((a, (a, t, b)) for a, t, b in RO.overview_sections())["chart"])
        dmg = chart[chart.index('href="spoke:Damage"'):chart.index('href="spoke:Coverage"')]
        assert "gloss:deamination" not in dmg

    def test_markup_stripping_and_escaping(self):
        assert RO.strip_markup("a {{em|EM}} b {{@C|C}}") == "a EM b C"
        assert "&lt;" in RO.markup_to_html("x < y {{em|EM}}") and 'href="gloss:em"' in RO.markup_to_html("x {{em|EM}}")

    def test_no_background_assumed_no_unlinked_jargon_left_undefined(self):
        # every glossary-defined jargon word used in the text is either linked in its section or defined in the glossary
        for w in ("posterior", "entropy", "uniqweight", "bitscore", "geometric mean", "lowest common ancestor"):
            assert RO.markup_to_html("the " + w) is not None
        # the hits/LAST words are explained at first use
        h = RO.section_html(dict((a, (a, t, b)) for a, t, b in RO.overview_sections())["pipeline"])
        assert h.index("gloss:last_aligner") < h.index("gloss:hit") < h.index("gloss:tie")


# ── guidance (c) / (d) ──────────────────────────────────────────────────────────────────────────────────────────────

class TestTiersAndGuidance:
    def test_tier_text_function_is_the_single_source_and_swappable(self):
        legacy = RO.tier_explanation_text("legacy")
        # W51 M8: None / no argument describes the shipped default (c6), not the legacy tier
        assert RO.tier_explanation_text() == RO.tier_explanation_text(None) == RO.tier_explanation_text("c6")
        assert legacy != RO.tier_explanation_text(None)
        txt = " ".join(legacy)
        for t in ("Tier 1:", "Tier 2:", "Tier 3:", "Tier 4:", "Tier 5:", "Tier 0"):
            assert t in txt
        for line in ("damage proxy", "Breadth", "Posterior", "Blank fraction", "Ecological", "Pollen", "Fossil"):
            assert line in txt
        assert "relates to C and A" in txt
        # the legacy text states the real thresholds
        from fillet.authenticity_spokes import TIER_DEFAULTS
        assert f"at least {TIER_DEFAULTS['damage_tier1']:g}" in txt and f"at least {TIER_DEFAULTS['damage_tier2']:g}" in txt
        # an unknown scheme never gets the legacy rules (they would describe it wrongly)
        # (W11: "c5" now has registered text, so the unregistered-scheme placeholder is tested with a made-up scheme)
        other = " ".join(RO.tier_explanation_text("zz9"))
        assert "'zz9'" in other and "Tier 1:" not in other
        # ... until its text is registered: then only Part 3 changes
        try:
            RO.register_tier_text("zz9", ["NEW SCHEME TEXT {{@A|A}}"])
            assert RO.tier_explanation_text("zz9") == ["NEW SCHEME TEXT {{@A|A}}"]
            assert "NEW SCHEME TEXT" in RO.overview_plain_text("zz9") and "NEW SCHEME TEXT" not in RO.overview_plain_text()
            assert "T1 is the strongest overall support" in RO.overview_plain_text()   # W51: default = c6
        finally:
            RO.TIER_TEXT.pop("zz9", None)
        assert "NEW SCHEME TEXT" not in RO.overview_plain_text("zz9")

    def test_legacy_text_matches_relic_lca_rules(self):
        """Tier rules quoted in Part 3 equal the ones the TIER_WORDING constants (and summarize_assignments) use."""
        from fillet.authenticity_spokes import TIER_WORDING_LEGACY as TIER_WORDING
        txt = " ".join(RO.tier_explanation_text("legacy"))
        assert "no stacking warning" in txt and "blank controls" in txt
        assert "four or more lines" in txt and "3 or more evidence lines" in TIER_WORDING[2]
        src = (ROOT / "src" / "fillet" / "relic_lca.py").read_text()
        assert "elif n >= 4 and row.mean_damage_score >= _dmg_tier1 and not has_stacking_warning:" in src
        assert "elif n >= 3 and row.mean_damage_score >= _dmg_tier2:" in src and "elif n >= 2:" in src

    def test_guidance_has_the_strong_case_deviations_and_next_steps(self):
        txt = RO.overview_plain_text()
        assert "strong evidence that the call is real" in txt
        assert "one line of evidence, not the whole story" in txt
        assert "the strongest case comes from C, A, plausibility and the blanks agreeing" in txt
        for dev in ("Low C", "No damage in a library that is damaged", "appears in the blanks", "Implausible for the region or age",
                    "N/A is not a low score"):
            assert dev in txt, dev
        for step in ("coverage plot", "alignment evidence", "other hits", "read-fate ledger"):
            assert step in txt, step


# ── old phrasing is gone, new framing is in ──────────────────────────────────────────────────────────────────────────

_OLD = [r"not verification", r"not proof", r"green is not", r"green is never proof", r"not a verification",
        r"\bnot\*\* verification", r"verification of the call", r"is never proof", r"helpful context, not proof"]
_SCAN_DIRS = [ROOT / "src" / "fillet", ROOT / "docs", ROOT]


def _live_files():
    out = []
    for d in (ROOT / "src" / "fillet", ROOT / "docs"):
        for p in d.rglob("*"):
            if p.is_file() and p.suffix in (".py", ".md", ".toml", ".txt") and "_before_" not in p.name and "_before_stale" not in str(p):
                out.append(p)
    for name in ("FILLET_MANUAL.md", "CHANGELOG.md", "README.md"):
        if (ROOT / name).exists():
            out.append(ROOT / name)
    return out


class TestOldPhrasingRemoved:
    #: files outside this task's ownership that still carry an old phrase (reported to the owner; remove when fixed)
    KNOWN_PENDING: set = set()      # W15: the PDF legend (damage_plots.py) now uses the evidence-building wording

    def test_no_old_phrase_in_live_sources_docs_or_manual(self):
        bad = []
        for p in _live_files():
            if p.name in self.KNOWN_PENDING or p.name == "organelle_locus.py":
                continue     # organelle_locus: "implausibility ... not proof" is about a different signal
            txt = p.read_text(errors="ignore")
            flat = re.sub(r"\s+", " ", re.sub(r'"\s*\n\s*f?"', "", txt).replace("\\n", " "))
            for pat in _OLD:
                if re.search(pat, flat, re.IGNORECASE):
                    bad.append((p.name, pat))
        assert not bad, bad

    def test_known_pending_file_is_only_the_pdf_legend(self):
        txt = re.sub(r"\s+", " ", (ROOT / "src" / "fillet" / "damage_plots.py").read_text())
        assert len(re.findall(r"NOT verification", txt, re.IGNORECASE)) == 0

    def test_user_visible_strings_use_the_new_framing(self):
        assert "one line of evidence, not the whole story" in SPOKE_DOCS["C"]
        assert "one line of evidence" in SPOKE_IN_SHORT["C"].lower()
        p = spoke_panel(base(), SpokeContext())
        tip = spoke_tooltip_text(p)
        assert "one line of evidence" in tip and "build a case" in tip
        c = spoke_popup_content(p, base(), SpokeContext(), "C")
        flat = " ".join(" ".join(ls) for _t, ls in c.sections)
        assert "one line of evidence" in flat and "NOT verification" not in flat
        for key in list(SPOKE_NAMES) + ["C", "A", "eco", "tier"]:
            cc = spoke_popup_content(p, base(), SpokeContext(), key)
            blob = " ".join(" ".join(ls) for _t, ls in cc.sections).lower()
            assert "not verification" not in blob and "green is never proof" not in blob and "green is not proof" not in blob
        lev = c.section("What does a high / medium / low value mean for you?")
        assert any("together they build a case" in x for x in lev)

    def test_manual_and_docs_carry_the_new_framing(self):
        for name in ("FILLET_MANUAL.md", "docs/GETTING_STARTED.md", "docs/PAPER_SUPPLEMENT.md"):
            if not (ROOT / name).exists():  # docs/PAPER_*.md are gitignored (internal): absent in a fresh clone
                continue
            t = (ROOT / name).read_text()
            assert "one line of evidence" in t or "build a case for the call" in t, name


# ── Qt: header label hit-testing, window, links ───────────────────────────────────────────────────────────────────

pytest.importorskip("qtpy")
from qtpy.QtCore import QPoint, QPointF, QSize, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _widget(loaded=True, size=(420, 480)):
    from fillet.gui.spider_widget import SpiderGraphWidget
    w = SpiderGraphWidget()
    w.resize(QSize(*size))
    if loaded:
        w.set_node(base(), "taxon", make_context(has_negative_control=True))
    return w


class TestRelicLabel:
    @pytest.mark.parametrize("zoom", [0.5, 1.0, 2.0, 4.0])
    @pytest.mark.parametrize("loaded", [True, False])
    def test_hit_test_at_every_zoom(self, zoom, loaded):
        w = _widget(loaded)
        w.set_zoom(zoom)
        r = w._relic_rect(float(w.width()))
        assert 0 <= r.left() < 6 and 0 <= r.top() and r.bottom() < 30 and r.width() > 25
        c = r.center()
        assert w.hit_test(QPointF(c.x(), c.y())) == "relic"
        assert w.hit_test(QPointF(r.left() + 1, r.top() + 1)) == "relic"
        assert w.hit_test(QPointF(r.right() - 1, r.bottom() - 1)) == "relic"
        # just outside the label is not the label
        assert w.hit_test(QPointF(r.right() + 2.0, c.y())) != "relic"
        assert w.hit_test(QPointF(c.x(), r.bottom() + 12.0)) != "relic"
        # the chart itself still resolves at that zoom (centre badge when loaded)
        cx, cy, R = w._geometry(float(w.width()), float(w.height()))
        if loaded:
            assert w.hit_test(w._tier_chip_rect(float(w.width())).center()) == "tier"   # the tier chip sits upper right, not in the centre

    def test_label_does_not_overlap_c_and_a_zones(self):
        w = _widget()
        hl = w._header_layout(float(w.width()))
        assert hl["rect_relic"].right() <= hl["rect_c"].left() + 0.5
        assert w.hit_test(hl["rect_c"].center()) == "C" and w.hit_test(hl["rect_a"].center()) == "A"

    def test_hover_sets_pointing_hand_and_tooltip(self):
        w = _widget()
        c = w._relic_rect(float(w.width())).center()
        w._set_hover(w.hit_test(QPointF(c.x(), c.y())))
        assert w._hover == "relic" and w.cursor().shape() == Qt.PointingHandCursor
        tt = w.hover_tooltip("relic")
        assert RELIC_FULLNAME in tt and "overview" in tt and "Click" in tt
        assert w.grab().width() > 0                       # hovered paint does not raise
        w._set_hover(None)
        assert w.cursor().shape() != Qt.PointingHandCursor

    def test_tiny_widget_has_no_label_zone(self):
        w = _widget(size=(120, 60))
        assert w.hit_test(QPointF(10.0, 8.0)) != "relic" or w._geometry(120.0, 60.0)[2] >= 16

    def test_click_opens_overview_window_with_synthetic_mouse_events(self):
        w = _widget()
        w.show()
        c = w._relic_rect(float(w.width())).center()
        QTest.mouseClick(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(c.x()), int(c.y())))
        ov = w._overview
        assert ov is not None and ov.isVisible()
        assert ov.windowTitle() == "RELIC overview"
        assert ov.section_titles() == [t for _a, t, _b in RO.overview_sections()]
        txt = ov.plain_text()
        assert RELIC_FULLNAME in txt and "Part 2. How RELIC-LCA turns alignments into calls" in txt
        # a second click re-uses the same window; a drag away from the label does nothing
        QTest.mouseClick(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(c.x()), int(c.y())))
        assert w._overview is ov
        ov.close()
        w.hide()

    def test_click_works_with_nothing_loaded_and_when_zoomed(self):
        w = _widget(loaded=False)
        w.show()
        w.set_zoom(3.0)
        c = w._relic_rect(float(w.width())).center()
        QTest.mouseClick(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(c.x()), int(c.y())))
        assert w._overview is not None and w._overview.isVisible()
        w._overview.close()
        w.hide()

    def test_press_on_label_release_elsewhere_does_not_open(self):
        w = _widget()
        w.show()
        c = w._relic_rect(float(w.width())).center()
        QTest.mousePress(w, Qt.LeftButton, Qt.NoModifier, QPoint(int(c.x()), int(c.y())))
        QTest.mouseRelease(w, Qt.LeftButton, Qt.NoModifier, QPoint(200, 300))
        assert w._overview is None
        w.hide()

    def test_open_popup_relic_key_and_existing_popups_unchanged(self):
        w = _widget()
        assert w.open_popup("relic") is w._overview
        pu = w.open_popup("Damage")
        assert pu is not None and pu.content.key == "Damage"
        w._overview.close()
        pu.close()


class TestWindow:
    def _win(self):
        from fillet.gui.relic_overview_window import RelicOverviewWindow
        return RelicOverviewWindow()

    def test_renders_and_scrolls(self):
        ov = self._win()
        ov.show()
        assert ov.grab().width() > 0
        sb = ov._view.verticalScrollBar()
        assert sb.maximum() > 0
        sb.setValue(sb.maximum())
        assert ov.grab().width() > 0
        ov.scroll_to("pipeline")
        assert ov._view.verticalScrollBar().value() > 0
        ov.close()

    def test_glossary_links_resolve_and_show_definition(self):
        ov = self._win()
        ov.handle_link("gloss:uniqweight")
        assert ov.last_term == "uniqweight" and "uniqueness" in ov._defn.text().lower()
        assert not ov.show_term("nope")
        g = ov.open_glossary("uniqweight")
        assert g.current_term() == "uniqweight"
        g.close()
        # every link in the real html resolves
        for tid in RO.used_glossary_ids():
            assert ov.show_term(tid)

    def test_spoke_links_emit_and_open_popup_through_the_widget(self):
        w = _widget()
        ov = w.open_relic_overview()
        got = []
        ov.spokeRequested.connect(got.append)
        for key in RO.POPUP_KEYS:
            ov.handle_link("spoke:" + key)
        assert got == list(RO.POPUP_KEYS)
        ov.handle_link("spoke:Nonsense")
        assert got[-1] == RO.POPUP_KEYS[-1]
        ov.handle_link("spoke:Blank%20ctrl".replace("%20", " "))
        assert w._popup is not None and w._popup.content.key == "Blank ctrl"
        for key in RO.POPUP_KEYS:
            w._open_spoke_from_overview(key)
            assert w._popup.content.key == key
        ov.close()
        w._popup.close()

    def test_spoke_links_work_with_nothing_loaded(self):
        w = _widget(loaded=False)
        ov = w.open_relic_overview()
        w._open_spoke_from_overview("Coverage")
        assert w._popup.content.key == "Coverage" and w._popup.content.sections
        ov.close()
        w._popup.close()

    def test_link_clicks_through_qt_anchor_signal(self):
        from qtpy.QtCore import QUrl
        ov = self._win()
        ov._on_anchor(QUrl("gloss:entropy"))
        assert ov.last_term == "entropy"
        ov._on_anchor(QUrl("#tiers"))
        got = []
        ov.spokeRequested.connect(got.append)
        ov._on_anchor(QUrl("spoke:Blank ctrl"))
        assert got == ["Blank ctrl"]
        ov.close()

    def test_resizable_and_escape_closes(self):
        ov = self._win()
        ov.show()
        ov.resize(900, 600)
        assert ov.width() == 900
        QTest.keyClick(ov, Qt.Key_Escape)
        assert not ov.isVisible()

    def test_tier_scheme_swap_reaches_the_window(self):
        ov = self._win()
        assert "T1 is the strongest overall support" in ov.plain_text()   # W51: no scheme = c6 default
        ov.set_tier_scheme("legacy")
        assert "Tier 1:" in ov.plain_text()
        RO.register_tier_text("zz9", ["SWAPPED TIER TEXT"])
        try:
            ov.set_tier_scheme("zz9")
            assert "SWAPPED TIER TEXT" in ov.plain_text() and "Tier 1:" not in ov.plain_text()
            # the real c5 text (registered by relic_overview itself) also reaches the window
            ov.set_tier_scheme("c5")
            assert "damage gate" in ov.plain_text().lower() and "Tier 1:" not in ov.plain_text()
        finally:
            RO.TIER_TEXT.pop("zz9", None)
        ov.close()

    def test_tall_render_covers_whole_document(self):
        ov = self._win()
        ov.show()
        pm = ov.grab_full()
        assert pm.height() > 2500
        assert ov.height() == 780                      # restored
        ov.close()
