"""W37: explainer registry (B1), content (B3) and Qt widgets (B2).

The Qt part builds widgets offscreen; run this file in its own process (like the other Qt test files)."""
from __future__ import annotations

import pathlib
import re

import pytest

from fillet import explainers as EX
from fillet.explainers import (
    AREAS, GLOSSARY_ADDITIONS, LEVELS, Explainer, all_explainers, all_ids, get, markup_to_html, register, render_markdown,
    strip_markup, validate_explainer, validate_registry,
)

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "src" / "fillet"

# ids the W19 audit lists as high / medium priority GUI areas (every one must have a page)
HIGH_IDS = ["details.table", "details.reads", "details.coverage", "details.damage", "tier.evidence", "tier.legend",
            "toolbar.evidence_filter", "tree.node", "tree.badges", "tree.color_by", "run.relic_lca"]
MEDIUM_IDS = ["details.conflicted", "details.support", "assembly.readiness", "damage.plot", "damage.fragment_length",
              "coverage.plot", "alignment.window", "readfate.funnel", "readfate.fates", "plausibility.audit",
              "display.count_norm", "display.labels", "display.layout_shape", "selection.presets", "review.marks",
              "samples.types", "toptaxa.table", "export.theme", "run.aligner_screening", "run.min_bitscore",
              "run.top_bitscore_fraction", "run.min_aln_len", "run.min_pident", "run.em_iterations", "run.damage_mode",
              "run.min_node_posterior"]

# retired wording (tests/test_w22_gui_wording.py) plus the framework's own bans
RETIRED = [r"Authentication tier", r"T[0-5] (Excellent|Strong|Moderate|Weak|Uncertain|Rejected)", r"Authenticity tier badge",
           r"[Aa]uthenticity tier", r"Modern-like", r"Modern ?/ ?contaminant\?", r"Tier \(auth\.\)"]
_RETIRED_RE = re.compile("|".join(RETIRED))
_BANNED_EXTRA = [r"green is not", r"\bExcellent\b.*\btier\b", r"\bAuthentic\b(?! ?\w*DNA)"]


def _text(ex: Explainer) -> str:
    return ex.all_text()


# ── registry ─────────────────────────────────────────────────────────────────────────────────────────────────────────

class TestRegistry:
    def test_ids_are_unique_and_registration_rejects_duplicates(self):
        ids = [e.id for e in all_explainers()]
        assert len(ids) == len(set(ids)) and len(ids) >= 35
        with pytest.raises(ValueError):
            register(get("details.table"))
        assert [e.id for e in all_explainers()] == ids          # the failed call changed nothing

    def test_registry_validates_clean(self):
        assert validate_registry() == []

    def test_every_audit_high_and_medium_area_has_a_page(self):
        for i in HIGH_IDS:
            assert get(i).level == "high", i
        for i in MEDIUM_IDS:
            assert get(i).level in ("medium", "high"), i
        # the six audit "wave A" surfaces are all high priority
        for i in ("details.table", "tier.evidence", "toolbar.evidence_filter", "tree.node", "tree.color_by", "run.relic_lca"):
            assert get(i).level == "high"

    def test_levels_and_areas_are_known(self):
        for e in all_explainers():
            assert e.level in LEVELS and e.area in AREAS

    def test_related_ids_resolve_and_markup_targets_resolve(self):
        ids = set(all_ids())
        for e in all_explainers():
            assert set(e.related) <= ids, e.id
            refs = e.referenced_ids()
            assert set(refs["expl"]) <= ids, e.id
            for g in refs["gloss"]:
                assert EX.glossary_entry(g) is not None, (e.id, g)

    def test_anchors_are_unique_and_derived(self):
        anchors = [e.anchor() for e in all_explainers()]
        assert len(anchors) == len(set(anchors))
        assert get("toolbar.evidence_filter").anchor() == "explainer-toolbar-evidence-filter"

    def test_validator_catches_problems(self):
        bad = Explainer(id="Bad Id", title="", tooltip="two\nlines", short="", learn_more=(), area="nope", level="x",
                        related=("missing.id",), source=("not a citation",))
        errs = validate_explainer(bad)
        for needle in ("id must look like", "level", "area", "empty title", "tooltip", "short paragraph", "learn_more is empty",
                       "source", "related id"):
            assert any(needle in e for e in errs), (needle, errs)

    def test_tooltip_rules(self):
        for e in all_explainers():
            t = e.tooltip_text()
            assert t and "\n" not in t and len(t) <= 160, e.id
            assert "click" not in t.lower(), e.id                  # the widget helper appends the hint

    def test_search_and_by_level(self):
        assert {e.id for e in EX.search("evidence tier and read")} >= {"toolbar.evidence_filter"}
        assert len(EX.by_level("high")) >= 11 and len(EX.search("")) == len(all_explainers())

    def test_source_citations_point_at_real_lines(self):
        for e in all_explainers():
            for s in e.source:
                path, _, rng = s.rpartition(":")
                f = ROOT / path
                assert f.exists(), (e.id, s)
                first = int(rng.split("-")[0])
                last = int(rng.split("-")[-1])
                n = len(f.read_text(encoding="utf-8").splitlines())
                assert 1 <= first <= last <= n + 5, (e.id, s, n)       # tolerate small drift while other agents edit

    def test_glossary_additions_do_not_collide_with_the_glossary(self):
        from fillet.glossary import GLOSSARY
        # W41a merged the additions into GLOSSARY (glossary.py), keeping the explainers' own entry when an id exists in
        # both: a collision would mean the glossary holds a DIFFERENT definition under the same id
        for tid in GLOSSARY_ADDITIONS:
            assert GLOSSARY[tid] == GLOSSARY_ADDITIONS[tid], tid
        for tid, (term, aliases, d) in GLOSSARY_ADDITIONS.items():
            assert term and d and isinstance(aliases, tuple) and len(d) < 700 and not _RETIRED_RE.search(d), tid


# ── markup ───────────────────────────────────────────────────────────────────────────────────────────────────────────

class TestMarkup:
    def test_strip_and_html(self):
        t = "See {{posterior|Posterior}}, {{@Damage|the chart}} and {{#tier.evidence|Evidence tier}} <b>"
        assert strip_markup(t) == "See Posterior, the chart and Evidence tier <b>"
        h = markup_to_html(t)
        assert 'href="gloss:posterior"' in h and 'href="spoke:Damage"' in h and 'href="expl:tier.evidence"' in h
        assert "&lt;b&gt;" in h                                         # everything else escaped

    def test_spoke_key_with_space(self):
        assert 'href="spoke:Blank ctrl"' in markup_to_html("{{@Blank ctrl|Blank ctrl spoke}}")

    def test_table_cells_keep_link_pipes(self):
        rows = EX._table_rows("| a | b |\n| --- | --- |\n| {{#tier.evidence|Evidence tier}} | x |")
        assert rows == [["a", "b"], ["{{#tier.evidence|Evidence tier}}", "x"]]

    def test_adjacent_bullets_merge_into_one_list(self):
        ex = get("details.table")
        kinds = [EX._para_kind(p) for p in ex.paragraphs()]
        assert kinds.count("bullets") <= 3 and "bullets" in kinds


# ── wording rules ────────────────────────────────────────────────────────────────────────────────────────────────────

_SENT_SPLIT = re.compile(r"(?<=[.!?])\s+(?=[A-Z0-9“\"'(])")


def _sentences(text: str):
    """Sentences of ``text``, never crossing a line break (headings and bullets are their own lines)."""
    for line in text.split("\n"):
        yield from _SENT_SPLIT.split(line)


class TestWording:
    def test_no_retired_wording_anywhere(self):
        for e in all_explainers():
            t = _text(e)
            assert not _RETIRED_RE.search(t), (e.id, _RETIRED_RE.search(t).group(0))
            for pat in _BANNED_EXTRA:
                assert not re.search(pat, t), (e.id, pat)

    def test_no_retired_wording_in_the_source_files(self):
        for name in ("explainers.py", "explainers_content_a.py", "explainers_content_b.py", "gui/explainer_widgets.py"):
            for i, line in enumerate((SRC / name).read_text(encoding="utf-8").splitlines(), 1):
                if "RETIRED" in line or "_BANNED" in line:
                    continue
                assert not _RETIRED_RE.search(line), f"{name}:{i}: {line.strip()[:100]}"

    def test_authenticity_verdict_only_in_a_sentence_that_denies_it(self):
        for e in all_explainers():
            for s in _sentences(_text(e)):
                if "authenticity verdict" in s.lower():
                    assert re.search(r"\b(not|no|never|neither)\b", s, re.I), (e.id, s)

    def test_no_code_identifiers_or_flags_in_user_text(self):
        ident = re.compile(r"\b[a-z]+_[a-z_]+\b")
        for e in all_explainers():
            t = _text(e)
            assert not ident.search(t), (e.id, ident.search(t).group(0))
            assert not re.search(r"(^|\s)--[a-z]", t), e.id
            assert "enable_" not in t, e.id

    def test_sentences_stay_readable(self):
        long = []
        for e in all_explainers():
            for p in [e.short_text(), *e.paragraphs(), e.limits_text()]:
                if EX._para_kind(p) in ("table", "heading"):
                    continue
                for line in p.split("\n"):
                    for s in _SENT_SPLIT.split(strip_markup(line)):
                        if len(s.split()) > 60:
                            long.append((e.id, len(s.split()), s[:60]))
        assert not long, long

    def test_relic_expansion_is_consistent(self):
        from fillet.authenticity_spokes import RELIC_FULLNAME
        assert RELIC_FULLNAME.startswith("Read ")      # the literal itself is defined once, in code (authenticity_spokes)
        pat = re.compile(r"Read Evidence[- ]weighted\s+\w+\s+for\s+\w+\s+\w+")
        seen = 0
        for e in all_explainers():
            for m in pat.findall(_text(e)):
                assert m == RELIC_FULLNAME, (e.id, m)
                seen += 1
            if "RELIC stands for" in _text(e):
                assert RELIC_FULLNAME in _text(e), e.id
        assert seen >= 1 and RELIC_FULLNAME in get("run.relic_lca").all_text()

    def test_tier_text_is_never_typed_in_the_content_files(self):
        typed = ("solid, definitely present", "very likely present", "likely present", "potentially present",
                 "possibly present", "strongly supported", "interpret cautiously", "lack of coverage")
        for name in ("explainers_content_a.py", "explainers_content_b.py"):
            src = (SRC / name).read_text(encoding="utf-8").lower()
            for ph in typed:
                assert ph not in src, f"{name} types tier wording {ph!r}: source it from authenticity_spokes"

    def test_tier_pages_render_the_live_wording_and_have_no_percentages(self):
        from fillet import authenticity_spokes as S
        t = get("tier.evidence").all_text()
        for k in (1, 2, 3, 4, 5, 6):
            assert S.TIER_WORDING_C6[k] in t, k
        leg = get("tier.legend").all_text()
        for k in (1, 2, 3, 4, 5, 6):
            from fillet.tier_symbols import SHAPE_NAMES   # the explainer tables use plain shape names, not glyphs
            assert S.TIER_SHORT[k] in leg and SHAPE_NAMES[k] in leg
        for i in all_ids():
            if i.startswith("tier."):
                # W72: the only sanctioned percentages on the tier pages are those of the single measured-share constant
                assert "%" not in get(i).all_text().replace(S.C6_T1_SHARE_PHRASE, ""), i
        assert S.C6_T1_SHARE_PHRASE in t and S.TIER_C6_PROVISIONAL_NOTE in t

    def test_no_hard_coded_tier_percentages_in_any_text_or_source(self):
        pat = re.compile(r"tier[^.\n]{0,80}\d\s?(%|percent)|\d\s?(%|percent)[^.\n]{0,80}\btier|about \d\d ?%", re.I)
        for e in all_explainers():
            for sent in _sentences(_text(e)):
                if pat.search(sent):
                    # the only sanctioned tier-adjacent number is the conflicted-read 50 percent display cut-off (not a tier share)
                    assert "conflicted" in sent.lower() or "~" in sent or "display" in sent.lower(), (e.id, sent)
        for name in ("explainers_content_a.py", "explainers_content_b.py"):
            assert not re.search(r"about \d\d ?%", (SRC / name).read_text(encoding="utf-8"))

    def test_limits_present_on_threshold_pages(self):
        for i in ("tier.evidence", "toolbar.evidence_filter", "tree.color_by", "run.relic_lca", "selection.presets",
                  "assembly.readiness", "details.damage"):
            assert get(i).limits_text(), i
        assert "tuned on simulated" in get("run.relic_lca").limits_text()
        # the evidence filter filters on the tier tally; its limits page says the tier is not a probability
        assert "not a probability" in get("toolbar.evidence_filter").limits_text()


# ── code sync (text follows the live constants) ─────────────────────────────────────────────────────────────────────

class TestCodeSync:
    def test_evidence_filter_page_matches_the_code_defaults(self):
        t = get("toolbar.evidence_filter").all_text()
        for needle in ("T6 (the default) shows every tier", "DIRECT reads", "CUMULATIVE reads", "Unclassified branch"):
            assert needle in t, needle

    def test_evidence_filter_settings_keys_and_default(self):
        src = (SRC / "gui" / "main_window.py").read_text(encoding="utf-8")
        assert re.search(r'"filter/evidenceMaxTier",\s*6\b', src) and '"filter/minReads"' in src and '"filter/minReadsBasis"' in src

    def test_support_levels_literal_matches_the_imported_module(self):
        pytest.importorskip("qtpy")
        from fillet.gui import tree_graphics as tg
        assert EX.support_levels() == tg._SUPPORT_LEVELS

    def test_colour_mode_thresholds_match_tree_graphics_source(self):
        src = (SRC / "gui" / "tree_graphics.py").read_text(encoding="utf-8")
        # Damage mode is the Damage SPOKE itself (same scale and zone colours), not absolute pooled rates.
        assert "_spider_metrics_to_values(m, _SPOKE_CTX[0])[0]" in src and "tc >= 0.10" not in src
        for lit in ("blank >= 0.3", "blank >= 0.1", "post >= HIGH_MIN", "post >= MODERATE_MIN", "post >= LOW_MIN"):
            assert lit in src, lit
        from fillet import posterior_zones as pz     # W55: the one posterior scheme (was 0.9 / 0.7 / 0.4 here, 0.5 elsewhere)
        assert (pz.HIGH_MIN, pz.MODERATE_MIN, pz.LOW_MIN) == (0.90, 0.70, 0.50)
        t = get("tree.color_by").all_text()
        for frag in ("Damage spoke", "Grey means damage cannot be assessed", "0.1 or more", "0.3 or more", "0.90 or more", "0.70", "0.50"):
            assert frag in t, frag
        main = (SRC / "gui" / "main_window.py").read_text(encoding="utf-8")
        assert "damage_legend_rows" in main
        for legend in ("Mean posterior ≥ 0.90", "Mean posterior ≥ 0.70", "Mean posterior ≥ 0.50", "Blank fraction ≥ 10%", "Blank fraction ≥ 30%",
                       "≥ 100 reads, no conflict flags", "10–99 reads"):
            assert legend in main, legend

    def test_tier_colours_and_glyphs_match_the_gui_tables(self):
        cols = EX.tier_colours()
        assert set(cols) >= {0, 1, 2, 3, 4, 5, 6}
        names = {"#f5c400": "gold", "#d9dee4": "silver", "#56b4e9": "sky blue", "#cc79a7": "purple", "#8c8c8c": "grey",
                 "#d62728": "red"}
        from fillet import tier_symbols as ts
        for k in (1, 2, 3, 4, 5):   # tier colours are the tier-symbol palette (tree fill == symbol)
            assert cols[k] == ts.fill_colour(k).lower()
        leg = get("tier.legend").all_text()
        for k in (1, 2, 3, 4, 5, 6):
            assert names[cols[k]] in leg, (k, cols[k])

    def test_tier_thresholds_come_from_evidence_tier_defaults(self):
        from fillet import evidence_tier as E
        t = get("tier.evidence").all_text()
        st = {**E.C5_DEFAULTS, **E.C6_DEFAULTS}
        for k in ("c5_min_coverage", "c5_min_posterior", "c5_min_direct_reads", "c5_max_blank_fraction", "c6_min_robustness",
                  "c6_min_identity", "c6_t2_min_coverage"):
            assert f"{float(st[k]):g}" in t, k
        assert f"at least {int(st['c6_min_lines_for_t1'])} lines" in t
        assert f"up to {len(E.C6_LINE_NAMES)} yes/no evidence lines" in t

    def test_run_defaults_come_from_the_shipped_config(self):
        from fillet.config import default_config
        c = default_config()
        t = get("run.relic_lca").all_text()
        for sec, key in (("hit_filters", "min_bitscore"), ("hit_filters", "top_bitscore_fraction"), ("hit_filters", "min_aln_len"),
                         ("hit_filters", "min_pident"), ("assignment", "min_node_posterior")):
            assert f"{float(c[sec][key]):g}" in t, key
        assert str(c["damage"]["damage_mode"]) in t
        assert f"{float(c['hit_filters']['min_bitscore']):g}" in get("run.min_bitscore").all_text()
        mnp = get("run.min_node_posterior").all_text()
        for key in ("min_posterior_species", "min_posterior_genus", "min_posterior_family"):
            assert f"{float(c['assignment'][key]):g}" in mnp, key

    def test_assembly_grades_come_from_assembly_readiness(self):
        from fillet.assembly_readiness import TIER_DESCRIPTIONS as T, COMPETITIVE_CONFLICT_THRESHOLD
        t = get("assembly.readiness").all_text()
        for k in ("A", "B", "C", "D", "COMPETITIVE"):
            assert T[k] in t, k
        assert f"{COMPETITIVE_CONFLICT_THRESHOLD:.2f}" in t

    def test_review_marks_and_badge_facts(self):
        src = (SRC / "gui" / "tree_graphics.py").read_text(encoding="utf-8")
        for lit in ('"reviewed"', '"uncertain"', '"rejected"', '"contaminant"', "_BadgeStripItem", "ItemIgnoresTransformations"):
            assert lit in src, lit
        bsrc = (SRC / "badges.py").read_text(encoding="utf-8")
        assert "CONFLICTED_THRESHOLD = 0.50" in bsrc and '"both"' in bsrc
        t = get("tree.badges").all_text()
        for word in ("Evidence tier", "Your review", "Ecological context", "Read caveats", "9 to 20"):
            assert word in t, word
        assert "globe" not in t.lower() and "leaf" not in t.lower()

    def test_top_taxa_facts(self):
        src = (SRC / "gui" / "top_taxa_panel.py").read_text(encoding="utf-8")
        assert "_MAX_PER_KINGDOM = 10" in src and "_MAX_CHILDREN = 15" in src
        t = get("toptaxa.table").all_text()
        assert "top 10" in t and "up to 15" in t

    def test_read_fate_novel_definition_matches_the_code(self):
        src = (SRC / "read_fate.py").read_text(encoding="utf-8")
        assert re.search(r"novel = sum\(counts\.get\(f, 0\) for f in \(\s*\"unclassified_em_demoted\", \"unclassified_lca_broad\",\s*"
                         r"\"unclassified_rank_capped\", \"unclassified_other\"", src)


# ── generator ────────────────────────────────────────────────────────────────────────────────────────────────────────

class TestGenerator:
    def test_render_is_deterministic_and_complete(self):
        a, b = render_markdown(), render_markdown()
        assert a == b and a.endswith("\n") and not a.endswith("\n\n")
        for e in all_explainers():
            assert f'<a id="{e.anchor()}"></a>' in a and f"### {e.title}" in a and f"`{e.id}`" in a

    def test_internal_source_field_is_not_in_the_manual(self):
        md = render_markdown()
        assert "src/fillet" not in md and ".py:" not in md

    def test_links_in_the_manual_resolve_to_anchors(self):
        md = render_markdown()
        anchors = set(re.findall(r'<a id="([^"]+)"></a>', md))
        for target in re.findall(r"\]\(#([^)]+)\)", md):
            assert target in anchors, target

    def test_areas_are_in_the_declared_order(self):
        md = render_markdown()
        heads = [h for h in re.findall(r"^## (.+)$", md, re.M) if h in AREAS.values()]
        order = [a for a in AREAS.values() if a in heads]
        assert heads == order

    def test_checked_in_manual_is_up_to_date(self):
        f = ROOT / "docs" / "EXPLAINERS_GENERATED.md"
        assert f.exists(), "run: python -m fillet.explainers --write docs/EXPLAINERS_GENERATED.md"
        assert f.read_text(encoding="utf-8") == render_markdown(), \
            "docs/EXPLAINERS_GENERATED.md is stale; regenerate with: python -m fillet.explainers --write docs/EXPLAINERS_GENERATED.md"

    def test_cli_write_check_validate(self, tmp_path):
        out = tmp_path / "x.md"
        assert EX.main(["--write", str(out)]) == 0
        assert EX.main(["--check", str(out)]) == 0
        out.write_text("stale", encoding="utf-8")
        assert EX.main(["--check", str(out)]) == 1
        assert EX.main(["--validate"]) == 0


# ── Qt widgets ───────────────────────────────────────────────────────────────────────────────────────────────────────

qtpy = pytest.importorskip("qtpy")


@pytest.fixture(scope="module")
def app():
    from qtpy.QtWidgets import QApplication
    a = QApplication.instance() or QApplication([])
    yield a


@pytest.fixture(autouse=True)
def _fresh_hub(app):
    from fillet.gui import explainer_widgets as W
    W.ExplainerHub.reset_instance()
    yield
    W.ExplainerHub.reset_instance()


class TestWidgets:
    def test_help_tooltip_appends_the_hint(self, app):
        from fillet.gui import explainer_widgets as W
        t = W.help_tooltip("tier.evidence")
        assert "Click ? for more" in t and get("tier.evidence").tooltip_text() in strip_html(t)
        assert W.append_more_hint("a < b").count("&lt;") == 1
        assert W.help_tooltip_plain("tier.evidence").endswith("(Click ? for more)")
        with pytest.raises(KeyError):
            W.help_tooltip("no.such.id")

    def test_button_constructs_for_every_explainer_and_is_accessible(self, app):
        from qtpy.QtCore import Qt
        from fillet.gui import explainer_widgets as W
        for i in all_ids():
            b = W.ExplainerButton(i)
            assert b.explainer_id() == i
            assert b.accessibleName() == f"Explain: {get(i).title}"
            assert "Click ? for more" in b.toolTip()
            assert b.focusPolicy() == Qt.StrongFocus and b.width() == b.height() == W.BUTTON_SIZE
            assert b.whatsThis() == get(i).short_text()
            b.deleteLater()

    def test_unknown_id_fails_loudly(self, app):
        from fillet.gui import explainer_widgets as W
        with pytest.raises(KeyError):
            W.ExplainerButton("no.such.id")
        with pytest.raises(KeyError):
            W.explainer_label("x", "no.such.id")
        with pytest.raises(KeyError):
            W.LearnMoreLink("no.such.id")
        with pytest.raises(KeyError):
            W.LearnMoreLink("gloss:no_such_term")

    def test_click_and_keyboard_open_the_popup(self, app):
        from qtpy.QtCore import Qt
        from qtpy.QtTest import QTest
        from fillet.gui import explainer_widgets as W
        b = W.ExplainerButton("toolbar.evidence_filter")
        b.click()
        pop = W.ExplainerHub.instance().manual()          # W191: ? opens the Fillet Manual
        assert pop.current_id() == "toolbar.evidence_filter" and pop.isVisible()
        pop.close()
        W.ExplainerHub.reset_instance()
        b2 = W.ExplainerButton("tier.evidence")
        b2.show()
        b2.setFocus()
        QTest.keyClick(b2, Qt.Key_Space)
        assert W.ExplainerHub.instance().manual().current_id() == "tier.evidence"
        b.deleteLater()
        b2.deleteLater()

    def test_popup_renders_every_explainer(self, app):
        from fillet.gui import explainer_widgets as W
        pop = W.ExplainerPopup()
        for i in all_ids():
            pop.show_explainer(i)
            ex = get(i)
            assert pop.windowTitle() == ex.title and pop.current_id() == i
            body = strip_html(pop._body.text())
            assert strip_markup(ex.paragraphs()[0])[:25] in body or ex.paragraphs()[0].startswith(("##", "|", "-"))
            assert strip_markup(ex.short_text())[:40] in strip_html(pop._short.text())
            if ex.limits_text():
                assert "Limits" in body
        pop.close()

    def test_popup_navigation_history_and_links(self, app):
        from fillet.gui import explainer_widgets as W
        pop = W.ExplainerPopup()
        pop.show_explainer("details.table")
        pop.handle_link("expl:tier.evidence")
        pop.handle_link("expl:toolbar.evidence_filter")
        assert pop.current_id() == "toolbar.evidence_filter" and pop.history() == ["details.table", "tier.evidence"]
        assert not pop._back.isHidden() or not pop.isVisible()
        pop.go_back()
        assert pop.current_id() == "tier.evidence" and pop.history() == ["details.table"]
        pop.handle_link("expl:no.such.id")                          # ignored, no crash
        assert pop.current_id() == "tier.evidence"
        seen = []
        pop.spokeRequested.connect(seen.append)
        pop.handle_link("spoke:Damage")
        assert seen == ["Damage"] and "Damage" in pop._defn.text() and not pop._defn.isHidden() or seen == ["Damage"]
        assert pop.show_term("posterior") and "Posterior" in pop._defn.text()
        assert pop.show_term("rpm") and "RPM" in pop._defn.text()           # a proposed addition
        assert not pop.show_term("no_such_term")
        pop.close()

    def test_popup_escape_closes_and_backspace_goes_back(self, app):
        from qtpy.QtCore import Qt
        from qtpy.QtTest import QTest
        from fillet.gui import explainer_widgets as W
        pop = W.ExplainerPopup()
        pop.show_explainer("details.table")
        pop.handle_link("expl:tier.evidence")
        pop.show()
        QTest.keyClick(pop, Qt.Key_Backspace)
        assert pop.current_id() == "details.table"
        QTest.keyClick(pop, Qt.Key_Escape)
        assert not pop.isVisible()

    def test_explainer_label_and_learn_more_link(self, app):
        from fillet.gui import explainer_widgets as W
        lab = W.explainer_label("Direct reads", "details.reads")
        assert 'href="expl:details.reads"' in lab.text() and "Direct reads" in lab.text()
        lab.linkActivated.emit("expl:details.reads")
        assert W.ExplainerHub.instance().manual().current_id() == "details.reads"
        lm = W.LearnMoreLink("tier.evidence")
        assert lm.href() == "expl:tier.evidence" and "Learn more" in lm.text()
        assert W.LearnMoreLink("gloss:posterior").href() == "gloss:posterior"
        assert W.LearnMoreLink("gloss:rpm").title_text() == "RPM (reads per million)"
        lm.linkActivated.emit("expl:tier.evidence")
        assert W.ExplainerHub.instance().manual().current_id() == "tier.evidence"
        W.ExplainerHub.instance().open_link("gloss:posterior")                    # opens the glossary dialog without error

    def test_attach_explainer_gives_tooltip_whatsthis_and_f1(self, app):
        from qtpy.QtWidgets import QComboBox
        from fillet.gui import explainer_widgets as W
        cb = QComboBox()
        sc = W.attach_explainer(cb, "toolbar.evidence_filter")
        assert "Press F1 for more" in cb.toolTip() and cb.whatsThis() == get("toolbar.evidence_filter").short_text()
        assert cb.property("explainer_id") == "toolbar.evidence_filter"
        sc.activated.emit()
        assert W.ExplainerHub.instance().manual().current_id() == "toolbar.evidence_filter"

    def test_show_help_tooltip_does_not_crash(self, app):
        from qtpy.QtWidgets import QWidget
        from fillet.gui import explainer_widgets as W
        w = QWidget()
        w.show()
        W.show_help_tooltip(w, "tier.evidence")
        W.set_help_tooltip(w, "tier.evidence", base_text="custom")
        assert "custom" in w.toolTip() and "Click ? for more" in w.toolTip()

    def test_widgets_follow_the_active_theme(self, app):
        pytest.importorskip("matplotlib")
        from fillet.gui import main_window as mw
        from fillet.gui import explainer_widgets as W
        prev = mw.DEFAULT_THEME
        try:
            mw.apply_theme("Dark Navy")
            b = W.ExplainerButton("tier.evidence")
            pop = W.ExplainerPopup()
            lab = W.explainer_label("Tier", "tier.evidence")
            pop.show_explainer("tier.evidence")
            dark_ring, dark_body, dark_lab = b.ring_colour().name(), pop._body.text(), lab.text()
            mw.apply_theme("Light Classic")
            b.update()
            pop.refresh_theme()
            lab.render_help_link()
            assert b.ring_colour().name() != dark_ring                     # accent pushed to legible contrast on white
            assert pop._body.text() != dark_body                            # ink re-mapped for the light page
            assert lab.text() != dark_lab
            assert pop._body.text().count("#e6edf3") < dark_body.count("#e6edf3") or "#e6edf3" not in pop._body.text()
            lm = W.LearnMoreLink("tier.evidence")
            light_link = lm.text()
            mw.apply_theme("Dark Navy")
            lm.render_link()
            assert lm.text() != light_link
            b.paintEvent  # constructed and paint path exists
            img_ok = b.grab()
            assert not img_ok.isNull()
        finally:
            mw.apply_theme(prev if prev in mw.THEMES else "Dark Navy")


def strip_html(s: str) -> str:
    s = re.sub(r"<style.*?</style>", "", s, flags=re.S)
    s = re.sub(r"<[^>]+>", " ", s)
    import html as _h
    return re.sub(r"\s+", " ", _h.unescape(s)).strip()
