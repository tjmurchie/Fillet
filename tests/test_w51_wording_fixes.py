"""W51 (2026-11-26): the corrected explainer statements from the W48 accuracy audit (M1, M2, M3, M5, M6, M7, M8).

Each test asserts the CORRECTED claim against the code it describes, so the wording cannot drift back."""
from __future__ import annotations

import re

import pytest

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E
from fillet import explainers, relic_overview


def _text(eid: str) -> str:
    return explainers.get(eid).all_text()


class TestM2M3TierDamageGate:
    def test_page_no_longer_says_missing_measurement_never_held_against(self):
        t = _text("tier.evidence")
        assert "a missing measurement is never held against a taxon" not in t
        assert "The one exception is damage" in t
        assert "cannot reach tier 1" in t

    def test_legend_text_states_the_damage_exception(self):
        t = S.tier_legend_text("c6")
        assert "damage that cannot be judged caps the tier instead" in t
        assert "A line that cannot be assessed is left out, never held against the taxon." not in t

    def test_damage_gate_caps_match_the_code(self):
        t = _text("tier.evidence")
        st = {**E.C5_DEFAULTS, **E.C6_DEFAULTS}
        assert int(st["c5_cap_inconclusive"]) == 3 and int(st["c5_cap_undamaged_library"]) == 2
        assert "inconclusive or mixed, at 3" in t
        assert "older version that stored no per-position damage counts" in t
        assert "the cap is 2" in t

    def test_code_agrees_inconclusive_caps_at_3_in_any_library(self):
        # the claim on the page: an 'inconclusive' damage state is capped at 3 whatever the library
        for udg in (None, "none"):
            ctx = S.make_context(udg_treatment=udg)
            m = {}
            # state inconclusive/mixed is decided before the library is consulted in damage_line
            for state in ("inconclusive", "mixed"):
                orig = S.a_damage_component
                try:
                    S.a_damage_component = lambda _m, _c, _s=state: (float("nan"), _s, {})
                    met, cap, st = E.damage_line(m, ctx, {**E.C5_DEFAULTS, **E.C6_DEFAULTS})
                finally:
                    S.a_damage_component = orig
                assert met is None and cap == 3 and st == state


class TestM5MinDamageTooltip:
    def test_tooltip_retracts_the_005_010_rule(self):
        from pathlib import Path
        src = Path(S.__file__).parent.joinpath("gui", "main_window.py").read_text(encoding="utf-8")
        assert "Use 0.05–0.10 to show only taxa with detectable aDNA damage" not in src
        assert "There is no universal cut-off for ancient DNA" in src


class TestM6NoUnsupportedTuningClaim:
    @pytest.mark.parametrize("eid", ["toolbar.min_support", "selection.presets", "tree.color_by"])
    def test_pages_do_not_claim_tuning_on_simulated_libraries(self, eid):
        t = _text(eid)
        assert "tuned on simulated" not in t
        assert "set on simulated and test data" not in t

    def test_min_support_says_hand_chosen(self):
        assert "chosen by hand" in _text("toolbar.min_support")
        assert "not been calibrated" in _text("toolbar.min_support")

    def test_tier_threshold_calibration_statement_is_kept(self):
        # the true statement (tier thresholds calibrated on simulated data) stays
        assert "simulated" in _text("tier.evidence")


class TestM7DamageSpokeDoc:
    def test_doc_matches_the_knots(self):
        knots = dict(S.DMG_KNOTS["whole_read"])
        assert knots[0.05] == 0.8 and knots[0.15] == 1.0
        d = S.SPOKE_DOCS["Damage"]
        assert ">= 5% excess (whole-read alignment) fills it" not in d
        assert "5% excess (whole-read alignment) reaches green (0.8) and 15% fills the wedge" in d


class TestM8OverviewDefaultScheme:
    def test_module_default_is_the_shipped_scheme(self):
        assert relic_overview.DEFAULT_TIER_SCHEME == E.DEFAULT_TIER_SCHEME == "c6"

    def test_none_describes_c6_and_legacy_stays_selectable(self):
        none_txt = "\n".join(relic_overview.tier_explanation_text(None))
        assert none_txt == "\n".join(relic_overview.tier_explanation_text("c6"))
        assert "T1 to T6" in none_txt and "T0 to T5" not in none_txt
        legacy = "\n".join(relic_overview.tier_explanation_text("legacy"))
        assert "T0 to T5" in legacy

    def test_overview_text_has_no_older_coarser_tally_for_c6(self):
        plain = relic_overview.overview_plain_text(None)
        assert "older, coarser tally" not in plain
        assert "the evidence tier: a separate yes/no tally" in plain
        assert "older, coarser summary" not in plain      # the legacy paragraph is not shown for the default

    def test_c6_text_does_not_equate_t1_with_antiquity(self):
        assert "strongest evidence that the taxon is ancient" not in "\n".join(relic_overview.tier_explanation_text("c6"))


class TestM1OverviewDefaultWithNothingLoaded:
    def test_spider_opens_the_c6_overview_before_any_file(self):
        pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])   # keep a reference alive
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        ov = w.open_relic_overview()
        try:
            assert ov.tier_scheme() == "c6"
            html = re.sub(r"<[^>]+>", " ", ov._view.toHtml())
            assert "T1 to T6" in html
        finally:
            ov.close()


class TestNiceToHaveWording:
    def test_n4_min_damage_is_in_the_display_panel(self):
        t = _text("details.damage")
        assert "in the toolbar" not in t and "Display panel" in t

    def test_n17_relic_has_its_own_glossary_entry(self):
        from fillet import glossary
        assert glossary.find_term("relic") == "relic"
        assert "relic" not in glossary.GLOSSARY["lca"][1]

    def test_n7_bitscore_names_last(self):
        from fillet import glossary
        assert "LAST here" in glossary.GLOSSARY["bitscore"][2]

    def test_n16_c5_flag_row_quotes_the_run_numbers(self):
        from fillet import spoke_plain
        ctx = S.make_context()
        rows = spoke_plain._levels("tier", None, float("nan"), 0, "c5", ctx)
        assert any(S.flag_rule_text(ctx) in r for r in rows)
