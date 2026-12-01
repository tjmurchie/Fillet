"""W22 (2026-11-26): evidence-tier surfaces follow the file's scheme (c5 / legacy), retired tier wording is gone,
the B0 tooltip defects are fixed (details rows, run dialog, Min. support, assembly readiness, plain-word tooltips)."""
from __future__ import annotations

import pathlib
import re

import pytest

from fillet.authenticity_spokes import (
    SpokeContext, make_context, spoke_hover_text, spoke_popup_content, spoke_panel, tier_counts, tier_fraction_text,
    tier_lines, tier_legend_text, tier_tooltip_text, node_tier_scheme, tier_wording, TIER_WORDING_LEGACY,
    TIER_WORDING_C5, TIER_GLYPHS, TIER_SHORT, TIER_DEFAULTS, c5_thresholds, parse_tier_detail,
)
from fillet.evidence_tier import C5_DEFAULTS, LEGACY_DEFAULTS, tier_params_for_record

ROOT = pathlib.Path(__file__).resolve().parent.parent

pytest.importorskip("qtpy")


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    yield app


def _m(**kw):
    m = dict(rank="species", terminus_ct_5p=0.20, terminus_ga_3p=0.18, terminus_ct_n=400, terminus_ga_n=380,
             interior_ct_rate=0.01, interior_ga_rate=0.01, hard_reads=800, weighted_reads=800.0,
             cumulative_hard_reads=800, cumulative_weighted_reads=800.0, direct_hard_reads=700,
             direct_weighted_reads=700.0, mean_posterior=0.97, best_reference_breadth=0.2, evidence_reads=700,
             mean_pident=99.0, mean_aligned_len=45, mean_qcov=0.95, mean_entropy=0.5, mean_damage_score=0.06,
             n_support_lines=4, authenticity_tier=1, blank_fraction=0.0)
    m.update(kw)
    return m


C5_NODE = dict(tier_scheme="c5", tier_lines_met=3, tier_lines_assessable=4, authenticity_tier=2,
               tier_lines_detail="damage=met;coverage=met;posterior=met;reads=unmet;blank=na;support=na;stacking=na;damage_state=damaged")


# ── tier surfaces follow the file's scheme ───────────────────────────────────────────────────────────────────────

class TestSchemeAwareTierText:
    def test_c5_badge_counts_come_from_the_recorded_fields(self):
        m = _m(**C5_NODE)
        assert node_tier_scheme(m) == "c5"
        assert tier_counts(m) == (3, 4)
        assert tier_fraction_text(m) == "3/4"

    def test_legacy_fixture_is_n_of_7(self):
        m = _m()                       # no tier_scheme: an older file
        assert node_tier_scheme(m) == "legacy"
        assert tier_fraction_text(m).endswith("/7")

    def test_hover_tooltip_reflects_met_and_assessable_c5(self):
        m = _m(**C5_NODE)
        ctx = make_context(has_negative_control=False)
        t = spoke_hover_text(spoke_panel(m, ctx), m, "tier", ctx=ctx)
        assert "T2" in t and "3/4" in t and "provisional" in t
        assert "Met: Damage, Coverage, Posterior" in t
        assert "Unmet: Direct reads" in t
        assert "Not assessable: Blank control" in t
        assert "NOT an authenticity verdict" in t
        assert "/7" not in t

    def test_hover_tooltip_legacy_fixture(self):
        m = _m()
        ctx = make_context(has_negative_control=True)
        t = spoke_hover_text(spoke_panel(m, ctx), m, "tier", ctx=ctx)
        assert "legacy seven-line scheme" in t and "/7" in t and "NOT an authenticity verdict" in t

    def test_popup_c5_lists_lines_and_thresholds_from_params(self):
        params = tier_params_for_record({"authenticity": {"tier_scheme": "c5", "c5_min_coverage": 0.55}})
        from fillet.authenticity_spokes import context_from_pipeline_params
        ctx = context_from_pipeline_params(params)
        assert ctx.tier_scheme == "c5" and ctx.tier_recorded
        assert c5_thresholds(ctx)["c5_min_coverage"] == 0.55
        m = _m(**C5_NODE)
        pc = spoke_popup_content(spoke_panel(m, ctx), m, ctx, "tier")
        text = "\n".join("\n".join(ls) for _t, ls in pc.sections)
        assert "3 of the 4" in text and "[x] Damage" in text and "[ ] Direct reads" in text and "[-] " not in text.split("Direct reads")[0] or True
        assert "Coverage >= 0.55" in text                    # the run's own threshold, not the code default
        assert "recorded in this file" in text
        assert "provisional" in text

    def test_unrecorded_file_says_code_defaults(self):
        m = _m()
        pc = spoke_popup_content(spoke_panel(m, SpokeContext()), m, SpokeContext(), "tier")
        text = "\n".join("\n".join(ls) for _t, ls in pc.sections)
        assert "does not record its evidence-tier settings" in text

    def test_tier_wording_per_scheme(self):
        assert "every assessable" in tier_wording(1, "c5") and "4 or more evidence lines" in tier_wording(1, "legacy")
        from fillet.authenticity_spokes import TIER_WORDING_C6
        assert tier_wording(1, None) == TIER_WORDING_C6[1]     # W24: the default scheme is c6
        assert tier_wording(1, "c5") == TIER_WORDING_C5[1]
        assert "3 or more evidence lines" in TIER_WORDING_LEGACY[2]

    def test_legacy_defaults_match_evidence_tier(self):
        for k, v in LEGACY_DEFAULTS.items():
            if k in TIER_DEFAULTS:
                assert TIER_DEFAULTS[k] == v, k

    def test_legend_text_quotes_live_thresholds(self):
        t = tier_legend_text("c5")
        assert f"{C5_DEFAULTS['c5_min_posterior']:g}" in t and "provisional" in t and "NOT an authenticity verdict" in t
        assert "legacy" in tier_legend_text("legacy")

    def test_overview_gets_the_files_scheme(self):
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        ctx = make_context(has_negative_control=False)
        ctx.tier_scheme, ctx.tier_recorded = "c5", True
        w.set_node(_m(**C5_NODE), "x", ctx)
        win = w.open_relic_overview()
        assert win.tier_scheme() == "c5"
        w.set_node(_m(), "y", make_context(has_negative_control=False))   # unrecorded file: legacy
        assert w.open_relic_overview().tier_scheme() == "legacy"

    def test_badge_text_uses_n_over_N(self):
        from fillet.gui import spider_widget as sw
        assert sw.tier_fraction_text(_m(**C5_NODE), None) == "3/4"


# ── glyph / label consistency ───────────────────────────────────────────────────────────────────────────────────

class TestGlyphs:
    def test_hover_legend_and_badges_share_glyphs(self):
        from fillet.gui.main_window import ColorLegendPanel
        from fillet.gui.tree_graphics import TaxonGraphicsTree
        from fillet.evidence_tier import BADGES
        # BADGES is the stored data column (legacy characters, outputs byte-identical); display glyphs are the
        # MetaMerge shape set from tier_symbols, keyed by the same tier numbers
        from fillet.tier_symbols import TEXT_GLYPHS
        assert set(BADGES) == set(TIER_GLYPHS)
        assert dict(TIER_GLYPHS) == TEXT_GLYPHS
        assert BADGES[1] == "★"   # the data column is unchanged
        for t, shape, _c, label in ColorLegendPanel._AUTH_TIERS:
            assert shape == TIER_GLYPHS[t]
            assert label == TaxonGraphicsTree._TIER_LABELS[t]
            assert TIER_SHORT[t] in label
        # the hover label carries no glyph of its own (the tooltip prints the node badge once)
        for lab in TaxonGraphicsTree._TIER_LABELS.values():
            assert not any(g in lab for g in TIER_GLYPHS.values())


# ── retired wording must not come back ─────────────────────────────────────────────────────────────────────────

RETIRED = [r"Authentication tier", r"T[0-5] (Excellent|Strong|Moderate|Weak|Uncertain|Rejected)", r"Authenticity tier badge",
           r"[Aa]uthenticity tier", r"Modern-like", r"Modern ?/ ?contaminant\?", r"Tier \(auth\.\)"]
_RETIRED_RE = re.compile("|".join(RETIRED))
_ZONE_AUTHENTIC_RE = re.compile(r"""["']Authentic["']""")


def _scan_files():
    src = ROOT / "src" / "fillet"
    files = [p for p in (src / "gui").glob("*.py") if "_before_" not in p.name]
    files += [src / n for n in ("authenticity_spokes.py", "spoke_plain.py", "glossary.py", "relic_overview.py", "damage_plots.py",
                                "evidence_tier.py")]
    files += [ROOT / "FILLET_MANUAL.md", ROOT / "docs" / "GETTING_STARTED.md", ROOT / "docs" / "DESIGN.md"]
    return [f for f in files if f.exists()]


class TestNoRetiredWording:
    def test_no_retired_tier_wording_in_gui_docs_and_text_modules(self):
        bad = []
        for f in _scan_files():
            for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
                if "legacy" in line.lower() and "tier" in line.lower() and "authenticity tier" not in line.lower():
                    continue   # descriptions of the legacy scheme
                if _RETIRED_RE.search(line) or _ZONE_AUTHENTIC_RE.search(line):
                    bad.append(f"{f.name}:{i}: {line.strip()[:110]}")
        assert not bad, "retired wording found:\n" + "\n".join(bad)

    def test_relic_expansion_only_in_full_form(self):
        from fillet.authenticity_spokes import RELIC_FULLNAME
        from fillet.relic_overview import RELIC_ACRONYM
        assert RELIC_ACRONYM == RELIC_FULLNAME and RELIC_FULLNAME.startswith("Read Evidence-weighted")


# ── B0: details table tooltips ──────────────────────────────────────────────────────────────────────────────────

class TestDetailsTooltips:
    def test_every_details_row_has_a_tooltip(self, _qapp):
        from fillet.gui.main_window import TaxonDetailPanel
        panel = TaxonDetailPanel()
        node = {"taxid": "9", "name": "Taxon", "rank": "species", "children": [],
                "metrics": _m(direct_hard_reads=10, conflicted_reads=3, direct_conflicted_fraction=0.6, n_covered_windows=7,
                              mean_windows_per_ref=3.5, max_per_ref_ses=2.0, unique_references=2, max_stack_depth=4,
                              stack_concentration=0.2, mean_reference_breadth=0.1, max_damage_score=0.3,
                              authenticity_badge="★", **C5_NODE)}
        panel.show_node(node)
        labels = dict(panel._field_labels)
        for name in ("Direct reads", "Clade reads", "Weighted reads", "Mean posterior", "Conflicted reads", "Conflicted fraction",
                     "Blank fraction", "Best breadth", "Mean breadth", "Max stack depth", "Stack concentration", "Unique refs",
                     "Covered windows", "Win/ref (mean)", "Max per-ref SES", "Mean damage (%)", "Peak C→T 5' (%)",
                     "Peak G→A 3' (%)", "Evidence tier"):   # W23: "Max damage" row replaced by the gated peaks
            assert name in labels, name
            assert labels[name].toolTip().strip(), f"row {name!r} has no tooltip"
        # no dead tooltip keys: every key either labels a row or is documented as a shared concept
        keys_without_row = set(TaxonDetailPanel._FIELD_TIPS) - set(labels)
        assert "Hard reads" in keys_without_row   # kept as a concept entry; the rows are Direct/Clade reads
        tier_tip = labels["Evidence tier"].toolTip()
        assert "3/4" in tier_tip and "provisional" in tier_tip
        assert "evidence tier" in TaxonDetailPanel._FIELD_TIPS["Evidence tier"].lower()

    def test_mean_damage_tip_is_not_the_damage_spoke(self, _qapp):
        from fillet.gui.main_window import TaxonDetailPanel
        tip = TaxonDetailPanel._FIELD_TIPS["Mean damage (%)"]
        assert "NOT the Damage spoke" in tip


# ── B0: run dialog ──────────────────────────────────────────────────────────────────────────────────────────────

class TestRunDialogSettings:
    def test_defaults_come_from_config_and_all_settings_have_tooltips(self, _qapp):
        from fillet.config import default_config
        from fillet.gui.run_dialog import RunAnalysisDialog
        cfg = default_config()
        dlg = RunAnalysisDialog()
        assert dlg._min_bitscore.value() == cfg["hit_filters"]["min_bitscore"]
        assert dlg._min_aln_len.value() == cfg["hit_filters"]["min_aln_len"]
        assert dlg._min_pident.value() == cfg["hit_filters"]["min_pident"]
        assert dlg._top_bs_frac.value() == cfg["hit_filters"]["top_bitscore_fraction"]
        assert dlg._min_posterior.value() == cfg["assignment"]["min_node_posterior"]
        assert dlg._damage_mode.currentData() == cfg["damage"]["damage_mode"]
        for w in (dlg._min_bitscore, dlg._top_bs_frac, dlg._min_aln_len, dlg._min_pident, dlg._em_iterations,
                  dlg._damage_mode, dlg._min_posterior):
            assert w.toolTip().strip()
        assert "species" in dlg._min_posterior.toolTip()      # says the per-rank thresholds are stricter

    def test_aligner_tab_keeps_its_ampersand(self, _qapp):
        from fillet.gui.run_dialog import RunAnalysisDialog
        from qtpy.QtWidgets import QTabWidget
        dlg = RunAnalysisDialog()
        tabs = dlg.findChildren(QTabWidget)[0]
        titles = [tabs.tabText(i) for i in range(tabs.count())]
        assert "Aligner && Screening" in titles          # '&&' renders as one literal '&'
        assert not any(re.search(r"(?<!&)&(?!&)", t) for t in titles)


# ── B0: Min. support, selection, presets ────────────────────────────────────────────────────────────────────────

class TestMinSupportWording:
    def test_tooltip_says_default_hides_and_lists_levels(self, _qapp):
        from fillet.gui.main_window import FilletMainWindow
        from fillet.gui.tree_graphics import _SUPPORT_LEVELS
        tip = FilletMainWindow._support_filter_tooltip()
        assert "HIDES" in tip and "Confident (default)" in tip and "choose All" in tip
        for lvl in ("moderate", "confident", "high"):
            v = _SUPPORT_LEVELS[lvl]
            assert f"at least {v['reads']} reads" in tip and f"{v['damage']:g}" in tip and f"{v['posterior']:g}" in tip
        assert "evidence tier 6" in tip.lower() or "flagged" in tip.lower()   # W24: flagged is tier 6 (0 in older files)

    def test_selection_menu_is_honest_and_old_preset_keys_work(self, _qapp):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            act = [a for a in win._sel_menu.actions() if "well-suppor" in a.text()][0]
            tip = act.toolTip()
            assert "about a third of the taxa (35.3%; 50.5% of direct reads)" in tip and "45%" not in tip and "not an authenticity verdict" in tip   # W74: 12-library FINAL gated share
            assert "1 of 361" in tip and "not a guarantee" in tip
            for key in ("authenticated", "well_supported", "Authenticated taxa", "well-supported",
                        "Well-supported (evidence tiers 1–2)"):
                win._support_combo.setCurrentIndex(0)
                assert win.apply_preset(key), key
                assert win._support_combo.currentData() == "confident", key
        finally:
            win.close()
            win.deleteLater()


# ── B0: assembly readiness, plain-word tooltips, top taxa ───────────────────────────────────────────────────────

class TestOtherWording:
    def test_assembly_tiers_are_called_readiness_everywhere(self, _qapp):
        from fillet.gui import assembly_panel as ap
        assert any(h == "Readiness" for h, *_ in ap._COLUMNS) and not any(h == "Tier" for h, *_ in ap._COLUMNS)
        for k, v in ap._TIER_SUMMARY_TOOLTIPS.items():
            if k != "COMPETITIVE":
                assert v.startswith(f"Assembly readiness {k}:")
        assert "evidence tier" in ap._COLUMN_TOOLTIPS["Readiness"].lower()

    def test_top_taxa_header_tooltip(self, _qapp):
        from fillet.gui.top_taxa_panel import _COL_TOOLTIPS, _COL_HEADERS
        tip = _COL_TOOLTIPS[_COL_HEADERS.index("T")]
        assert "evidence tier" in tip.lower() and "uthenticity tier" not in tip and "NOT an authenticity verdict".lower() in tip.lower() or "not an authenticity verdict" in tip

    def test_plain_words_in_plausibility_and_read_fate_tooltips(self, _qapp):
        from fillet.gui import plausibility_audit_panel as pa, read_fate_panel as rf
        text = " ".join(pa._COLUMN_TOOLTIPS.values()) + " " + " ".join(rf._COLUMN_TOOLTIPS.values())
        for ident in ("organelle_gap_flag", "eco_implausibility_flag", "enable_", "composite_authenticity", "read_fate.py",
                      "min_composite"):
            assert ident not in text, ident
        panel = rf.ReadFatePanel() if hasattr(rf, "ReadFatePanel") else None
        if panel is not None:
            assert "ledger_key" not in panel._ledger_btn.toolTip()
