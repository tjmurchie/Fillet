"""Spider chart / RELIC display-score redesign (2026-11-25): spoke formulas, N/A
states, geometric-mean aggregation, run-context fallbacks, PDF/GUI parity,
SPOKE_DOCS single source, stored new fields, and gate invariance (display-only).

Spoke order: [Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity].
"""
from __future__ import annotations

import dataclasses
import json
import math
import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet.authenticity_spokes import (
    SPOKE_DOCS, SPOKE_NAMES, RELIC_WEIGHTS, SpokeContext, context_from_fillet_connection,
    context_from_pipeline_params, gate_composite_text, make_context, metrics_to_values,
    negative_samples_from_roles, piecewise, relic_display_score, relic_score_from_metrics,
    spoke_panel, spoke_tooltip_text, zone_for as zone_name, pool_sample_metrics, SPOKE_NAMES as _SN,
)

DMG, COV, POST, RDS, BLK, ROB, IDN = range(7)


def _isnan(x):
    return isinstance(x, float) and math.isnan(x)


def _same(a, b, tol=1e-9):
    return all((_isnan(x) and _isnan(y)) or x == pytest.approx(y, abs=tol) for x, y in zip(a, b)) and len(a) == len(b)


# ── spoke formulas ───────────────────────────────────────────────────────────

class TestPosterior:
    @pytest.mark.parametrize("post,expect", [(0.80, 0.0), (0.90, 0.5), (1.0, 1.0), (0.5, 0.0)])
    def test_rescale(self, post, expect):
        assert metrics_to_values({"mean_posterior": post})[POST] == pytest.approx(expect)


class TestReads:
    @pytest.mark.parametrize("n,lo,hi", [(10, 0.20, 0.22), (1000, 0.78, 0.80), (5000, 0.999, 1.0), (50, 0.40, 0.42)])
    def test_log_scale(self, n, lo, hi):
        assert lo <= metrics_to_values({"direct_weighted_reads": n})[RDS] <= hi

    def test_cumulative_preferred_over_direct(self):
        v = metrics_to_values({"cumulative_weighted_reads": 5000, "direct_weighted_reads": 10})
        assert v[RDS] == pytest.approx(1.0)
        v2 = metrics_to_values({"weighted_reads": 5000, "direct_weighted_reads": 10})  # metrics_json name
        assert v2[RDS] == pytest.approx(1.0)

    def test_falls_back_to_direct_hard(self):
        assert metrics_to_values({"direct_hard_reads": 1000})[RDS] == pytest.approx(0.79, abs=0.01)

    def test_zero_reads_is_na(self):
        assert _isnan(metrics_to_values({})[RDS])
        assert spoke_panel({}).na_reasons["Reads"] == "no reads"

    def test_empty_metrics_give_relic_na_not_red(self):
        p = spoke_panel({})
        assert _isnan(p.relic) and p.c_text == "C —" and p.a_text == "A —"
        assert _isnan(relic_score_from_metrics({}))


class TestBlank:
    @pytest.mark.parametrize("hnc", [None, False])
    def test_na_without_blank(self, hnc):
        ctx = SpokeContext(has_negative_control=hnc)
        assert _isnan(metrics_to_values({"blank_rate_ratio": 0.0}, ctx)[BLK])

    @pytest.mark.parametrize("r,expect", [(0.0, 1.0), (0.01, 1.0), (0.1, 0.5), (1.0, 0.0), (50.0, 0.0)])
    def test_ratio_scale(self, r, expect):
        ctx = SpokeContext(has_negative_control=True)
        assert metrics_to_values({"blank_rate_ratio": r}, ctx)[BLK] == pytest.approx(expect)

    def test_na_reason_text(self):
        p = spoke_panel({})
        assert p.na_reasons["Blank ctrl"] == "no blank in run"
        assert any("Blank ctrl: N/A" in n for n in p.notes)


class TestCoverageNaN:
    def test_evidence_reads_zero_gives_nan(self):
        assert _isnan(metrics_to_values({"evidence_reads": 0, "best_reference_breadth": 0.5})[COV])


class TestDamageNAStates:
    def test_low_observation_count_labelled(self):
        p = spoke_panel({"terminus_ct_5p": 0.4, "terminus_ga_3p": 0.4, "cumulative_hard_reads": 3})
        assert _isnan(p.values[DMG]) and p.labels[DMG] == "N/A"
        assert "<20" in p.na_reasons["Damage"]

    def test_full_udg_labelled(self):
        p = spoke_panel({"terminus_ct_5p": 0.1, "terminus_ga_3p": 0.1, "cumulative_hard_reads": 999},
                        SpokeContext(udg_treatment="full"))
        assert _isnan(p.values[DMG]) and p.na_reasons["Damage"] == "full UDG"

    def test_no_alignment_strings(self):
        p = spoke_panel({"cumulative_hard_reads": 500, "terminus_ct_5p": 0.0, "terminus_ga_3p": 0.0})
        assert _isnan(p.values[DMG]) and p.na_reasons["Damage"] == "no alignment strings"

    def test_label_is_excess_percent(self):
        m = dict(terminus_ct_n=20000, terminus_ga_n=20000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                 terminus_ct_5p=0.16, terminus_ga_3p=0.16, cumulative_hard_reads=20000)
        p = spoke_panel(m)
        assert p.labels[DMG] == "15% exc."   # LB 15.7% - 1% background; unit is explicit


# ── RELIC display score ──────────────────────────────────────────────────────

class TestRelicDisplay:
    _ALL1 = [1.0] * 7

    def test_all_ones_is_one(self):
        assert relic_display_score(self._ALL1, SpokeContext(has_negative_control=True)) == pytest.approx(1.0)

    def test_one_red_spoke_lowers_ring_visibly(self):
        # undamaged library -> Damage weight 0; blank present: weights C1,R1,B1,P.5,Rob.5 = 4
        # v4: C = weighted geometric mean of Coverage, Reads (1), Posterior, Robustness (0.5); Coverage 0 -> 0.05 floor
        from fillet.authenticity_spokes import c_score
        v = [1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        assert c_score(v, None) == pytest.approx(0.05 ** (1 / 3), abs=1e-6)
        assert c_score(v, None) < 0.4

    def test_nan_spokes_are_excluded(self):
        nan = float("nan")
        a = relic_display_score([nan, 0.8, 0.8, 0.8, nan, 0.8, 0.8])
        assert a == pytest.approx(0.8)

    def test_undamaged_library_drops_damage_weight(self):
        ctx = SpokeContext(library_excess=0.0)
        low = relic_display_score([0.0, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8], ctx)
        high = relic_display_score([1.0, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8], ctx)
        assert low == pytest.approx(high)
        # but in a damaged library a red Damage lowers it
        ctx2 = SpokeContext(library_excess=0.12)
        assert relic_display_score([0.0, 0.8, 0.8, 0.8, 0.8, 0.8, 0.8], ctx2) < 0.7

    def test_identity_never_affects(self):
        ctx = SpokeContext()
        a = relic_display_score([0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 0.0], ctx)
        b = relic_display_score([0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 1.0], ctx)
        assert a == pytest.approx(b)
        assert RELIC_WEIGHTS["Identity"] == 0.0

    def test_na_when_coverage_and_reads_both_na(self):
        nan = float("nan")
        assert _isnan(relic_display_score([0.9, nan, 0.9, nan, 0.9, 0.9, 0.9]))

    def test_not_written_to_composite_fields(self):
        from fillet.relic_lca import TaxonSummary
        s = TaxonSummary(taxid="9", name="x", rank="species", sample_id="S", direct_hard_reads=50,
                         cumulative_hard_reads=50, composite_authenticity=0.33, composite_authenticity_v2=0.5)
        before = dataclasses.asdict(s)
        spoke_panel(dataclasses.asdict(s))
        metrics_to_values(dataclasses.asdict(s))
        relic_score_from_metrics(dataclasses.asdict(s))
        assert dataclasses.asdict(s) == before

    def test_gate_composite_text_is_separate(self):
        m = {"composite_authenticity": 0.333, "direct_weighted_reads": 50}
        p = spoke_panel(m)
        assert p.gate_text == gate_composite_text(m, SpokeContext())
        assert p.gate_text.startswith("gate: v1 0.33 >= 0.20")
        assert p.c_text.startswith("C ") and "gate" not in p.c_text + p.a_text + p.eco_text

    def test_gate_text_is_rank_aware_and_uses_run_thresholds(self):
        sp = {"rank": "species", "composite_authenticity": 0.46, "composite_authenticity_v2": 0.61}
        cl = dict(sp, rank="class")
        d = SpokeContext()
        assert gate_composite_text(sp, d) == "gate: v1 0.46 >= 0.20 (v1 only at genus/species) [defaults]"
        assert gate_composite_text(cl, d) == "gate: v1 0.46 >= 0.20; v2 0.61 >= 0.50 (0.35 if last) [defaults]"
        # recorded thresholds / version replace the defaults and drop the marker
        ctx = context_from_pipeline_params({"composite_version": "hybrid_above_genus",
                                            "min_composite_authenticity": "0.30",
                                            "min_composite_authenticity_v2": "0.40",
                                            "min_composite_authenticity_v2_leaf": "0.40"})
        assert gate_composite_text(cl, ctx) == "gate: v1 0.46 >= 0.30; v2 0.61 >= 0.40"
        c1 = context_from_pipeline_params({"composite_version": "1"})
        assert gate_composite_text(cl, c1) == "gate: v1 0.46 >= 0.20"
        ch = context_from_pipeline_params({"composite_version": "hybrid"})
        assert "v2 0.61 >= 0.50" in gate_composite_text(sp, ch)
        # blank values mean "default": still marked recorded only when a version/value is present
        assert context_from_pipeline_params({"min_composite_authenticity": ""}).gate_recorded is False

    def test_blank_enriched_taxon_is_capped_red(self):
        # v4: the blank veto caps A (not a blended score) at red, evidence-weighted (see tests/test_relic_ca.py)
        ctx = SpokeContext(has_negative_control=True, library_excess=0.1)
        good = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        assert relic_display_score(good, ctx) == pytest.approx(1.0)
        m = dict(terminus_ct_n=9000, terminus_ga_n=9000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                 terminus_ct_5p=0.1, terminus_ga_3p=0.1, cumulative_hard_reads=9000, evidence_reads=9000,
                 direct_weighted_reads=9000, mean_posterior=1.0, best_reference_breadth=0.5,
                 mean_windows_per_ref=50, coverage_gini=0.0, blank_rate_ratio=3.0, negative_weighted_reads=30)
        p = spoke_panel(m, ctx)
        assert p.values[BLK] == 0.0 and p.ca.A <= 0.19 + 1e-9 and zone_name(p.ca.A) == "red" and p.blank_capped
        assert "blank-enriched" in p.a_basis_text
        # a moderately present blank is not capped
        m2 = dict(m, blank_rate_ratio=0.1)
        assert not spoke_panel(m2, ctx).blank_capped and spoke_panel(m2, ctx).ca.A > 0.4

    def test_piecewise_helper(self):
        k = [(0.0, 0.0), (1.0, 1.0)]
        assert piecewise(-1, k) == 0.0 and piecewise(0.5, k) == 0.5 and piecewise(9, k) == 1.0


# ── run context + legacy fallbacks ───────────────────────────────────────────

class TestContext:
    def test_defaults_are_documented_fallbacks(self):
        c = SpokeContext()
        assert c.alignment_mode == "whole_read" and c.alignment_assumed is True
        assert c.udg_treatment == "none" and c.has_negative_control is None
        assert c.library_damage_rate is None and c.library_excess is None

    def test_pipeline_params_keys(self):
        c = context_from_pipeline_params({"last_whole_read": "False", "udg_treatment": "partial",
                                          "negative_samples": "B1,B2"})
        assert c.alignment_mode == "local" and c.alignment_assumed is False
        assert c.udg_treatment == "partial" and c.has_negative_control is True
        c2 = context_from_pipeline_params({"negative_samples": ""})
        assert c2.has_negative_control is False and c2.alignment_assumed is True

    def test_missing_negative_key_scans_rows(self):
        assert context_from_pipeline_params({}, [{"negative_weighted_reads": 3}]).has_negative_control is True
        assert context_from_pipeline_params({}, [{"negative_weighted_reads": 0}]).has_negative_control is None

    def test_negative_samples_from_roles(self):
        assert negative_samples_from_roles({"A": "sample", "B": "Blank", "C": "extraction_blank"}) == ["B", "C"]

    def test_library_tick_from_root_row(self):
        root = dict(terminus_ct_n=50000, terminus_ga_n=50000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                    terminus_ct_5p=0.12, terminus_ga_3p=0.12, cumulative_hard_reads=50000)
        ctx = make_context(library_metrics=root)
        assert ctx.library_damage_rate == pytest.approx(0.12)
        assert ctx.library_excess > 0.1 and ctx.library_damage_value > 0.9
        p = spoke_panel(dict(root, direct_weighted_reads=500), ctx)
        assert p.lib_tick == pytest.approx(ctx.library_damage_value)

    def test_below_library_damage_note(self):
        root = dict(terminus_ct_n=50000, terminus_ga_n=50000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                    terminus_ct_5p=0.15, terminus_ga_3p=0.15, cumulative_hard_reads=50000)
        ctx = make_context(library_metrics=root)
        taxon = dict(terminus_ct_n=5000, terminus_ga_n=5000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                     terminus_ct_5p=0.03, terminus_ga_3p=0.03, cumulative_hard_reads=5000)
        txt = "\n".join(spoke_panel(taxon, ctx).node_tooltip)
        assert "below library damage" in txt

    def test_undamaged_library_note_in_panel(self):
        ctx = SpokeContext(library_excess=0.0)
        # W23: stored counts are required for a judgement (without them the state is inconclusive)
        p = spoke_panel({"terminus_ct_5p": 0.01, "terminus_ga_3p": 0.01, "cumulative_hard_reads": 5000,
                         "terminus_ct_n": 5000, "terminus_ga_n": 5000,
                         "interior_ct_rate": 0.01, "interior_ga_rate": 0.01,
                         "direct_weighted_reads": 500, "evidence_reads": 10}, ctx)
        assert not p.damage_scored and p.damage_muted
        assert "not judged" in p.labels[DMG] and p.ca.damage_state == "no_reference"

    def test_legacy_row_is_marked_approximate(self):
        m = {"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12, "cumulative_hard_reads": 5000}
        p = spoke_panel(m)
        assert p.approximate and p.labels[DMG].startswith("~")
        assert any("approximate" in n for n in p.notes)
        assert any("assumed" in t for t in p.node_tooltip)  # alignment mode assumed

    def test_stored_row_is_not_marked_approximate(self):
        m = dict(terminus_ct_n=5000, terminus_ga_n=5000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                 terminus_ct_5p=0.12, terminus_ga_3p=0.12, cumulative_hard_reads=5000)
        p = spoke_panel(m, make_context(alignment_mode=True))
        assert not p.labels[DMG].startswith("~")
        assert not any("assumed" in t for t in p.node_tooltip)

    def test_context_from_fillet_connection_best_effort(self, tmp_path):
        db = tmp_path / "x.fillet"
        con = sqlite3.connect(db)
        con.execute("CREATE TABLE pipeline_params(stage TEXT, param_key TEXT, param_value TEXT)")
        con.execute("CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT)")
        con.executemany("INSERT INTO pipeline_params VALUES('classify',?,?)",
                        [("last_whole_read", "False"), ("udg_treatment", "none"), ("negative_samples", "")])
        con.execute("INSERT INTO summary VALUES('1','S',?)", (json.dumps(
            {"hard_reads": 1000, "terminus_ct_5p": 0.1, "terminus_ga_3p": 0.1}),))
        con.commit()
        ctx = context_from_fillet_connection(con)
        assert ctx.alignment_mode == "local" and ctx.has_negative_control is False
        assert ctx.library_damage_rate == pytest.approx(0.1)
        # an empty DB (no tables) degrades to the fallbacks, never raises
        con2 = sqlite3.connect(":memory:")
        assert context_from_fillet_connection(con2).alignment_assumed is True


# ── SPOKE_DOCS single source + removed phrases ───────────────────────────────

_REMOVED_PHRASES = [
    "PEAK (not averaged)", "<5% -> red", "<5% → red", "~95% -> green-zone boundary", "~95% → green-zone",
    "best_pident", "weighted recombination", "A perfect detection would fill all seven wedges",
    "Shows 1.0 (max) when no negative controls", "Shows 1.0",
]


class TestDocs:
    def test_all_spokes_and_relic_documented(self):
        for n in SPOKE_NAMES + ["C", "A", "Ecological context"]:
            assert n in SPOKE_DOCS and len(SPOKE_DOCS[n]) > 40
        assert "RELIC Score" not in SPOKE_DOCS

    def test_tooltip_text_contains_every_doc_verbatim(self):
        t = spoke_tooltip_text(None)
        for n in SPOKE_NAMES + ["C", "A", "Ecological context"]:
            assert SPOKE_DOCS[n] in t

    def test_removed_phrases_absent(self):
        t = spoke_tooltip_text(spoke_panel({"direct_weighted_reads": 50}))
        for ph in _REMOVED_PHRASES:
            assert ph not in t, ph
        src = Path(__file__).resolve().parents[1] / "src" / "fillet"
        for fn in ("authenticity_spokes.py", "damage_plots.py", "gui/spider_widget.py"):
            text = (src / fn).read_text()
            for ph in _REMOVED_PHRASES:
                assert ph not in text, (fn, ph)

    def test_docs_state_the_key_claims(self):
        assert "Tick" in SPOKE_DOCS["Damage"] and "5% excess" in SPOKE_DOCS["Damage"]
        assert "99.5% -> 1" in SPOKE_DOCS["Identity"] and "penalty only" in SPOKE_DOCS["Identity"]
        # M6 (reworded W14): a green C is one line of evidence, not the whole story
        assert "one line of evidence" in SPOKE_DOCS["C"]
        assert "capped red" in SPOKE_DOCS["A"]
        # M7: the damage label is the excess; undamaged libraries are 'not judged'
        assert "exc." in SPOKE_DOCS["Damage"] and "not judged" in SPOKE_DOCS["Damage"]
        # M4: Identity states its (honest) limits
        assert "saturates" in SPOKE_DOCS["Identity"] and "false positive" in SPOKE_DOCS["Identity"]
        # L8: the Reads anchors are approximate and 1,000 reads is not claimed as green
        assert "(approximate)" in SPOKE_DOCS["Reads"] and "1,050 -> 0.8" in SPOKE_DOCS["Reads"]
        assert metrics_to_values({"direct_weighted_reads": 1000})[RDS] < 0.8 <= \
            metrics_to_values({"direct_weighted_reads": 1050})[RDS]


# ── PDF / GUI parity ─────────────────────────────────────────────────────────

_METRICS = dict(
    taxid="9", name="Test taxon", rank="species", sample_id="S",
    direct_hard_reads=900, cumulative_hard_reads=1200, direct_weighted_reads=880.0,
    cumulative_weighted_reads=1150.0, mean_posterior=0.93, evidence_reads=900,
    best_reference_breadth=0.12, mean_windows_per_ref=40.0, coverage_gini=0.9, stack_concentration=0.05,
    windows_ratio=0.9, coverage_terms_available=True,
    terminus_ct_5p=0.14, terminus_ga_3p=0.13, terminus_ct_n=3000, terminus_ga_n=2800,
    interior_ct_rate=0.012, interior_ga_rate=0.011, mean_aligned_len=48.0,
    mean_pident=98.1, mean_qcov=0.99, mean_entropy=0.3, mean_hit_uniqueness=0.95,
    composite_authenticity=0.33, authenticity_tier=1, median_frag_len=50.0,
)


def _ctx():
    root = dict(terminus_ct_n=90000, terminus_ga_n=90000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                terminus_ct_5p=0.11, terminus_ga_3p=0.11, cumulative_hard_reads=90000)
    return make_context(alignment_mode=True, udg_treatment="none", has_negative_control=False,
                        library_metrics=root)


class TestPdfGuiParity:
    def test_pdf_and_gui_show_identical_numbers(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import render_damage_fld_page
        from fillet.gui.spider_widget import SpiderGraphWidget
        from fillet.relic_lca import TaxonSummary

        ctx = _ctx()
        s = TaxonSummary(**{k: v for k, v in _METRICS.items()})
        m = dataclasses.asdict(s)
        panel = spoke_panel(m, ctx)

        # GUI path
        w = SpiderGraphWidget()
        w.set_node(m, label="x", ctx=ctx)
        assert _same(w._values, panel.values)
        assert w._c == pytest.approx(panel.ca.C) and w._a == pytest.approx(panel.ca.A)
        assert w._c_text == panel.c_text and w._a_text == panel.a_text and w._eco_text == panel.eco_text
        assert w._panel.gate_text == panel.gate_text
        assert w._lib_tick == pytest.approx(panel.lib_tick)
        assert w._labels == panel.labels

        # PDF path (same metrics, same ctx)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40], "ctx": ctx}
        fig = render_damage_fld_page([(s, data)], "Parity")
        texts = [t.get_text() for t in fig.axes[4].texts]
        assert panel.c_text in texts and panel.a_text in texts and panel.eco_text in texts
        assert panel.gate_text not in texts            # v4: the gate line is off the chart face
        for lbl, st in zip(panel.labels, SPOKE_NAMES):
            # every spoke label (the Damage label included) is drawn on the face
            assert lbl in texts or any(t.startswith(lbl) for t in texts), (st, lbl)
        # wedge heights = the shared values (N/A = dashed full-height ghost; a true value, incl. 0, at its own length)
        # in DISPLAY order (Damage, Blank ctrl, Coverage, ...)
        from fillet.authenticity_spokes import SPOKE_DISPLAY_ORDER, WEDGE_MIN_FRAC
        assert not panel.damage_muted
        heights = [p.get_height() for p in fig.axes[4].patches[:7]]
        byname = dict(zip(SPOKE_NAMES, panel.values))
        for v, h in zip([byname[n] for n in SPOKE_DISPLAY_ORDER], heights):
            if _isnan(v):
                assert h >= 0.95
            else:
                assert h == pytest.approx(max(WEDGE_MIN_FRAC, v))
        plt.close(fig)

        # GUI tooltip carries SPOKE_DOCS verbatim and the PDF legend page the same strings
        tip = w.toolTip()
        for n in SPOKE_NAMES + ["C", "A", "Ecological context"]:
            assert SPOKE_DOCS[n] in tip
        from fillet.damage_plots import (LEGEND_WRAP_CA, LEGEND_WRAP_SPOKES, render_ca_legend_page,
                                         render_spoke_legend_page)
        import textwrap
        for fn, names, width in ((render_spoke_legend_page, SPOKE_NAMES, LEGEND_WRAP_SPOKES),
                                 (render_ca_legend_page, ["C", "A", "Ecological context"], LEGEND_WRAP_CA)):
            lf = fn()
            drawn = {t.get_text() for t in lf.texts}
            for n in names:
                for line in textwrap.wrap(SPOKE_DOCS[n], width):
                    assert line in drawn, (fn.__name__, n, line)     # verbatim, line by line
            plt.close(lf)

    def test_pdf_and_gui_na_states_match(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import render_damage_fld_page
        from fillet.gui.spider_widget import SpiderGraphWidget
        from fillet.relic_lca import TaxonSummary

        m = dict(_METRICS, cumulative_hard_reads=6, direct_hard_reads=6, terminus_ct_n=0, terminus_ga_n=0)
        s = TaxonSummary(**m)
        ctx = SpokeContext()          # no blank known, no library marker
        panel = spoke_panel(dataclasses.asdict(s), ctx)
        assert _isnan(panel.values[DMG]) and _isnan(panel.values[BLK])
        w = SpiderGraphWidget()
        w.set_node(dataclasses.asdict(s), ctx=ctx)
        assert _same(w._values, panel.values)
        fig = render_damage_fld_page([(s, {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40], "ctx": ctx})], "NA")
        labels = [t.get_text() for t in fig.axes[4].texts]
        assert labels.count("N/A") >= 2
        # v6: no footnote block under the chart; the N/A reasons live in the GUI tooltip
        assert not any("Damage: N/A" in t or "approximate" in t for t in labels)
        tip = spoke_tooltip_text(panel)
        assert "Damage: N/A" in tip and "Blank ctrl: N/A" in tip
        plt.close(fig)

    def test_v6_spoke_labels_equal_weight_and_no_footnotes(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import render_damage_fld_page
        from fillet.relic_lca import TaxonSummary
        m = dict(_METRICS, cumulative_hard_reads=6, direct_hard_reads=6, terminus_ct_n=0, terminus_ga_n=0)
        s = TaxonSummary(**m)
        ctx = SpokeContext()
        fig = render_damage_fld_page([(s, {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40], "ctx": ctx})], "NA")
        ax = fig.axes[4]
        spokes = [t for t in ax.texts if t.get_text() in SPOKE_NAMES]
        assert {t.get_text() for t in spokes} == set(SPOKE_NAMES)
        assert len({(t.get_fontweight(), t.get_fontsize(), t.get_color()) for t in spokes}) == 1
        assert all(t.get_fontweight() in ("normal", 400) for t in spokes)
        assert not any(t.get_fontsize() < 5 for t in ax.texts if t.get_text())   # no 4.6 pt footnote
        plt.close(fig)

    def test_v6_tooltip_carries_removed_footnotes(self):
        p = spoke_panel(dict(_METRICS), SpokeContext())
        tip = spoke_tooltip_text(p)
        for n in p.notes:
            assert n in tip
        assert "one line of evidence" in tip and "N/A = the spoke could not be measured" in tip

    def test_multi_selection_average_skips_nan(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        a = dict(_METRICS)
        b = dict(_METRICS, cumulative_hard_reads=5, direct_hard_reads=5, terminus_ct_n=0, terminus_ga_n=0)
        w.set_nodes([a, b], ctx=_ctx())
        assert not _isnan(w._values[DMG])      # NaN node skipped, not poisoning the average
        w.repaint()                            # paints without an exception
        w.clear()

    def test_widget_header_text_and_smoke_paint(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.resize(360, 300)
        w.setMinimumHeight(0)
        w.setMaximumHeight(16777215)
        w.set_node({}, label="empty")          # all-NaN-ish row paints without an exception
        w.grab()
        w.set_node(_METRICS, label="ok", ctx=_ctx())
        assert w._c_text.startswith("C ") and w._panel.gate_text.startswith("gate: v1")
        w.grab()

    def test_live_terminus_override_no_longer_changes_value(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.set_node(_METRICS, terminus_ct=0.0)
        a = list(w._values)
        w.set_node(_METRICS)
        assert _same(a, w._values)


# ── stored fields, viewer round trip, gate invariance ────────────────────────

def _viewer_tax():
    nodes = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n"
    names = ("1\t|\tall\t|\t\t|\tscientific name\t|\n"
             "2\t|\tTestSpecies\t|\t\t|\tscientific name\t|\n")
    from fillet.taxonomy import Taxonomy
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(nodes)
        (Path(d) / "names.dmp").write_text(names)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


class TestViewerRoundTrip:
    def test_new_fields_in_metrics_json_and_taxon_metrics(self, tmp_path):
        from fillet.relic_lca import ReadAssignment, TaxonSummary
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        tax = _viewer_tax()
        a = ReadAssignment(read_id="r", sample_id="S1", assigned_taxid="2", assigned_name="", assigned_rank="",
                           posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
                           best_hit_taxid="2", best_hit_name="", best_bitscore=300.0, best_pident=95.0,
                           best_qcov=0.9, best_subject_id="acc1", lca_taxid="2", lca_name="")
        s = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1", direct_hard_reads=5,
                         cumulative_hard_reads=5, terminus_ct_n=123, terminus_ga_n=456,
                         interior_ct_rate=0.02, interior_ga_rate=0.03, mean_aligned_len=47.5)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [a], [s])
        con = sqlite3.connect(str(db_path))
        mj = json.loads(con.execute("SELECT metrics_json FROM summary WHERE taxid='2'").fetchone()[0])
        for k, v in (("terminus_ct_n", 123), ("terminus_ga_n", 456), ("interior_ct_rate", 0.02),
                     ("interior_ga_rate", 0.03), ("mean_aligned_len", 47.5)):
            assert mj[k] == pytest.approx(v)
        con.close()
        # ... and payload()'s cross-sample aggregation (what the GUI spider reads)
        payload = ViewerDB(db_path).payload()

        def find(node, tid):
            if node["taxid"] == tid:
                return node
            for c in node["children"]:
                f = find(c, tid)
                if f:
                    return f
            return None

        m = find(payload["tree"], "2")["metrics"]
        assert m["terminus_ct_n"] == 123 and m["terminus_ga_n"] == 456
        assert m["interior_ct_rate"] == pytest.approx(0.02) and m["mean_aligned_len"] == pytest.approx(47.5)


_NODES = (
    "1\t|\t1\t|\tno rank\t|\n"
    "10\t|\t1\t|\tgenus\t|\n"
    "11\t|\t10\t|\tspecies\t|\n"
    "12\t|\t10\t|\tspecies\t|\n"
)
_NAMES = (
    "1\t|\tall\t|\t\t|\tscientific name\t|\n"
    "10\t|\tGenusG\t|\t\t|\tscientific name\t|\n"
    "11\t|\tSpeciesA\t|\t\t|\tscientific name\t|\n"
    "12\t|\tSpeciesB\t|\t\t|\tscientific name\t|\n"
)


def _fixture_assignments(RA):
    out = []
    for i in range(60):
        taxid = "11" if i < 40 else "12"
        out.append(RA(
            read_id=f"r{i}", sample_id="S", assigned_taxid=taxid, assigned_name="", assigned_rank="species",
            posterior=0.95 - (i % 5) * 0.03, entropy=0.2 + (i % 3) * 0.1, status="assigned", reason="t",
            n_hits_raw=2, n_hits_used=2, best_hit_taxid=taxid, best_hit_name="", best_bitscore=120.0 + i,
            best_pident=96.0 + (i % 4), best_qcov=1.0, read_len=50, best_subject_id=f"acc{i % 3}",
            best_aln_len=45 + (i % 6), best_qstart=1, best_qend=50, best_sstart=1000 + 400 * i,
            best_send=1049 + 400 * i, best_slen=50000, damage_computable=True,
            damage_ct_denom=3, damage_ga_denom=2, damage_ct_count=1 if i % 4 == 0 else 0,
            damage_ga_count=1 if i % 5 == 0 else 0, damage_ct_interior_denom=8, damage_ct_interior_count=0,
            damage_ga_interior_denom=7, damage_ga_interior_count=1 if i % 9 == 0 else 0,
            damage_ct_5p=0.33 if i % 4 == 0 else 0.0, damage_ga_3p=0.5 if i % 5 == 0 else 0.0,
            damage_score=0.2,
        ))
    # blank sample with a few reads of the same taxa
    for j in range(4):
        out.append(RA(
            read_id=f"b{j}", sample_id="B", assigned_taxid="12", assigned_name="", assigned_rank="species",
            posterior=0.9, entropy=0.2, status="assigned", reason="t", n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="12", best_hit_name="", best_bitscore=100.0, best_pident=97.0, best_qcov=1.0,
            read_len=50, best_subject_id="accB", best_aln_len=48, best_sstart=10 + 100 * j,
            best_send=60 + 100 * j, best_slen=40000))
    return out


def _find_node(node, tid):
    if node["taxid"] == tid:
        return node
    for c in node["children"]:
        f = _find_node(c, tid)
        if f:
            return f
    return None


def _taxonomy_gs(tmp_path):
    from fillet.taxonomy import Taxonomy
    (tmp_path / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\n10\t|\t1\t|\tfamily\t|\n11\t|\t10\t|\tgenus\t|\n12\t|\t11\t|\tspecies\t|\n")
    (tmp_path / "names.dmp").write_text(
        "1\t|\tall\t|\t\t|\tscientific name\t|\n10\t|\tFamF\t|\t\t|\tscientific name\t|\n"
        "11\t|\tGenG\t|\t\t|\tscientific name\t|\n12\t|\tSpS\t|\t\t|\tscientific name\t|\n")
    return Taxonomy.from_paths(nodes=str(tmp_path / "nodes.dmp"), names=str(tmp_path / "names.dmp"))


def _summary(sample, taxid, rank, **kw):
    from fillet.relic_lca import TaxonSummary
    base = dict(taxid=taxid, name="n" + taxid, rank=rank, sample_id=sample, direct_hard_reads=6000,
                direct_weighted_reads=6000, cumulative_hard_reads=6000, cumulative_weighted_reads=6000,
                mean_posterior=0.97, evidence_reads=6000, best_reference_breadth=0.07, mean_windows_per_ref=5000,
                coverage_gini=0.95, stack_concentration=0.001, coverage_terms_available=True, windows_ratio=0.98,
                coarse_terms_available=True, coarse_breadth_200=1.0, coarse_expected_200=1.0,
                coarse_max_gap_200=0.005, coarse_n_reads=6000, terminus_ct_5p=0.19, terminus_ga_3p=0.19,
                terminus_ct_n=7500, terminus_ga_n=7500, interior_ct_rate=0.01, interior_ga_rate=0.01,
                mean_aligned_len=47, mean_pident=98.1, mean_qcov=1.0, composite_authenticity=0.3,
                composite_authenticity_v2=0.6, mean_entropy=1.1, mean_hit_uniqueness=0.8,
                blank_rate_ratio=0.05, negative_weighted_reads=2)
    base.update(kw)
    return TaxonSummary(**base)


class TestPayloadParity:
    """H1: the GUI node dict (ViewerDB.payload()) must give the SAME spokes, RELIC
    score, labels and gate line as the PDF path (asdict(TaxonSummary)) -- end to end
    through write_viewer_sqlite -> payload() -> spoke_panel."""

    @pytest.mark.parametrize("taxid,rank", [("12", "species"), ("11", "genus"), ("10", "family")])
    def test_single_sample_gui_equals_pdf(self, tmp_path, taxid, rank):
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        tax = _taxonomy_gs(tmp_path)
        s = _summary("S1", taxid, rank)
        db = tmp_path / "v.sqlite"
        write_viewer_sqlite(db, tax, [], [s])
        gm = _find_node(ViewerDB(db).payload()["tree"], taxid)["metrics"]
        # the flags / geometry the GUI previously lost
        assert gm["coverage_terms_available"] is True and gm["coarse_terms_available"] is True
        assert gm["rank"] == rank
        ctx = make_context(alignment_mode=True, has_negative_control=True)
        pdf = spoke_panel(dataclasses.asdict(s), ctx)
        gui = spoke_panel(gm, ctx)
        assert _same(gui.values, pdf.values)
        assert gui.relic == pytest.approx(pdf.relic)
        assert gui.labels == pdf.labels and gui.gate_text == pdf.gate_text
        assert gui.c_text == pdf.c_text and gui.a_text == pdf.a_text and gui.a_basis_text == pdf.a_basis_text
        assert gui.eco_text == pdf.eco_text

    def test_flags_only_per_sample_still_match(self):
        # even if a node dict carries the availability flags only inside by_sample
        s = dataclasses.asdict(_summary("S1", "12", "species"))
        top = {k: v for k, v in s.items() if k not in ("coverage_terms_available", "coarse_terms_available")}
        top["by_sample"] = {"S1": s}
        assert _same(spoke_panel(top).values, spoke_panel(s).values)


class TestMergedSamples:
    """M2: payload() pools samples (counts SUMMED, rates n-weighted, flags/geometry
    from the primary sample); the GUI library context is the pooled root row."""

    def _build(self, tmp_path):
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        tax = _taxonomy_gs(tmp_path)
        a = _summary("S1", "12", "species", terminus_ct_n=8000, terminus_ga_n=6000, terminus_ct_5p=0.20,
                     terminus_ga_3p=0.10, interior_ct_rate=0.010, interior_ga_rate=0.020, mean_aligned_len=50,
                     cumulative_hard_reads=6000, blank_rate_ratio=0.02)
        b = _summary("S2", "12", "species", terminus_ct_n=2000, terminus_ga_n=2000, terminus_ct_5p=0.04,
                     terminus_ga_3p=0.06, interior_ct_rate=0.030, interior_ga_rate=0.040, mean_aligned_len=40,
                     cumulative_hard_reads=2000, direct_hard_reads=2000, blank_rate_ratio=0.5,
                     coverage_terms_available=False, windows_ratio=0.0, coarse_terms_available=False)
        r1 = _summary("S1", "1", "no rank", terminus_ct_n=80000, terminus_ga_n=80000, terminus_ct_5p=0.14,
                      terminus_ga_3p=0.14, interior_ct_rate=0.01, interior_ga_rate=0.01, cumulative_hard_reads=80000)
        r2 = _summary("S2", "1", "no rank", terminus_ct_n=20000, terminus_ga_n=20000, terminus_ct_5p=0.0,
                      terminus_ga_3p=0.0, interior_ct_rate=0.01, interior_ga_rate=0.01, cumulative_hard_reads=20000)
        db = tmp_path / "m.sqlite"
        write_viewer_sqlite(db, tax, [], [a, b, r1, r2])
        return db, a, b

    def test_payload_sums_counts_and_weights_rates(self, tmp_path):
        from fillet.viewer_sqlite import ViewerDB
        db, a, b = self._build(tmp_path)
        m = _find_node(ViewerDB(db).payload()["tree"], "12")["metrics"]
        assert m["terminus_ct_n"] == 10000 and m["terminus_ga_n"] == 8000          # summed, not max
        assert m["terminus_ct_5p"] == pytest.approx((0.20 * 8000 + 0.04 * 2000) / 10000)
        assert m["terminus_ga_3p"] == pytest.approx((0.10 * 6000 + 0.06 * 2000) / 8000)
        assert m["interior_ct_rate"] == pytest.approx((0.010 * 8000 + 0.030 * 2000) / 10000)
        assert m["mean_aligned_len"] == pytest.approx((50 * 6000 + 40 * 2000) / 8000)
        assert m["blank_rate_ratio"] == pytest.approx((0.02 * 6000 + 0.5 * 2000) / 8000)
        # coverage flags + geometry come from the primary (largest) sample, together
        assert m["coverage_terms_available"] is True and m["windows_ratio"] == pytest.approx(0.98)
        assert m["hard_reads"] == 8000                                             # unchanged: summed

    def test_merged_node_equals_single_pooled_row(self, tmp_path):
        from fillet.viewer_sqlite import ViewerDB
        db, a, b = self._build(tmp_path)
        m = _find_node(ViewerDB(db).payload()["tree"], "12")["metrics"]
        pooled = pool_sample_metrics({"S1": dataclasses.asdict(a) | {"hard_reads": 6000},
                                      "S2": dataclasses.asdict(b) | {"hard_reads": 2000}})
        for k, v in pooled.items():
            assert m[k] == (pytest.approx(v) if isinstance(v, float) else v), k

    def test_library_context_is_pooled_root_row(self, tmp_path):
        from fillet.viewer_sqlite import ViewerDB
        db, a, b = self._build(tmp_path)
        con = sqlite3.connect(str(db))
        ctx = context_from_fillet_connection(con)
        con.close()
        # pooled: (0.14*80000 + 0)/100000 = 0.112 (the largest-sample root alone would say 0.14)
        assert ctx.library_damage_rate == pytest.approx(0.112)
        solo = make_context(library_metrics=dict(terminus_ct_n=80000, terminus_ga_n=80000, terminus_ct_5p=0.14,
                                                 terminus_ga_3p=0.14, interior_ct_rate=0.01,
                                                 interior_ga_rate=0.01, cumulative_hard_reads=80000))
        assert ctx.library_excess < solo.library_excess

    def test_negative_control_sample_does_not_pollute_pool(self):
        d = {"S1": dict(terminus_ct_n=1000, terminus_ga_n=1000, terminus_ct_5p=0.1, terminus_ga_3p=0.1,
                        hard_reads=100),
             "B": dict(terminus_ct_n=9000, terminus_ga_n=9000, terminus_ct_5p=0.0, terminus_ga_3p=0.0,
                       hard_reads=900, is_negative_control=True)}
        p = pool_sample_metrics(d)
        assert p["terminus_ct_n"] == 1000 and p["terminus_ct_5p"] == pytest.approx(0.1)

    def test_single_sample_pool_is_identity(self):
        s = dict(terminus_ct_n=500, terminus_ga_n=400, terminus_ct_5p=0.123, terminus_ga_3p=0.077,
                 interior_ct_rate=0.011, interior_ga_rate=0.012, mean_aligned_len=44.0, hard_reads=300)
        p = pool_sample_metrics({"S": s})
        for k in ("terminus_ct_n", "terminus_ga_n", "terminus_ct_5p", "terminus_ga_3p", "interior_ct_rate",
                  "interior_ga_rate", "mean_aligned_len"):
            assert p[k] == pytest.approx(s[k])


class TestDisplayLowFixes:
    def test_udg_treatment_case_insensitive(self):
        assert make_context(udg_treatment="Full").udg_treatment == "full"
        assert make_context(udg_treatment=" PARTIAL ").udg_treatment == "partial"
        p = spoke_panel({"terminus_ct_5p": 0.1, "terminus_ga_3p": 0.1, "cumulative_hard_reads": 999},
                        make_context(udg_treatment="Full"))
        assert p.na_reasons["Damage"] == "full UDG"

    def test_undamaged_library_damage_is_muted_not_red(self):
        ctx = SpokeContext(library_excess=0.0)
        m = dict(terminus_ct_n=5000, terminus_ga_n=5000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                 terminus_ct_5p=0.01, terminus_ga_3p=0.01, cumulative_hard_reads=5000,
                 direct_weighted_reads=500, evidence_reads=10)
        p = spoke_panel(m, ctx)
        assert p.damage_muted and not p.damage_scored and p.labels[DMG].endswith("exc. (not judged)")
        pd = spoke_panel(m, SpokeContext(library_excess=0.1))
        assert not pd.damage_muted
        assert not pd.labels[DMG].endswith("(not judged)")


class TestWedgeLengthEncodesValue:
    """Fix round 2: wedge length always encodes the value; N/A is a dashed ghost."""

    M = dict(terminus_ct_n=5000, terminus_ga_n=5000, interior_ct_rate=0.01, interior_ga_rate=0.01,
             terminus_ct_5p=0.01, terminus_ga_3p=0.01, cumulative_hard_reads=5000,
             direct_weighted_reads=500, evidence_reads=10)

    def _pdf_spoke_ax(self, panel):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import _render_spoke_panel
        fig = plt.figure()
        ax = fig.add_subplot(111, projection="polar")
        _render_spoke_panel(ax, panel)
        return fig, ax

    def test_not_scored_damage_is_true_length_sliver_in_pdf(self):
        from fillet.authenticity_spokes import WEDGE_MIN_FRAC
        p = spoke_panel(self.M, SpokeContext(library_excess=0.0))
        assert p.damage_muted
        fig, ax = self._pdf_spoke_ax(p)
        h = ax.patches[0].get_height()      # Damage is the first wedge in display order
        assert h == pytest.approx(max(WEDGE_MIN_FRAC, p.values[DMG]))
        assert h < 0.15, "0% excess must be a sliver at the base, not a half-height wedge"
        assert ax.patches[0].get_hatch()
        assert any("not judged" in t.get_text() for t in ax.texts)

    def test_na_is_dashed_ghost_full_height_in_pdf(self):
        p = spoke_panel(self.M, SpokeContext(library_excess=0.1, udg_treatment="full"))
        assert math.isnan(p.values[DMG]) and not p.damage_muted
        fig, ax = self._pdf_spoke_ax(p)
        patch = ax.patches[0]               # Damage first in display order
        assert patch.get_height() >= 0.95                 # ghost at (near) full height
        assert patch.get_facecolor()[3] <= 0.2            # faint tint only
        assert patch.get_linestyle() != "-" and not patch.get_hatch()
        assert any(t.get_text() == "N/A" for t in ax.texts)

    def test_gui_muted_and_na_states_match_panel(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        w.set_node(self.M, label="x", ctx=SpokeContext(library_excess=0.0))
        p = spoke_panel(self.M, SpokeContext(library_excess=0.0))
        assert w._muted and w._labels[0] == p.labels[0]
        w.grab()                                        # paints without error
        w2 = SpiderGraphWidget()
        w2.set_node(self.M, label="x", ctx=SpokeContext(library_excess=0.1, udg_treatment="full"))
        assert not w2._muted and math.isnan(w2._values[0])
        w2.grab()

    def test_tree_glyph_flags_not_scored_damage(self):
        from fillet.authenticity_spokes import damage_counted
        vals = list(spoke_panel(self.M, SpokeContext(library_excess=0.0)).values)
        assert not damage_counted(vals, SpokeContext(library_excess=0.0))

    def test_docs_explain_both_states(self):
        d = SPOKE_DOCS["Damage"]
        assert "sliver" in d and "N/A" in d and "ghost" in d and "not judged" in d

    def test_na_reason_text_is_parenthesised(self):
        p = spoke_panel({})
        assert any(n == "Blank ctrl: N/A (no blank in run)" for n in p.notes)

    def test_new_fields_are_last_in_taxon_summary(self):
        from fillet.relic_lca import TaxonSummary
        names = [f.name for f in dataclasses.fields(TaxonSummary)]
        # W11 (2026-11-26): the evidence-tier fields and the W12 assembly-coverage fields are
        # appended after the display_* block (still additive, at the END); everything earlier
        # keeps its position, so the original assertions are shifted by those 8 trailing fields.
        # W210 appends tier_guard_reason after them (T1 guard, display only): 9 trailing fields.
        assert names[-9:] == ["tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail",
                              "authenticity_tier_legacy", "coarse_cov_ge1", "coarse_cov_ge3", "coarse_ref_len",
                              "tier_guard_reason"]
        names = names[:-9]
        assert names[-17:-7] == ["coarse_terms_available", "coarse_breadth_200", "coarse_expected_200",
                                 "coarse_max_gap_200", "coarse_n_reads", "terminus_ct_n", "terminus_ga_n",
                                 "interior_ct_rate", "interior_ga_rate", "mean_aligned_len"]
        assert names[-7:] == ["eco_checked", "display_relic_C", "display_relic_A", "display_relic_A_basis",
                              "display_relic_A_damage_state", "display_relic_CA", "display_eco_context"]
        # the pre-existing columns keep their order (golden file keys are a subset in the same set)
        assert names.index("plausibility_review") == len(names) - 18

    def test_gui_face_shows_marker_and_na_reason(self):
        pytest.importorskip("qtpy")
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from qtpy.QtWidgets import QApplication
        _app = QApplication.instance() or QApplication([])
        from fillet.gui.spider_widget import SpiderGraphWidget
        w = SpiderGraphWidget()
        legacy = {"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12, "cumulative_hard_reads": 5000,
                  "direct_weighted_reads": 500, "evidence_reads": 10}
        w.set_node(legacy, label="legacy")
        assert w._approx is True and w._na_reasons.get("Blank ctrl") == "no blank in run"
        w.grab()
        w.set_node(dict(legacy, terminus_ct_n=5000, terminus_ga_n=5000, interior_ct_rate=0.01,
                        interior_ga_rate=0.01), ctx=make_context(alignment_mode=True))
        assert w._approx is False
        w.clear()
        assert w._na_reasons == {} and w._approx is False


_GOLDEN = Path(__file__).resolve().parent / "golden_gate_pre_spider.json"
_ADDED = {"terminus_ct_n", "terminus_ga_n", "interior_ct_rate", "interior_ga_rate", "mean_aligned_len",
          "coarse_terms_available", "coarse_breadth_200", "coarse_expected_200",
          "coarse_max_gap_200", "coarse_n_reads",
          "eco_checked", "display_relic_C", "display_relic_A", "display_relic_A_basis",
          "display_relic_A_damage_state", "display_relic_CA", "display_eco_context",
          # W11: evidence-tier scheme fields and W12 assembly-coverage fields (additive, display only)
          "tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail",
          "authenticity_tier_legacy", "coarse_cov_ge1", "coarse_cov_ge3", "coarse_ref_len", "tier_guard_reason"}
# tier-scheme display fields that legitimately differ between the legacy and the c5 scheme
_TIER_DISPLAY = {"authenticity_tier", "authenticity_badge", "authenticity_tier_pch", "n_support_lines"}


def _run_summarize(mod, tmp_path, tier_scheme="legacy"):
    from fillet.config import load_config
    from fillet.taxonomy import Taxonomy
    (tmp_path / "nodes.dmp").write_text(_NODES)
    (tmp_path / "names.dmp").write_text(_NAMES)
    tax = Taxonomy.from_paths(nodes=str(tmp_path / "nodes.dmp"), names=str(tmp_path / "names.dmp"))
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    # The golden file was frozen from the pre-redesign (legacy tier) code: legacy must reproduce it
    # byte-identically; the default "c5" may differ only in _TIER_DISPLAY (see the c5 test below).
    cfg.setdefault("authenticity", {})["tier_scheme"] = tier_scheme
    return mod.summarize_assignments(tax, _fixture_assignments(mod.ReadAssignment),
                                     sample_roles={"B": "blank"}, config=cfg)


def _enc(v):
    if isinstance(v, float) and math.isnan(v):
        return "NaN"
    if isinstance(v, float) and math.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    if isinstance(v, (list, tuple)):
        return [_enc(x) for x in v]
    if isinstance(v, dict):
        return {str(k): _enc(x) for k, x in v.items()}
    return v


class TestGateInvarianceGolden:
    """DISPLAY-ONLY: every pre-redesign TaxonSummary field (composite v1/v2, flags,
    tiers, badges, row set, ...) equals a frozen golden JSON generated from the
    pre-redesign relic_lca (tests/golden_gate_pre_spider.json). Independent of any
    *_before_* backup module."""

    def test_current_code_matches_frozen_pre_redesign_outputs(self, tmp_path):
        import importlib
        new = importlib.import_module("fillet.relic_lca")
        golden = json.loads(_GOLDEN.read_text())["rows"]
        out = _run_summarize(new, tmp_path)
        cur = {f"{r.sample_id}|{r.taxid}": {k: _enc(v) for k, v in dataclasses.asdict(r).items()} for r in out}
        assert set(cur) == set(golden) and golden
        for k, grow in golden.items():
            assert set(grow) <= set(cur[k])
            for f, gv in grow.items():
                assert cur[k][f] == (pytest.approx(gv) if isinstance(gv, float) else gv), (k, f)
            # the redesign only ADDS fields
            assert set(cur[k]) - set(grow) == _ADDED
        for f in ("composite_authenticity", "composite_authenticity_v2", "flags", "authenticity_tier",
                  "authenticity_badge"):
            assert any(f in grow for grow in golden.values())

    def test_default_c5_scheme_changes_only_tier_display_fields(self, tmp_path):
        """W11: under the default scheme "c5" every classification / gate field still equals the
        frozen golden file; only the tier display fields (_TIER_DISPLAY) may differ, plus the
        additive fields (_ADDED)."""
        import importlib
        new = importlib.import_module("fillet.relic_lca")
        golden = json.loads(_GOLDEN.read_text())["rows"]
        out = _run_summarize(new, tmp_path, tier_scheme="c5")
        cur = {f"{r.sample_id}|{r.taxid}": {k: _enc(v) for k, v in dataclasses.asdict(r).items()} for r in out}
        assert set(cur) == set(golden) and golden
        n_tier_diff = 0
        for k, grow in golden.items():
            for f, gv in grow.items():
                if f in _TIER_DISPLAY:
                    n_tier_diff += cur[k][f] != gv
                    continue
                assert cur[k][f] == (pytest.approx(gv) if isinstance(gv, float) else gv), (k, f)
            assert set(cur[k]) - set(grow) == _ADDED
            assert cur[k]["tier_scheme"] in ("c5", "")  # blank-control rows keep the neutral tier 5 (scheme "")
            # the legacy tier is always kept alongside, and equals the golden tier
            assert cur[k]["authenticity_tier_legacy"] == grow["authenticity_tier"]
        assert n_tier_diff > 0  # the fixture really exercises a scheme difference


@pytest.mark.skipif(not (Path(__file__).resolve().parents[1] / "src" / "fillet"
                         / "relic_lca_before_spider_build.py").exists(),
                    reason="pre-redesign backup module not present (removed at merge)")
class TestGateInvariance:
    """Live comparison against the pre-redesign backup module (only while it exists)."""

    def test_taxon_summary_gating_outputs_identical_and_new_fields_populated(self, tmp_path):
        import importlib
        from fillet.config import load_config
        from fillet.taxonomy import Taxonomy
        new = importlib.import_module("fillet.relic_lca")
        old = importlib.import_module("fillet.relic_lca_before_spider_build")
        (tmp_path / "nodes.dmp").write_text(_NODES)
        (tmp_path / "names.dmp").write_text(_NAMES)
        tax = Taxonomy.from_paths(nodes=str(tmp_path / "nodes.dmp"), names=str(tmp_path / "names.dmp"))
        cfg = load_config(None)
        cfg["summary"]["min_direct_reads_for_output"] = 1
        # W11: the pre-redesign backup knows only the legacy tier; compare it with scheme "legacy"
        cfg.setdefault("authenticity", {})["tier_scheme"] = "legacy"
        roles = {"B": "blank"}
        out_new = new.summarize_assignments(tax, _fixture_assignments(new.ReadAssignment),
                                            sample_roles=roles, config=cfg)
        out_old = old.summarize_assignments(tax, _fixture_assignments(old.ReadAssignment),
                                            sample_roles=roles, config=cfg)
        key = lambda r: (r.sample_id, r.taxid)  # noqa: E731
        d_new = {key(r): r for r in out_new}
        d_old = {key(r): r for r in out_old}
        assert set(d_new) == set(d_old) and d_new
        gate_fields = ["composite_authenticity", "composite_authenticity_v2", "flags", "authenticity_tier",
                       "authenticity_badge", "composite_partial", "cumulative_hard_reads",
                       "cumulative_weighted_reads", "direct_hard_reads", "mean_posterior",
                       "terminus_ct_5p", "terminus_ga_3p", "max_terminus_ct_5p", "max_terminus_ga_3p",
                       "blank_rate_ratio", "confidence_tier", "stack_concentration"]
        for k in d_new:
            for f in gate_fields:
                assert getattr(d_new[k], f) == getattr(d_old[k], f), (k, f)
        # every pre-existing field is unchanged; only the new additive fields differ
        added = {"terminus_ct_n", "terminus_ga_n", "interior_ct_rate", "interior_ga_rate", "mean_aligned_len",
                 "coarse_terms_available", "coarse_breadth_200", "coarse_expected_200",
                 "coarse_max_gap_200", "coarse_n_reads",
                 "eco_checked", "display_relic_C", "display_relic_A", "display_relic_A_basis",
                 "display_relic_A_damage_state", "display_relic_CA", "display_eco_context",
                 "tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail",
                 "authenticity_tier_legacy", "coarse_cov_ge1", "coarse_cov_ge3", "coarse_ref_len", "tier_guard_reason"}
        old_fields ={f.name for f in dataclasses.fields(old.TaxonSummary)}
        new_fields = {f.name for f in dataclasses.fields(new.TaxonSummary)}
        assert new_fields - old_fields == added
        for k in d_new:
            a, b = dataclasses.asdict(d_new[k]), dataclasses.asdict(d_old[k])
            for f in old_fields:
                if f in added:
                    continue
                av, bv = a[f], b[f]
                assert av == bv or (isinstance(av, float) and math.isnan(av) and math.isnan(bv)), (k, f)
        # the new stored fields are populated from the existing accumulators
        row = d_new[("S", "11")]
        assert row.terminus_ct_n == 40 * 3 and row.terminus_ga_n == 40 * 2
        assert row.interior_ct_rate == pytest.approx(0.0)
        assert row.interior_ga_rate > 0
        assert 45 <= row.mean_aligned_len <= 50
        # cumulative scope: the genus row pools both species
        g = d_new[("S", "10")]
        assert g.terminus_ct_n == 60 * 3 and g.cumulative_hard_reads == 60
