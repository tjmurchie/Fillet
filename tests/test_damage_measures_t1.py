"""W23 (2026-11-26): whole-read (-T 1) damage measures are reported accurately everywhere.

One test group per fix of the damage-measures audit (R/variants/DAMAGE_MEASURES_AUDIT_2026-11-26.md, section 4).
No threshold is retuned here (ancient_damage_threshold 0.05, v2 anchor 0.10, c5/c6 0.02 whole-read excess)."""
from __future__ import annotations

import csv
import json
import math
import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet.authenticity_spokes import (
    LIB_DAMAGED_EXCESS, SpokeContext, a_damage_component, context_from_fillet_connection,
    context_from_pipeline_params, make_context, mean_damage_score_text, peak_rate_text,
    pool_sample_metrics, pooled_terminal_from_pattern, spoke_panel, terminal_damage_summary,
)
from fillet.relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    """Keep one QApplication referenced for the module (an unreferenced instance is garbage-collected
    and the next widget aborts); skipped where Qt is unavailable."""
    qtwidgets = pytest.importorskip("qtpy.QtWidgets")
    app = qtwidgets.QApplication.instance() or qtwidgets.QApplication([])
    yield app


def _stored(ct, ga, bg, n=5000, **kw):
    m = dict(terminus_ct_5p=ct, terminus_ga_3p=ga, terminus_ct_n=n, terminus_ga_n=n,
             interior_ct_rate=bg, interior_ga_rate=bg, cumulative_hard_reads=n, direct_hard_reads=n)
    m.update(kw)
    return m


# ── 1. missing last_whole_read in an old file -> local (-T 0) ────────────────────────────────────

class TestAlignmentModeAssumedLocalForFiles:
    def test_params_without_key_are_local_and_flagged_assumed(self):
        c = context_from_pipeline_params({})
        assert c.alignment_mode == "local" and c.alignment_assumed is True

    def test_params_with_key_are_respected(self):
        assert context_from_pipeline_params({"last_whole_read": "True"}).alignment_mode == "whole_read"
        c = context_from_pipeline_params({"last_whole_read": "False"})
        assert c.alignment_mode == "local" and c.alignment_assumed is False

    def test_empty_fillet_connection_is_local(self):
        assert context_from_fillet_connection(sqlite3.connect(":memory:")).alignment_mode == "local"

    def test_programmatic_default_is_unchanged(self):
        assert make_context().alignment_mode == "whole_read" and make_context().alignment_assumed is True
        assert SpokeContext().alignment_mode == "whole_read"

    def test_legacy_t0_library_is_judged_damaged_with_local_knots(self):
        """audit B2: a truly damaged -T 0 library (pooled ~0.02, interior 0.01) was judged NOT damaged
        because the whole-read lib threshold (0.02 excess) was applied to a local-alignment file."""
        root = _stored(0.0206, 0.0206, 0.0105, n=200000)
        legacy = context_from_pipeline_params({}, library_metrics=root)
        assert legacy.mode == "local" and legacy.library_damaged is True
        whole = context_from_pipeline_params({"last_whole_read": "True"}, library_metrics=root)
        assert whole.library_damaged is False        # the same numbers under -T 1 are NOT damage
        p = spoke_panel(root, legacy)
        assert p.values[0] > 0.5                       # local knots: excess 0.010 -> ~0.6
        assert p.values[0] > spoke_panel(root, whole).values[0] + 0.3   # whole-read knots: ~0.2
        assert LIB_DAMAGED_EXCESS["local"] < LIB_DAMAGED_EXCESS["whole_read"]

    def test_popup_text_says_local_assumed(self):
        p = spoke_panel(_stored(0.02, 0.02, 0.0), context_from_pipeline_params({}))
        assert any("local" in t and "assumed" in t for t in p.node_tooltip)


# ── 2. no stored counts: never "damaged" from the default background ─────────────────────────────

class TestApproxBranchIsInconclusive:
    def _ctx(self):
        return make_context(alignment_mode=True, library_metrics=_stored(0.12, 0.12, 0.01, n=50000))

    def test_divergent_taxon_without_counts_is_inconclusive_not_damaged(self):
        # undamaged library, divergent taxon: pooled 0.035 over the default bg 0.01 -> excess 0.02
        m = {"terminus_ct_5p": 0.035, "terminus_ga_3p": 0.037, "cumulative_hard_reads": 4000, "mean_pident": 92.6}
        v, state, info = a_damage_component(m, self._ctx())
        assert info["approx"] is True and state == "inconclusive" and math.isnan(v)
        assert "older file" in info["inconclusive_reason"]

    def test_strong_signal_without_counts_is_damaged_in_a_damaged_library_w34(self):
        """W34: the stored pooled rate (the data the damage plot summarises) is judged when the
        library itself is damaged and the excess clears the doubled approximate threshold."""
        m = {"terminus_ct_5p": 0.19, "terminus_ga_3p": 0.19, "cumulative_hard_reads": 4000, "mean_pident": 98.5}
        v, state, info = a_damage_component(m, self._ctx())
        assert state == "damaged" and v > 0.9 and info["approx"] is True and info["approx_judged"]

    def test_strong_signal_without_counts_is_not_damaged_in_an_undamaged_library_w34(self):
        ctx = make_context(alignment_mode=True, library_metrics=_stored(0.004, 0.004, 0.004, n=50000))
        assert ctx.library_damaged is False
        m = {"terminus_ct_5p": 0.19, "terminus_ga_3p": 0.19, "cumulative_hard_reads": 4000, "mean_pident": 98.5}
        v, state, info = a_damage_component(m, ctx)
        assert state == "inconclusive" and math.isnan(v)
        assert "no damage excess" in info["inconclusive_reason"]

    def test_divergence_raises_the_assumed_background_w34(self):
        hi = {"terminus_ct_5p": 0.06, "terminus_ga_3p": 0.06, "cumulative_hard_reads": 4000, "mean_pident": 90.0}
        lo = dict(hi, mean_pident=99.5)
        ctx = self._ctx()
        assert a_damage_component(hi, ctx)[2]["bg"] > a_damage_component(lo, ctx)[2]["bg"]
        assert a_damage_component(hi, ctx)[1] == "inconclusive"     # divergence explains 0.05
        assert a_damage_component(lo, ctx)[1] == "damaged"

    def test_real_file_damaged_vs_undamaged_w34(self):
        """garg_up_bac_damage (strong C->T/G->A, whole-read, no stored counts) shows A=1; the
        undamaged library of the same run stays inconclusive. Skipped when the NAS files are absent."""
        base = Path("/path/to/data/Intermediary/username.demo/FinalV1_T1_Rerun_2026-11/variants/T1_combo_e_cls/Yukon")
        dmg = base / "garg_up_bac_damage/Libraries/garg_up_bac_damage.fillet"
        und = base / "garg_up_bac/Libraries/garg_up_bac.fillet"
        if not (dmg.exists() and und.exists()):
            pytest.skip("real files unavailable")
        for path, tid, expect in ((dmg, "9999", "damaged"), (und, "1589", "inconclusive")):
            con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
            ctx = context_from_fillet_connection(con)
            m = json.loads(con.execute("select metrics_json from summary where taxid=?", (tid,)).fetchone()[0])
            p = spoke_panel(m, ctx)
            assert p.ca.damage_state == expect
            assert (p.ca.A == 1.0) if expect == "damaged" else math.isnan(p.ca.A)

    def test_with_stored_counts_the_interior_background_decides(self):
        div = _stored(0.035, 0.037, 0.034)             # divergence: interior is equally elevated -> no excess
        assert a_damage_component(div, self._ctx())[1] != "damaged"
        dmg = _stored(0.19, 0.19, 0.02)
        assert a_damage_component(dmg, self._ctx())[1] == "damaged"

    def test_panel_wording_explains_inconclusive(self):
        from fillet.authenticity_spokes import _approx_lines
        m = {"terminus_ct_5p": 0.035, "terminus_ga_3p": 0.037, "cumulative_hard_reads": 4000}
        p = spoke_panel(m, self._ctx())
        assert p.approximate and p.ca.damage_state == "inconclusive"
        assert "inconclusive" in " ".join(_approx_lines(p)).lower()


# ── 3. peak terminal rates replace "Max damage" ───────────────────────────────────────────────────

class TestPeakRows:
    def test_summary_gated_peak_and_lower_bound(self):
        m = _stored(0.19, 0.18, 0.02, max_terminus_ct_5p=0.19, max_terminus_ga_3p=0.0,
                    damage_peak_source_taxid="9", damage_peak_source_name="Self")
        s = terminal_damage_summary(m, "9")
        assert s["peak_ct"] == pytest.approx(0.19) and s["peak_ga"] == 0.0
        assert 0.17 < s["lb_ct"] < 0.19 and s["lb_ga"] is None
        assert s["from_descendant"] is False
        assert terminal_damage_summary(m, "10")["from_descendant"] is True
        assert terminal_damage_summary(m, "10")["lb_ct"] is None      # peak measured on another taxon: no LB

    def test_text_formats_and_units(self):
        assert peak_rate_text(0.194, 0.181) == "19.4%  (95% LB 18.1%)"
        assert peak_rate_text(0.194, None) == "19.4%"
        assert peak_rate_text(0.0, None).startswith("n/a")
        assert mean_damage_score_text(0.1221) == "12.2%"

    def test_details_pane_has_peak_rows_and_no_max_damage_row(self):
        pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        from fillet.gui.main_window import TaxonDetailPanel
        panel = TaxonDetailPanel()
        node = {"taxid": "9", "name": "T", "rank": "species", "children": [],
                "metrics": _stored(0.19, 0.19, 0.02, mean_damage_score=0.12, max_damage_score=0.667,
                                   max_terminus_ct_5p=0.19, max_terminus_ga_3p=0.19, hard_reads=5000,
                                   authenticity_tier=1, authenticity_badge="*")}
        panel.show_node(node)
        labels = dict(panel._field_labels)
        assert "Max damage" not in labels and "Mean damage" not in labels
        for k in ("Mean damage (%)", "Peak C→T 5' (%)", "Peak G→A 3' (%)"):
            assert k in labels and labels[k].toolTip().strip(), k
        tip = labels["Mean damage (%)"].toolTip()
        assert ">0.1" not in tip and "NOT the Damage spoke" in tip and "no universal cut-off" in tip
        assert "wrong" not in labels["Peak C→T 5' (%)"].toolTip()
        tips = panel._FIELD_TIPS
        assert "anchor the damage estimate" not in " ".join(tips.values())

    def test_undamaged_library_peak_is_na(self):
        pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication, QLabel
        QApplication.instance() or QApplication([])
        from fillet.gui.main_window import TaxonDetailPanel
        panel = TaxonDetailPanel()
        node = {"taxid": "9", "name": "T", "rank": "species", "children": [],
                "metrics": _stored(0.008, 0.008, 0.008, mean_damage_score=0.007, max_damage_score=0.333,
                                   max_terminus_ct_5p=0.0, max_terminus_ga_3p=0.0, hard_reads=5000,
                                   authenticity_tier=3, authenticity_badge="o")}
        panel.show_node(node)
        texts = [w.text() for w in panel.findChildren(QLabel)]
        assert any(t.startswith("n/a") for t in texts)
        assert not any("0.333" in t for t in texts)        # the old Max damage value is gone


# ── 4. units and tooltips ─────────────────────────────────────────────────────────────────────────

class TestUnitsAndTooltips:
    def test_auth_panel_rows_are_percent_with_corrected_tooltips(self):
        pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        from fillet.gui.auth_panel import AuthenticationPanel
        panel = AuthenticationPanel()
        src = (ROOT / "src" / "fillet" / "gui" / "auth_panel.py").read_text(encoding="utf-8")
        assert "Diluted ~10" not in src and "Typical range: 0.01" not in src
        assert "Mean damage score (%)" in src and "NOT the Damage spoke" in src
        assert panel is not None

    def test_manual_documents_thin_auto_margin_and_legacy_tiers(self):
        text = (ROOT / "FILLET_MANUAL.md").read_text(encoding="utf-8")
        assert "thin for bacteria-heavy damaged libraries" in text
        assert "Legacy damage tier thresholds" in text

    def test_config_marks_legacy_tier_thresholds(self):
        cfg = (ROOT / "src" / "fillet" / "data" / "default_config.toml").read_text(encoding="utf-8")
        assert "LEGACY damage thresholds" in cfg and "THIN for bacteria-heavy" in cfg
        # values unchanged
        assert "damage_tier1 = 0.05" in cfg and "damage_tier2 = 0.02" in cfg and "ancient_damage_threshold = 0.05" in cfg


# ── 5. merged-node damage is pooled, not the maximum ─────────────────────────────────────────────

def _tax() -> Taxonomy:
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n")
        (Path(d) / "names.dmp").write_text("1\t|\tall\t|\t\t|\tscientific name\t|\n2\t|\tSp\t|\t\t|\tscientific name\t|\n")
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


class TestMergedPooling:
    def test_pool_helper_weights_by_hard_reads_and_skips_blanks(self):
        per = {"A": {"hard_reads": 900, "mean_damage_score": 0.02},
               "B": {"hard_reads": 100, "mean_damage_score": 0.12},
               "BLK": {"hard_reads": 50, "mean_damage_score": 0.5, "is_negative_control": True}}
        out = pool_sample_metrics(per)
        assert out["mean_damage_score"] == pytest.approx(0.03)        # not max 0.12, not the unweighted 0.07

    def test_single_sample_reproduces_its_own_value(self):
        assert pool_sample_metrics({"A": {"hard_reads": 10, "mean_damage_score": 0.07}})["mean_damage_score"] == pytest.approx(0.07)

    def test_payload_merged_mean_is_weighted_pool(self, tmp_path):
        s1 = TaxonSummary(taxid="2", name="Sp", rank="species", sample_id="S1", cumulative_hard_reads=900,
                          mean_damage_score=0.02, terminus_ct_5p=0.03, terminus_ct_n=1000)
        s2 = TaxonSummary(taxid="2", name="Sp", rank="species", sample_id="S2", cumulative_hard_reads=100,
                          mean_damage_score=0.12, terminus_ct_5p=0.19, terminus_ct_n=200)
        db_path = tmp_path / "m.sqlite"
        write_viewer_sqlite(db_path, _tax(), [], [s1, s2])
        db = ViewerDB(db_path)

        def find(n):
            if n["taxid"] == "2":
                return n
            for c in n.get("children") or []:
                r = find(c)
                if r:
                    return r
        m = find(db.payload()["tree"])["metrics"]
        assert m["mean_damage_score"] == pytest.approx(0.03)
        assert m["terminus_ct_5p"] == pytest.approx((0.03 * 1000 + 0.19 * 200) / 1200)
        # the cross-sample table reducer is the same weighted mean
        agg = db.taxon_metrics("2") if hasattr(db, "taxon_metrics") else None
        if agg:
            assert agg["mean_damage_score"] == pytest.approx(0.03)


# ── 6. position 1 is not used for display decisions ───────────────────────────────────────────────

class TestNoPositionOne:
    def test_compute_damage_pattern_returns_denominators(self):
        pat = compute_damage_pattern([("TTAAA", "CCAAA")] * 30, n_pos=5)
        assert pat["ct_5p_n"][:2] == [30, 30] and pat["ct_5p"][0] == 1.0
        assert len(pat["ga_3p_n"]) == 5

    def test_pooled_pattern_rate_and_min_obs(self):
        pat = {"ct_5p": [0.30, 0.25, 0.20, 0.15, 0.10, 0.9], "ct_5p_n": [10, 10, 10, 10, 10, 10],
               "ga_3p": [0.2] * 5, "ga_3p_n": [3] * 5}
        ct, ga = pooled_terminal_from_pattern(pat)
        assert ct == pytest.approx(0.20)                 # first 5 positions only, not position 1 (0.30)
        assert ga is None                                # 15 obs < 20: not measurable, never "0"
        assert pooled_terminal_from_pattern({"ct_5p": [0.1] * 5}) == (None, None)   # no counts

    def test_terminus_ready_emits_pooled_and_skips_unmeasurable(self):
        pytest.importorskip("qtpy")
        src = (ROOT / "src" / "fillet" / "gui" / "damage_panel.py").read_text(encoding="utf-8")
        assert "pooled_terminal_from_pattern" in src and "ct_list[0]" not in src

    def test_tree_colour_ignores_pos1_override(self):
        src = (ROOT / "src" / "fillet" / "gui" / "tree_graphics.py").read_text(encoding="utf-8")
        assert 'm["_terminus_ct"]' not in src and "pos1_ct" not in src

    def test_auth_panel_scatter_uses_stored_pooled_rate_first(self):
        pytest.importorskip("qtpy")
        from qtpy.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        from fillet.gui.auth_panel import AuthenticationPanel
        node = {"taxid": "9", "name": "T", "rank": "species",
                "metrics": {"hard_reads": 100, "best_reference_breadth": 0.5, "mean_posterior": 0.9,
                            "terminus_ct_5p": 0.12,
                            "by_sample": {"S": {"hard_reads": 100, "best_reference_breadth": 0.5,
                                                "mean_posterior": 0.9, "terminus_ct_5p": 0.12}}}}
        panel = AuthenticationPanel()
        panel.load_node(node)
        panel.update_terminus_ct({"S": 0.0}, 0.0)             # a live pos-1 style value must not override
        ys = [pt[1] for pt in panel.slots[1].figure.axes[0].collections[0].get_offsets()]
        assert ys == pytest.approx([0.12])
        assert "pooled" in panel.slots[1].figure.axes[0].get_ylabel().lower()

    def test_plot_header_is_pooled_stored_rate(self):
        from fillet.damage_plots import _pooled_header_rate
        s = TaxonSummary(taxid="2", name="Sp", rank="species", sample_id="S", terminus_ct_5p=0.194, terminus_ct_n=500,
                         terminus_ga_3p=0.0, terminus_ga_n=0)
        r, from_curve = _pooled_header_rate(s, [0.29, 0.25, 0.19, 0.14, 0.13], "ct")
        assert r == pytest.approx(0.194) and from_curve is False       # not the curve max 0.29 (position 1)
        bare = TaxonSummary(taxid="2", name="Sp", rank="species", sample_id="S")
        r2, from_curve2 = _pooled_header_rate(bare, [0.30, 0.20, 0.10, 0.0, 0.0], "ct")
        assert from_curve2 is True and r2 == pytest.approx(0.12)


# ── 7. fillet_damage.csv semantics ────────────────────────────────────────────────────────────────

class TestHoliCsv:
    def _rows(self, tmp_path, summaries):
        from fillet.report import write_holi_compat
        write_holi_compat(tmp_path, summaries)
        with (tmp_path / "fillet_damage.csv").open() as fh:
            return list(csv.DictReader(fh))

    def _s(self, **kw):
        return TaxonSummary(taxid="9", name="Sp", rank="species", sample_id="S", cumulative_hard_reads=500,
                            evidence_reads=400, **kw)

    def test_header_unchanged(self, tmp_path):
        rows = self._rows(tmp_path, [self._s()])
        assert list(rows[0].keys()) == ["sample", "tax_id", "tax_name", "tax_rank", "tax_path", "N_reads",
                                        "N_alignments", "damage", "significance", "rho_Ac", "MAP_valid"]

    def test_undamaged_library_is_not_map_valid_and_significance_is_small(self, tmp_path):
        s = self._s(mean_damage_score=0.0066, terminus_ct_5p=0.0087, terminus_ga_3p=0.0077, terminus_ct_n=3000,
                    terminus_ga_n=3000, interior_ct_rate=0.0085, interior_ga_rate=0.0080)
        r = self._rows(tmp_path, [s])[0]
        assert r["MAP_valid"] == "False" and float(r["damage"]) == pytest.approx(0.0066)
        assert float(r["significance"]) < 2.0 and r["rho_Ac"] == ""

    def test_damaged_taxon_has_large_significance_and_map_valid(self, tmp_path):
        s = self._s(mean_damage_score=0.12, terminus_ct_5p=0.19, terminus_ga_3p=0.19, terminus_ct_n=2000,
                    terminus_ga_n=2000, interior_ct_rate=0.03, interior_ga_rate=0.03,
                    max_terminus_ct_5p=0.19, max_terminus_ga_3p=0.19)
        r = self._rows(tmp_path, [s])[0]
        assert r["MAP_valid"] == "True" and float(r["significance"]) > 10

    def test_no_counts_gives_empty_significance_not_zero(self, tmp_path):
        r = self._rows(tmp_path, [self._s(mean_damage_score=0.1)])[0]
        assert r["significance"] == "" and r["MAP_valid"] == "False"

    def test_docs_describe_the_columns(self):
        text = (ROOT / "FILLET_MANUAL.md").read_text(encoding="utf-8")
        assert "mean per-read damage score" in text and "`rho_Ac` is not computed and is **empty**" in text


# ── 8. docs / changelog ───────────────────────────────────────────────────────────────────────────

def test_changelog_mentions_damage_measures_under_t1():
    # asserts on content, not on an internal work-package code (the CHANGELOG is history-neutral)
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert "damage measures reported accurately under `-T 1`" in text
