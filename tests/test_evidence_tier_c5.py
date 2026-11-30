"""Evidence tier scheme "c5" (W11, 2026-11-26): assessable-line renormalisation, damage gate,
reachability, legacy identity, config keys, pipeline_params record, merged-node pooling,
RELIC wording, W12 assembly-coverage fields. The tier is display / output selection only."""
from __future__ import annotations

import inspect
import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E
from fillet.relic_lca import ReadAssignment, TaxonSummary, summarize_assignments
from fillet.taxonomy import Taxonomy

ST = E.c5_settings({})
T0 = E.t0_settings({})


def _m(rate=0.15, n=2000, **kw):
    m = dict(terminus_ct_5p=rate, terminus_ga_3p=rate, terminus_ct_n=n, terminus_ga_n=n,
             interior_ct_rate=0.01, interior_ga_rate=0.01, mean_posterior=0.95, direct_hard_reads=100,
             cumulative_hard_reads=100, best_reference_breadth=0.5, mean_windows_per_ref=8.0,
             coverage_gini=0.2, stack_concentration=0.05, evidence_reads=100, mean_damage_score=0.1, flags="")
    m.update(kw)
    return m


def _ctx(damaged: bool, negatives: bool = False, udg: str = "none"):
    e = 0.13 if damaged else 0.0
    return S.SpokeContext(alignment_mode="whole_read", library_damaged=damaged, library_reference_excess=e,
                          library_excess=e, has_negative_control=negatives, udg_treatment=udg)


def _ev(m, ctx):
    return E.evaluate_c5(m, ctx, ST, T0)


# ── assessable-line renormalisation ──────────────────────────────────────────

def test_only_assessable_lines_are_counted():
    r = _ev(_m(), _ctx(True))
    # damage, coverage, posterior, reads assessable; blank (no negatives), support (no table), stacking: not
    assert (r["met"], r["assessable"], r["tier"]) == (4, 4, 1)
    assert r["lines"]["blank"] is None and r["lines"]["support"] is None and r["lines"]["stacking"] is None


def test_missing_blank_control_and_tables_are_never_penalised():
    with_neg = _ev(_m(), _ctx(True, negatives=True))
    assert with_neg["assessable"] == 5 and with_neg["lines"]["blank"] is True
    assert _ev(_m(), _ctx(True))["tier"] == with_neg["tier"] == 1


def test_one_unmet_line_gives_t2_two_unmet_t3_and_all_unmet_t5():
    ctx = _ctx(True)
    assert _ev(_m(direct_hard_reads=10), ctx)["tier"] == 2          # reads unmet only
    assert _ev(_m(direct_hard_reads=10, mean_posterior=0.5), ctx)["tier"] == 3
    weak = dict(direct_hard_reads=10, mean_posterior=0.5, best_reference_breadth=0.0, mean_windows_per_ref=0.0,
                coverage_gini=1.0, stack_concentration=1.0)
    r = _ev(_m(**weak), ctx)              # damage still met -> one met line, rest unmet -> T4
    assert (r["met"], r["tier"]) == (1, 4)
    r5 = _ev(_m(rate=0.01, **weak), ctx)  # below-library damage too: nothing met -> T5
    assert (r5["met"], r5["tier"]) == (0, 5)


def test_thresholds_are_the_documented_ones_and_inclusive():
    ctx = _ctx(True)
    assert (ST["c5_min_posterior"], ST["c5_min_direct_reads"], ST["c5_min_coverage"]) == (0.90, 50, 0.40)
    assert _ev(_m(mean_posterior=0.90, direct_hard_reads=50), ctx)["tier"] == 1
    assert _ev(_m(mean_posterior=0.8999), ctx)["tier"] == 2
    assert _ev(_m(direct_hard_reads=49), ctx)["tier"] == 2


def test_support_is_a_bonus_line_never_a_penalty():
    ctx = _ctx(True)
    r = _ev(_m(eco_support=True), ctx)
    assert r["lines"]["support"] is True and (r["met"], r["assessable"]) == (5, 5)
    r2 = _ev(_m(pal_support=True, direct_hard_reads=10), ctx)
    assert r2["tier"] == 2 and r2["met"] == 4 and r2["assessable"] == 5


def test_stacking_warning_is_one_extra_unmet_line():
    r = _ev(_m(flags="stacked_locus_warning"), _ctx(True))
    assert r["lines"]["stacking"] is False and r["assessable"] == 5 and r["tier"] == 2


def test_blank_line_uses_fraction_and_the_blank_veto():
    ctx = _ctx(True, negatives=True)
    assert _ev(_m(blank_fraction=0.30), ctx)["lines"]["blank"] is False
    assert _ev(_m(blank_fraction=0.05), ctx)["lines"]["blank"] is True
    # within the fraction limit but demonstrably blank-enriched with many blank reads: veto -> unmet
    veto = _m(blank_fraction=0.09, blank_rate_ratio=20.0, negative_weighted_reads=500.0)
    assert S.blank_veto_cap(S._blank_terms(veto, ctx)[1], S._blank_terms(veto, ctx)[0]) is not None
    assert _ev(veto, ctx)["lines"]["blank"] is False


def test_t0_rules_unchanged():
    ctx = _ctx(True, negatives=True)
    assert _ev(_m(flags="user_contaminant"), ctx)["tier"] == 0
    assert _ev(_m(blank_fraction=0.6), ctx)["tier"] == 0
    assert _ev(_m(negative_weighted_reads=5.0, blank_rate_ratio=3.0), ctx)["tier"] == 0
    assert _ev(_m(negative_weighted_reads=2.0, blank_rate_ratio=9.0), ctx)["tier"] != 0  # < 3 blank reads


# ── damage gate ──────────────────────────────────────────────────────────────

def test_below_library_damage_caps_at_t4():
    r = _ev(_m(rate=0.01), _ctx(True))
    assert r["damage_state"] == "below_library" and r["lines"]["damage"] is False
    assert r["tier"] == 4 and r["cap_applied"] and "cap=4" in r["detail"]


def test_inconclusive_damage_caps_at_t3():
    r = _ev(_m(rate=0.03, n=20), _ctx(True))
    assert r["damage_state"] == "inconclusive" and r["lines"]["damage"] is None
    assert r["tier"] == 3


def test_unmeasurable_damage_in_a_damaged_library_caps_at_t3():
    r = _ev(_m(n=2), _ctx(True))
    assert r["tier"] == 3 and "na_in_damaged_library" in r["detail"]


def test_undamaged_library_caps_at_t2_even_with_everything_met():
    r = _ev(_m(rate=0.01, eco_support=True, pal_support=True, fos_support=True), _ctx(False))
    assert (r["met"], r["assessable"]) == (6, 6) or r["assessable"] == r["met"]
    assert r["tier"] == 2 and r["cap_applied"]


def test_udg_treated_library_caps_at_t2():
    r = _ev(_m(), _ctx(True, udg="full"))
    assert r["tier"] == 2 and r["lines"]["damage"] is None


def test_cap_never_improves_a_worse_tier():
    r = _ev(_m(mean_posterior=0.1, direct_hard_reads=1), _ctx(False))
    assert r["tier"] >= 3  # lines already give T3+; the T2 cap must not lift it


def test_t1_reachable_in_damaged_library_without_blank_or_eco_tables():
    r = _ev(_m(), _ctx(True))
    assert r["tier"] == 1
    assert r["lines"]["blank"] is None and r["lines"]["support"] is None


def test_caps_are_configurable():
    st = E.c5_settings({"authenticity": {"c5_cap_undamaged_library": 3, "c5_min_direct_reads": 5}})
    r = E.evaluate_c5(_m(direct_hard_reads=5, rate=0.01), _ctx(False), st, T0)
    assert r["tier"] == 3


# ── scheme selection, config keys ────────────────────────────────────────────

def test_default_scheme_is_c6_and_c5_legacy_are_selectable():
    # W24: the default moved from c5 to c6; c5 and legacy stay selectable
    assert E.tier_scheme_from_config({}) == "c6"
    assert E.tier_scheme_from_config(None) == "c6"
    assert E.tier_scheme_from_config({"authenticity": {"tier_scheme": "c5"}}) == "c5"
    assert E.tier_scheme_from_config({"authenticity": {"tier_scheme": "legacy"}}) == "legacy"
    assert E.tier_scheme_from_config({"authenticity": {"tier_scheme": " C5 "}}) == "c5"
    with pytest.raises(ValueError):
        E.tier_scheme_from_config({"authenticity": {"tier_scheme": "bogus"}})


def test_default_config_toml_exposes_every_tier_key_with_matching_defaults():
    from fillet.config import load_config
    a = load_config(None)["authenticity"]
    assert a["tier_scheme"] == "c6"
    for k, v in list(E.C5_DEFAULTS.items()) + list(E.C6_DEFAULTS.items()):
        assert a[k] == v, k
    for k, v in E.LEGACY_DEFAULTS.items():
        assert a[k] == v, k
    text = (Path(E.__file__).parent / "data" / "default_config.toml").read_text()
    for k in list(E.C5_DEFAULTS) + list(E.C6_DEFAULTS) + list(E.LEGACY_DEFAULTS) + ["tier_scheme"]:
        assert k in text
    assert "DISPLAY and OUTPUT-SELECTION" in text


# ── summarize_assignments end to end ─────────────────────────────────────────

_NODES = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tgenus\t|\n3\t|\t2\t|\tspecies\t|\n"
_NAMES = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tGen\t|\t\t|\tscientific name\t|\n"
          "3\t|\tGen sp\t|\t\t|\tscientific name\t|\n")


def _tax():
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(_NODES)
        (Path(d) / "names.dmp").write_text(_NAMES)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _reads(n=60, damage=0.15, sid="S1"):
    return [ReadAssignment(
        read_id=f"{sid}r{i}", sample_id=sid, assigned_taxid="3", assigned_name="Gen sp", assigned_rank="species",
        lca_taxid="3", lca_name="Gen sp", posterior=0.95, entropy=0.05, status="assigned", reason="",
        n_hits_raw=3, n_hits_used=3, best_hit_taxid="3", best_hit_name="Gen sp", best_bitscore=300.0,
        best_pident=98.0, best_qcov=0.95, best_aln_len=50, best_subject_id="REF_A",
        best_sstart=(i % 40) * 120 + 1, best_send=(i % 40) * 120 + 50, best_slen=5000,
        damage_ct_5p=damage, damage_ga_3p=damage, damage_score=damage, damage_computable=True,
    ) for i in range(n)]


def test_summarize_c5_populates_fields_and_keeps_legacy_tier():
    cfg = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(_tax(), _reads(), config={"authenticity": {"tier_scheme": "c5"}, **cfg})
    row = next(r for r in rows if r.taxid == "3")
    assert row.tier_scheme == "c5"
    assert 0 <= row.tier_lines_met <= row.tier_lines_assessable <= 7
    assert row.n_support_lines == row.tier_lines_met
    assert "damage=" in row.tier_lines_detail and "posterior=" in row.tier_lines_detail
    leg = summarize_assignments(_tax(), _reads(), config={"authenticity": {"tier_scheme": "legacy"}, **cfg})
    lrow = next(r for r in leg if r.taxid == "3")
    assert row.authenticity_tier_legacy == lrow.authenticity_tier
    assert lrow.tier_scheme == "legacy" and lrow.tier_lines_assessable == 7
    assert lrow.authenticity_tier == lrow.authenticity_tier_legacy


def test_legacy_scheme_output_equals_old_definition_on_every_field_but_additive_ones():
    """Legacy mode: every pre-existing field equals the c5 run's value except the tier display fields."""
    cfg = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    c5 = {(r.sample_id, r.taxid): r for r in summarize_assignments(_tax(), _reads(), config=cfg)}
    lg = {(r.sample_id, r.taxid): r for r in summarize_assignments(
        _tax(), _reads(), config={"authenticity": {"tier_scheme": "legacy"}, **cfg})}
    assert set(c5) == set(lg)
    skip = {"authenticity_tier", "authenticity_badge", "authenticity_tier_pch", "n_support_lines",
            "tier_scheme", "tier_lines_met", "tier_lines_assessable", "tier_lines_detail"}
    import dataclasses, math
    for k in c5:
        a, b = dataclasses.asdict(c5[k]), dataclasses.asdict(lg[k])
        for f in a:
            if f in skip:
                continue
            av, bv = a[f], b[f]
            assert av == bv or (isinstance(av, float) and math.isnan(av) and math.isnan(bv)), (k, f)


def test_annotate_is_idempotent_and_honours_negative_samples():
    cfg = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(_tax(), _reads() + _reads(5, 0.0, "B"), sample_roles={"B": "blank"}, config=cfg)
    before = [(r.sample_id, r.taxid, r.authenticity_tier, r.tier_lines_detail) for r in rows]
    E.annotate_evidence_tiers(rows, config=cfg, negative_samples={"B"})
    assert before == [(r.sample_id, r.taxid, r.authenticity_tier, r.tier_lines_detail) for r in rows]
    assert all(r.authenticity_tier == 5 for r in rows if r.sample_id == "B")


# ── pipeline_params record ───────────────────────────────────────────────────

def test_tier_params_are_recorded_with_effective_values():
    rec = E.tier_params_for_record({"authenticity": {"tier_scheme": "c5", "c5_min_direct_reads": 80,
                                                     "min_posterior": 0.8},
                                    "summary": {"blank_rate_ratio_reject": 4.0}})
    assert rec["authenticity_tier_scheme"] == "c5"
    assert rec["authenticity_c5_min_direct_reads"] == "80"
    assert rec["authenticity_c5_min_coverage"] == "0.4"
    assert rec["authenticity_min_posterior"] == "0.8"
    assert rec["summary_blank_rate_ratio_reject"] == "4.0"
    assert all(isinstance(v, str) for v in rec.values())
    back = E.thresholds_from_params(rec)
    assert back["tier_scheme"] == "c5" and back["c5_min_direct_reads"] == 80 and back["recorded"] is True
    assert E.thresholds_from_params({})["tier_scheme"] == "legacy"  # old files: legacy


def test_metagenome_records_tier_params_into_classify_stage():
    import fillet.metagenome as mg
    src = inspect.getsource(mg)
    assert "tier_params_for_record" in src and "write_pipeline_params(sqlite_path, \"classify\", _params)" in src
    assert src.index("tier_params_for_record") < src.index("write_pipeline_params(sqlite_path, \"classify\", _params)")


def test_cli_reapplies_tiers_after_the_display_scores():
    import fillet.cli as cli
    src = inspect.getsource(cli)
    assert "annotate_evidence_tiers" in src


# ── merged-node pooling in the viewer payload ────────────────────────────────

def _vtax() -> Taxonomy:
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n")
        (Path(d) / "names.dmp").write_text(
            "1\t|\tall\t|\t\t|\tscientific name\t|\n2\t|\tTestSpecies\t|\t\t|\tscientific name\t|\n")
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _vassign(sid):
    return ReadAssignment(read_id="r1", sample_id=sid, assigned_taxid="2", assigned_name="", assigned_rank="",
                          posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
                          best_hit_taxid="2", best_hit_name="", best_bitscore=300.0, best_pident=95.0,
                          best_qcov=0.9, best_evalue=0.0, best_subject_id="acc1", lca_taxid="2", lca_name="")


def _find(tree, tid):
    if tree["taxid"] == tid:
        return tree
    for c in tree["children"]:
        f = _find(c, tid)
        if f:
            return f
    return None


def _payload(tmp_path, summaries):
    from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
    p = tmp_path / "v.sqlite"
    write_viewer_sqlite(p, _vtax(), [_vassign(s.sample_id) for s in summaries], summaries)
    return _find(ViewerDB(p).payload()["tree"], "2")["metrics"]


def _ts(sid, tier, met, ass, **kw):
    return TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id=sid, authenticity_tier=tier,
                        authenticity_badge=str(tier), tier_scheme="c5", tier_lines_met=met,
                        tier_lines_assessable=ass, tier_lines_detail=f"d{sid}", authenticity_tier_legacy=3, **kw)


def test_merged_node_lines_come_from_the_worst_tier_sample(tmp_path):
    m = _payload(tmp_path, [_ts("S1", 1, 4, 4), _ts("S2", 3, 2, 5)])
    assert m["authenticity_tier"] == 3
    assert (m["tier_lines_met"], m["tier_lines_assessable"]) == (2, 5)
    assert m["n_support_lines"] == 2 and m["tier_scheme"] == "c5" and m["tier_sample_id"] == "S2"
    assert m["tier_lines_detail"] == "dS2"


def test_merged_node_tie_takes_the_sample_with_fewer_lines_met(tmp_path):
    m = _payload(tmp_path, [_ts("S1", 2, 4, 5), _ts("S2", 2, 3, 5)])
    assert (m["tier_lines_met"], m["tier_lines_assessable"], m["tier_sample_id"]) == (3, 5, "S2")


def test_merged_node_excludes_blank_samples_from_the_lines(tmp_path):
    m = _payload(tmp_path, [_ts("S1", 2, 4, 5), _ts("B1", 5, 0, 5, is_negative_control=True)])
    assert (m["authenticity_tier"], m["tier_lines_met"], m["tier_lines_assessable"]) == (2, 4, 5)


def test_merged_node_legacy_file_without_tier_fields_uses_stored_count_over_7(tmp_path):
    s = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1",
                     authenticity_tier=3, authenticity_badge="3", n_support_lines=2)
    # a pre-W11 file: the per-sample metrics carry no tier_lines_* (met stored as -1 here)
    m = _payload(tmp_path, [s])
    assert (m["tier_lines_met"], m["tier_lines_assessable"], m["n_support_lines"]) == (2, 7, 2)


def test_n_support_lines_no_longer_rederived_as_eco_pal_fos_count(tmp_path):
    s = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1", eco_support=True,
                     authenticity_tier=2, authenticity_badge="2", n_support_lines=5, tier_scheme="legacy",
                     tier_lines_met=5, tier_lines_assessable=7)
    assert _payload(tmp_path, [s])["n_support_lines"] == 5   # the old code re-derived 1 (eco only)


# ── RELIC wording, overview text, W12 fields ─────────────────────────────────

def test_relic_lca_uses_the_single_official_expansion():
    import fillet.relic_lca as rl
    doc = rl.__doc__
    assert S.RELIC_FULLNAME in doc.replace("\n", " ")
    src = inspect.getsource(rl)
    for old in ("Ranked " + "Evidence" + " Likelihood", "Evidence" + " Likelihoods for Informed"):   # split: the repo-wide acronym guard scans this file
        assert old not in src
    assert S.RELIC_FULLNAME in (rl.RelicLCAClassifier.__doc__ or "")


def test_overview_registers_c5_and_keeps_legacy_text():
    from fillet import relic_overview as ro
    c5 = " ".join(ro.tier_explanation_text("c5"))
    assert "provisional" in c5 and "simulated benchmark" in c5
    assert "0.4" in c5 and "0.9" in c5 and "50 reads" in c5
    assert "T1: every assessable line is met" in c5 and "T2" in c5 and "T0" in c5
    assert "damage gate" in c5.lower()
    legacy = " ".join(ro.tier_explanation_text("legacy"))
    assert "seven" in legacy and "n/7" in legacy
    assert ro.tier_explanation_text(None) == ro.tier_explanation_text("c6")   # W51 M8: None = shipped default (c6)


def test_overview_c5_text_follows_recorded_thresholds():
    from fillet import relic_overview as ro
    txt = " ".join(ro._c5_tier_text({"c5_min_direct_reads": 80, "c5_min_posterior": 0.95}))
    assert "at least 80 reads" in txt and "at least 0.95" in txt


def test_w12_coarse_coverage_fields_populated_and_serialised(tmp_path):
    cfg = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    rows = summarize_assignments(_tax(), _reads(), config=cfg)
    row = next(r for r in rows if r.taxid == "3")
    assert row.coarse_ref_len == 5000 and 0.0 < row.coarse_cov_ge1 <= 1.0
    assert 0.0 <= row.coarse_cov_ge3 <= row.coarse_cov_ge1
    d = TaxonSummary(taxid="9", name="x", rank="species", sample_id="S")
    assert (d.coarse_cov_ge1, d.coarse_cov_ge3, d.coarse_ref_len) == (-1.0, -1.0, 0)  # not computed default
    m = _payload(tmp_path, [_ts("S1", 2, 3, 3)])
    assert m["by_sample"]["S1"]["coarse_cov_ge1"] == -1.0 and m["by_sample"]["S1"]["coarse_ref_len"] == 0
    # round trip of a computed value through the viewer
    s = _ts("S1", 2, 3, 3, coarse_cov_ge1=0.9, coarse_cov_ge3=0.4, coarse_ref_len=16569)
    mm = _payload(tmp_path, [s])
    by = mm["by_sample"]["S1"]
    assert (by["coarse_cov_ge1"], by["coarse_cov_ge3"], by["coarse_ref_len"]) == (0.9, 0.4, 16569)
