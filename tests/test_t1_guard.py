"""T1 guard (W210): a species-level T1 row is capped at T2 when (R02) its plausibility category is exactly genus_only_neutral or
(R06b) a same-family sister has >= 20x its direct reads and a median fragment >= 7 nt longer. Tier assignment only: read
assignments and every other output are untouched. Default ON, switch off with [authenticity] c6_t1_guard = false."""
from __future__ import annotations

import dataclasses
import math
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E
from fillet.relic_lca import summarize_assignments
from fillet.taxonomy import Taxonomy

import test_evidence_tier_c6 as T6

ON = E.t1_guard_settings({})
OFF = E.t1_guard_settings({"authenticity": {"c6_t1_guard": False}})


def _m(**kw):
    m = dict(rank="species", name="Taxon x", plausibility_category="extant_in_region", median_frag_len=35.0)
    m.update(kw)
    return m


# ── config / defaults ─────────────────────────────────────────────────────────

def test_defaults_in_code_and_in_default_config_agree_and_guard_is_on():
    from fillet.config import load_config
    a = load_config(None)["authenticity"]
    for k, v in E.T1_GUARD_DEFAULTS.items():
        assert a[k] == v, k
    assert a["c6_t1_guard"] is True
    assert ON == {"c6_t1_guard": True, "c6_t1_guard_r02": True, "c6_t1_guard_sister_ratio": 20.0, "c6_t1_guard_frag_diff_nt": 7.0}


@pytest.mark.parametrize("raw,expected", [(False, False), (0, False), ("false", False), ("off", False), ("0", False),
                                          (True, True), (1, True), ("true", True), ("garbage", True), (None, True)])
def test_toggle_accepts_the_usual_spellings(raw, expected):
    assert E.t1_guard_settings({"authenticity": {"c6_t1_guard": raw}})["c6_t1_guard"] is expected


def test_params_record_and_old_files_read_as_off():
    p = E.tier_params_for_record({})
    assert p["authenticity_c6_t1_guard"] == "1" and p["authenticity_c6_t1_guard_sister_ratio"] == "20.0"
    assert E.thresholds_from_params(p)["c6_t1_guard"] is True
    assert E.tier_params_for_record({"authenticity": {"c6_t1_guard": False}})["authenticity_c6_t1_guard"] == "0"
    # a file that recorded other tier settings but not the guard keys predates the guard: OFF
    old = {k: v for k, v in p.items() if "t1_guard" not in k}
    assert E.thresholds_from_params(old)["c6_t1_guard"] is False
    # nothing recorded at all: shipped defaults
    assert E.thresholds_from_params({})["c6_t1_guard"] is True


# ── the pure rule ─────────────────────────────────────────────────────────────

def test_r02_needs_the_exact_category_and_a_species_level_row():
    assert E.t1_guard_reason(_m(plausibility_category="genus_only_neutral"), None, ON)
    for cat in ("", "extant_in_region", "not_checked", "neutral_capped_x", "genus_only_neutral_x", None):
        assert E.t1_guard_reason(_m(plausibility_category=cat), None, ON) == "", cat
    assert E.t1_guard_reason(_m(plausibility_category=" Genus_Only_Neutral "), None, ON)      # case / space tolerant
    for rank in ("species", "subspecies", "strain"):
        assert E.t1_guard_reason(_m(rank=rank, plausibility_category="genus_only_neutral"), None, ON)
    for rank in ("genus", "family", "order", "no rank", "", "clade"):
        assert E.t1_guard_reason(_m(rank=rank, plausibility_category="genus_only_neutral"), None, ON) == "", rank


def test_r06b_threshold_boundaries():
    s = lambda ratio, mfl: (ratio, "Sister sp", mfl)   # noqa: E731
    assert E.t1_guard_reason(_m(median_frag_len=35.0), s(20.0, 42.0), ON)            # exactly 20x and exactly 7 nt: fires
    assert E.t1_guard_reason(_m(median_frag_len=35.0), s(19.99, 42.0), ON) == ""
    assert E.t1_guard_reason(_m(median_frag_len=35.0), s(20.0, 41.9), ON) == ""
    assert E.t1_guard_reason(_m(median_frag_len=35.0), s(500.0, 60.0), ON)
    assert E.t1_guard_reason(_m(median_frag_len=45.0), s(500.0, 40.0), ON) == ""     # the sister is SHORTER: no
    reason = E.t1_guard_reason(_m(median_frag_len=35.0, name="Rare sp"), s(210.5, 42.0), ON)
    assert "Sister sp" in reason and "210x" in reason and "42 vs 35" in reason


def test_missing_data_never_fires_the_guard():
    s = (500.0, "Sister sp", 60.0)
    assert E.t1_guard_reason(_m(), None, ON) == ""                                   # no sister
    for bad in (0.0, 0, None, "", "nan", float("nan"), -3.0):
        assert E.t1_guard_reason(_m(median_frag_len=bad), s, ON) == "", bad          # row fragment length unavailable
        assert E.t1_guard_reason(_m(), (500.0, "Sister sp", bad), ON) == "", bad     # sister fragment length unavailable
    assert E.t1_guard_reason({"rank": "species"}, s, ON) == ""                       # no median at all
    assert E.t1_guard_reason({"rank": "species"}, None, ON) == ""                    # no plausibility field at all


def test_switches_and_thresholds():
    r02 = _m(plausibility_category="genus_only_neutral")
    assert E.t1_guard_reason(r02, None, OFF) == ""
    assert E.t1_guard_reason(r02, None, E.t1_guard_settings({"authenticity": {"c6_t1_guard_r02": False}})) == ""
    sis = (30.0, "Sister sp", 50.0)
    assert E.t1_guard_reason(_m(), sis, ON)
    assert E.t1_guard_reason(_m(), sis, E.t1_guard_settings({"authenticity": {"c6_t1_guard_sister_ratio": 50}})) == ""
    assert E.t1_guard_reason(_m(), sis, E.t1_guard_settings({"authenticity": {"c6_t1_guard_sister_ratio": 0}})) == ""
    assert E.t1_guard_reason(_m(), sis, E.t1_guard_settings({"authenticity": {"c6_t1_guard_frag_diff_nt": 20}})) == ""
    assert E.t1_guard_reason(_m(median_frag_len=45.0), (30.0, "S", 50.0), E.t1_guard_settings({"authenticity": {"c6_t1_guard_frag_diff_nt": 5}}))


# ── sister search ─────────────────────────────────────────────────────────────

_NODES = ("1\t|\t1\t|\tno rank\t|\n"
          "10\t|\t1\t|\tfamily\t|\n11\t|\t10\t|\tgenus\t|\n12\t|\t11\t|\tspecies\t|\n13\t|\t11\t|\tspecies\t|\n"
          "14\t|\t13\t|\tsubspecies\t|\n15\t|\t10\t|\tgenus\t|\n16\t|\t15\t|\tspecies\t|\n"
          "20\t|\t1\t|\tfamily\t|\n21\t|\t20\t|\tgenus\t|\n22\t|\t21\t|\tspecies\t|\n"
          "30\t|\t1\t|\torder\t|\n31\t|\t30\t|\tspecies\t|\n")
_NAMES = "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in
                 [(1, "root"), (10, "Fam"), (11, "Gen"), (12, "Gen a"), (13, "Gen b"), (14, "Gen b ssp"), (15, "Gen2"),
                  (16, "Gen2 c"), (20, "Fam2"), (21, "Gen3"), (22, "Gen3 d"), (30, "Ord"), (31, "Ord orphan")])


def _taxonomy():
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(_NODES)
        (Path(d) / "names.dmp").write_text(_NAMES)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _row(taxid, name, rank, sample="S1", direct=100, frag=40.0, **kw):
    d = dict(taxid=str(taxid), name=name, rank=rank, sample_id=sample, direct_hard_reads=float(direct), median_frag_len=float(frag),
             is_negative_control=False, plausibility_category="", authenticity_tier=1)
    d.update(kw)
    return SimpleNamespace(**d)


def test_sister_is_the_most_abundant_non_nested_same_family_same_sample_lowrank_row():
    tax = _taxonomy()
    rows = [_row(12, "Gen a", "species", direct=10, frag=30),
            _row(13, "Gen b", "species", direct=300, frag=45),
            _row(14, "Gen b ssp", "subspecies", direct=900, frag=50),     # nested in Gen b, but a sister of Gen a
            _row(16, "Gen2 c", "species", direct=1000, frag=44),           # other genus, same family: counts
            _row(22, "Gen3 d", "species", direct=99999, frag=60),          # other family: never
            _row(12, "Gen a", "species", sample="S2", direct=10, frag=30),
            _row(13, "Gen b", "species", sample="S2", direct=777, frag=47, is_negative_control=True),   # blank row: ignored
            _row(11, "Gen", "genus", direct=5000, frag=41),                # an ancestor of Gen a: nested, excluded
            _row(10, "Fam", "family", direct=9999)]                        # family rank is not a sister rank
    out = E.t1_guard_sisters(rows, tax)
    ratio, name, mfl = out[("S1", "12")]
    assert (name, mfl) == ("Gen2 c", 44.0) and ratio == pytest.approx(100.0)
    # Gen b and its subspecies are nested in each other: each other's sister is not the other
    assert out[("S1", "13")][1] == "Gen2 c" and out[("S1", "14")][1] == "Gen2 c"
    assert ("S2", "12") not in out            # no valid sister in S2 (its only candidate is a blank row)
    assert ("S1", "22") not in out            # no same-family sister in Fam2
    assert E.t1_guard_sisters(rows, None) == {}


def test_sister_search_is_limited_to_the_candidates_and_skips_rows_without_reads_or_family():
    tax = _taxonomy()
    rows = [_row(12, "Gen a", "species", direct=10), _row(13, "Gen b", "species", direct=300), _row(31, "Ord orphan", "species", direct=40)]
    assert set(E.t1_guard_sisters(rows, tax, {("S1", "12")})) == {("S1", "12")}
    assert ("S1", "31") not in E.t1_guard_sisters(rows, tax)                          # no family ancestor
    rows[1].direct_hard_reads = 0.0
    assert E.t1_guard_sisters(rows, tax) == {}


# ── apply (pure tier cap) and the pipeline entry point ───────────────────────

def _t1_row(taxid, name, rank="species", sample="S1", direct=100, frag=35.0, **kw):
    """A row with the T6 helper's strong metrics (every c6 line met, so tier 1 in a damaged library)."""
    d = T6._m(rank=rank, direct_hard_reads=direct, median_frag_len=frag)
    d.update(taxid=str(taxid), name=name, sample_id=sample, is_negative_control=False, plausibility_category="", eco_checked=False,
             authenticity_tier=1)
    d.update(kw)
    return SimpleNamespace(**d)


def _annotate(rows, config=None, taxonomy=None):
    ctx = {"S1": T6._ctx(True), "S2": T6._ctx(True)}
    E.annotate_evidence_tiers(rows, config=config, ctx_by_sample=ctx, taxonomy=taxonomy)
    return {(r.sample_id, r.taxid): r for r in rows}


def test_annotate_caps_r02_and_r06b_rows_records_the_reason_and_leaves_others_at_t1():
    tax = _taxonomy()
    rows = [_t1_row(12, "Gen a", direct=100, frag=30.0),                                       # rare, short; sister 30x with longer fragments: R06b
            _t1_row(13, "Gen b", direct=3000, frag=45.0),                                      # the abundant sister: unaffected
            _t1_row(16, "Gen2 c", direct=100, frag=35.0, plausibility_category="genus_only_neutral"),   # R02
            _t1_row(22, "Gen3 d", direct=100, frag=35.0)]                                     # nothing to flag
    got = _annotate(rows, taxonomy=tax)
    assert got[("S1", "13")].authenticity_tier == 1 and got[("S1", "22")].authenticity_tier == 1
    assert got[("S1", "13")].tier_guard_reason == "" and got[("S1", "22")].tier_guard_reason == ""
    a = got[("S1", "12")]
    assert a.authenticity_tier == 2 and a.authenticity_badge == E.BADGES[2] and a.authenticity_tier_pch == E.PCH[2]
    assert "Gen b" in a.tier_guard_reason and "30x" in a.tier_guard_reason
    c = got[("S1", "16")]
    assert c.authenticity_tier == 2 and "no species-level regional or fossil record" in c.tier_guard_reason


def test_annotate_is_idempotent_and_the_guard_off_restores_every_tier():
    tax = _taxonomy()
    def make():
        return [_t1_row(12, "Gen a", direct=100, frag=30.0), _t1_row(13, "Gen b", direct=3000, frag=45.0),
                _t1_row(16, "Gen2 c", plausibility_category="genus_only_neutral")]
    on = make()
    _annotate(on, taxonomy=tax)
    tiers1 = [(r.authenticity_tier, r.tier_guard_reason) for r in on]
    _annotate(on, taxonomy=tax)
    assert [(r.authenticity_tier, r.tier_guard_reason) for r in on] == tiers1
    off = make()
    _annotate(off, config={"authenticity": {"c6_t1_guard": False}}, taxonomy=tax)
    assert [r.authenticity_tier for r in off] == [1, 1, 1] and all(r.tier_guard_reason == "" for r in off)
    assert sorted(r.authenticity_tier for r in on) == [1, 2, 2]


def test_only_a_t1_row_is_capped_never_raised_or_touched_otherwise():
    tax = _taxonomy()
    low = _t1_row(16, "Gen2 c", plausibility_category="genus_only_neutral", mean_posterior=0.5)   # not T1 to begin with
    got = _annotate([low, _t1_row(13, "Gen b")], taxonomy=tax)
    r = got[("S1", "16")]
    ref = _annotate([_t1_row(16, "Gen2 c", plausibility_category="genus_only_neutral", mean_posterior=0.5)],
                    config={"authenticity": {"c6_t1_guard": False}}, taxonomy=tax)[("S1", "16")]
    assert r.authenticity_tier == ref.authenticity_tier > 2 and r.tier_guard_reason == ""


def test_genus_rank_and_blank_rows_are_never_capped():
    tax = _taxonomy()
    genus = _t1_row(11, "Gen", rank="genus", plausibility_category="genus_only_neutral")
    blank = _t1_row(16, "Gen2 c", sample="S2", plausibility_category="genus_only_neutral")
    E.annotate_evidence_tiers([genus, blank], ctx_by_sample={"S1": T6._ctx(True), "S2": T6._ctx(True)}, negative_samples=["S2"], taxonomy=tax)
    assert genus.authenticity_tier == 1 and genus.tier_guard_reason == ""
    assert getattr(blank, "tier_guard_reason", "") == ""


def test_missing_plausibility_missing_fragments_and_missing_taxonomy_do_not_fire():
    tax = _taxonomy()
    rare = lambda **k: [_t1_row(12, "Gen a", direct=100, frag=30.0, **k), _t1_row(13, "Gen b", direct=3000, frag=45.0)]   # noqa: E731
    assert _annotate(rare(), taxonomy=tax)[("S1", "12")].authenticity_tier == 2
    assert _annotate(rare(median_frag_len=0.0), taxonomy=tax)[("S1", "12")].authenticity_tier == 1      # fragments unavailable
    assert _annotate(rare(), taxonomy=None)[("S1", "12")].authenticity_tier == 1                        # no taxonomy: R06b cannot run
    plain = [_t1_row(16, "Gen2 c", plausibility_category=cat) for cat in ("", "extant_in_region")]
    plain[1].taxid = "17"
    got = _annotate(plain, taxonomy=tax)
    assert all(r.authenticity_tier == 1 for r in got.values())                                          # plausibility not run / supported
    # no taxonomy still allows R02 (it needs none)
    assert _annotate([_t1_row(16, "Gen2 c", plausibility_category="genus_only_neutral")], taxonomy=None)[("S1", "16")].authenticity_tier == 2


def test_other_schemes_are_untouched():
    for scheme in ("c5", "legacy"):
        rows = [_t1_row(16, "Gen2 c", plausibility_category="genus_only_neutral")]
        E.annotate_evidence_tiers(rows, config={"authenticity": {"tier_scheme": scheme}}, ctx_by_sample={"S1": T6._ctx(True)}, taxonomy=_taxonomy())
        assert not getattr(rows[0], "tier_guard_reason", "")


def test_the_guard_changes_no_classification_field_in_summarize_assignments():
    base = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    off = {"authenticity": {"c6_t1_guard": False}, **base}
    on = {"authenticity": {"c6_t1_guard": True}, **base}
    reads_a, reads_b = T6._reads(), T6._reads()
    ra = {(r.sample_id, r.taxid): r for r in summarize_assignments(T6._tax(), reads_a, config=off)}
    rb = {(r.sample_id, r.taxid): r for r in summarize_assignments(T6._tax(), reads_b, config=on)}
    assert set(ra) == set(rb)
    # the per-read assignments (the input of the summary; what read2tax / FINAL_read_classifications are built from) are untouched
    assert [dataclasses.asdict(x) for x in reads_a] == [dataclasses.asdict(x) for x in reads_b] == [dataclasses.asdict(x) for x in T6._reads()]
    skip = {"authenticity_tier", "authenticity_badge", "authenticity_tier_pch", "tier_guard_reason"}
    for k in ra:
        a, b = dataclasses.asdict(ra[k]), dataclasses.asdict(rb[k])
        assert set(a) == set(b) and "tier_guard_reason" in a
        for f in a:
            if f in skip:
                continue
            assert a[f] == b[f] or (isinstance(a[f], float) and math.isnan(a[f]) and math.isnan(b[f])), (k, f)


def test_the_taxon_summary_row_has_the_new_field_empty_by_default():
    rows = summarize_assignments(T6._tax(), T6._reads(), config=T6._CFG)
    assert all(r.tier_guard_reason == "" for r in rows)
    from fillet.relic_lca import summaries_to_rows
    assert "tier_guard_reason" in summaries_to_rows(rows[:1])[0]


# ── GUI wording ───────────────────────────────────────────────────────────────

def test_tier_reason_text_and_explainer_show_the_guard_reason():
    why = "the same-family sister Gen b has 30x the reads and longer fragments (median 45 vs 30 nt): possible nearest-relative substitution"
    m = dict(T6._m(), authenticity_tier=2, tier_scheme="c6", tier_guard_reason=why,
             tier_lines_detail="damage=met;coverage=met;posterior=met;reads=met;blank=na;robustness=met;identity=met;eco=na;damage_state=damaged")
    assert S.tier_reason_text(m) == f"capped at T2: {why}"
    assert "capped at T2" in S.node_tier_phrase(m) and why in S.node_tier_short(m)
    assert "capped at T2" in S.tier_tooltip_text(m)
    # a T1 or an unguarded T2 does not claim it
    assert S.tier_reason_text(dict(m, authenticity_tier=1)) == ""
    assert "T1 guard" not in S.tier_tooltip_text(dict(m, tier_guard_reason=""))
    # nothing recorded (older files): the old wording logic is used
    assert "nearest-relative" not in S.tier_reason_text(dict(m, tier_guard_reason=""))


# ── .fillet round trip (recorded, backwards compatible, merged nodes) ─────────

def _vassign(sid):
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(read_id="r1", sample_id=sid, assigned_taxid="2", assigned_name="", assigned_rank="",
                          posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
                          best_hit_taxid="2", best_hit_name="", best_bitscore=300.0, best_pident=95.0,
                          best_qcov=0.9, best_evalue=0.0, best_subject_id="acc1", lca_taxid="2", lca_name="")


def _node(tree, tid):
    if tree["taxid"] == tid:
        return tree
    for c in tree["children"]:
        f = _node(c, tid)
        if f:
            return f
    return None


def _payload_metrics(tmp_path, summaries):
    from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
    p = tmp_path / "v.sqlite"
    write_viewer_sqlite(p, _taxonomy_for_viewer(), [_vassign(s.sample_id) for s in summaries], summaries)
    db = ViewerDB(p)
    try:
        return _node(db.payload()["tree"], "2")["metrics"]
    finally:
        db.close()


def _taxonomy_for_viewer():
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n")
        (Path(d) / "names.dmp").write_text("1\t|\tall\t|\t\t|\tscientific name\t|\n2\t|\tTestSpecies\t|\t\t|\tscientific name\t|\n")
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _ts(sid, tier, reason=""):
    from fillet.relic_lca import TaxonSummary
    return TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id=sid, authenticity_tier=tier, authenticity_badge=str(tier),
                        tier_scheme="c6", tier_lines_met=6, tier_lines_assessable=6, tier_lines_detail="d" + sid,
                        tier_guard_reason=reason)


def test_the_reason_is_recorded_in_the_fillet_file_and_shown_by_the_gui_helpers(tmp_path):
    why = "no species-level regional or fossil record for TestSpecies (only genus-level evidence), so a nearest-relative substitution cannot be ruled out"
    m = _payload_metrics(tmp_path, [_ts("S1", 2, why)])
    assert m["tier_guard_reason"] == why and m["authenticity_tier"] == 2
    assert S.tier_reason_text(m) == f"capped at T2: {why}"


def test_old_fillet_files_without_the_field_still_load(tmp_path):
    m = _payload_metrics(tmp_path, [_ts("S1", 2)])
    assert m.get("tier_guard_reason", "") == ""
    m.pop("tier_guard_reason", None)                       # a file written before the field existed
    assert "capped at T2: no species" not in S.tier_reason_text(m)


def test_a_merged_node_carries_the_reason_of_its_worst_tier_sample(tmp_path):
    m = _payload_metrics(tmp_path, [_ts("S1", 1), _ts("S2", 2, "because of S2")])
    assert m["authenticity_tier"] == 2 and m["tier_guard_reason"] == "because of S2"
    m = _payload_metrics(tmp_path, [_ts("S1", 2, "because of S1"), _ts("S2", 1)])
    assert m["authenticity_tier"] == 2 and m["tier_guard_reason"] == "because of S1"


# ── CLI / config / wizard ─────────────────────────────────────────────────────

def test_cli_passes_the_taxonomy_to_the_tier_step():
    import inspect
    import fillet.cli as cli
    import fillet.relic_lca as rl
    assert "taxonomy=tax" in inspect.getsource(cli).split("annotate_evidence_tiers as _annotate_tiers")[1][:400]
    assert "taxonomy=taxonomy" in inspect.getsource(rl.summarize_assignments)


def test_no_t1_guard_cli_flag_switches_the_guard_off():
    import argparse
    import fillet.cli as cli
    ns = argparse.Namespace(t1_guard_off=True)
    cfg = cli.apply_config_overrides({}, ns)
    assert cfg["authenticity"]["c6_t1_guard"] is False
    assert E.t1_guard_settings(cfg)["c6_t1_guard"] is False
    assert "authenticity" not in cli.apply_config_overrides({}, argparse.Namespace(t1_guard_off=False))
    import inspect
    assert '"--no-t1-guard"' in inspect.getsource(cli)


def test_no_t1_guard_is_forwarded_by_batch_metagenome_and_workflow():
    import inspect
    import fillet.cli as cli
    import fillet.metagenome as mg
    src = inspect.getsource(cli)
    assert src.count('"t1_guard_off": getattr(args, "t1_guard_off", False)') == 3   # batch, metagenome, batch-metagenome overrides
    assert 't1_guard_off=getattr(args, "t1_guard_off", False)' in src             # workflow -> classify namespace
    assert 'classify_args.t1_guard_off = bool(_overrides.get("t1_guard_off", False))' in inspect.getsource(mg)


def test_a_sister_in_another_sample_never_caps_a_row_in_a_multi_sample_run():
    tax = _taxonomy()
    rows = [_t1_row(12, "Gen a", sample="S1", direct=100, frag=30.0),
            _t1_row(13, "Gen b", sample="S2", direct=3000, frag=45.0)]    # the abundant sister lives in S2 only
    got = _annotate(rows, taxonomy=tax)
    assert got[("S1", "12")].authenticity_tier == 1 and got[("S1", "12")].tier_guard_reason == ""
    rows.append(_t1_row(13, "Gen b", sample="S1", direct=3000, frag=45.0))   # now it is in S1 as well
    got = _annotate(rows, taxonomy=tax)
    assert got[("S1", "12")].authenticity_tier == 2 and got[("S2", "13")].authenticity_tier == 1


def test_a_config_file_can_switch_the_guard_off(tmp_path):
    from fillet.config import load_config
    p = tmp_path / "c.toml"
    p.write_text("[authenticity]\nc6_t1_guard = false\n")
    cfg = load_config(p)
    assert cfg["authenticity"]["c6_t1_guard"] is False and cfg["authenticity"]["c6_t1_guard_sister_ratio"] == 20
    assert E.t1_guard_settings(cfg)["c6_t1_guard"] is False
    assert E.tier_params_for_record(cfg)["authenticity_c6_t1_guard"] == "0"


def test_wizard_catalogue_has_the_toggle_on_the_advanced_page_with_help_text():
    from fillet.wizard import optionrows as rows
    from fillet.wizard.catalogue import load_catalogue
    cat = load_catalogue()
    rec = cat.find("config.authenticity.c6_t1_guard")
    assert rec is not None and rec.page == "advanced" and rec.level == "common"
    assert rows.editor_kind(rec) == "bool"
    assert rec.label == "Tier 1 guard" and rec.summary and rec.why_default and rec.risk and rec.when_to_change
    for k in ("c6_t1_guard_r02", "c6_t1_guard_sister_ratio", "c6_t1_guard_frag_diff_nt"):
        assert cat.find(f"config.authenticity.{k}") is not None, k
    assert any(r.id == rec.id for r in rows.advanced_records("batch"))
    from fillet.wizard.state import WizardState
    st = WizardState(workflow="batch")
    assert st.get_config("authenticity", "c6_t1_guard") is True and not st.changed_config()


def test_wizard_toggle_off_is_written_to_the_run_config_and_default_is_not():
    from fillet.wizard.emit import build_config_toml
    from fillet.wizard.state import WizardState
    st = WizardState(workflow="batch")
    assert build_config_toml(st) is None
    assert st.set_config("authenticity", "c6_t1_guard", True) is False                      # equal to the default: dropped
    assert st.set_config("authenticity", "c6_t1_guard", False) is True and st.get_config("authenticity", "c6_t1_guard") is False
    text = build_config_toml(st)
    assert "c6_t1_guard = false" in text and "[authenticity]" in text and "Tier 1 guard" in text

