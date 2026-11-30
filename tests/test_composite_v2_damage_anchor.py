"""composite_authenticity_v2 damage anchor follows the LAST alignment mode.

Whole-read alignment (lastal -T 1) reports pooled terminal damage rates ~4x those of
local alignment, saturating the v2 damage term at the 0.10 anchor for every row; the
anchor is now a [summary] knob (composite_v2_damage_anchor / _whole_read) that
cmd_classify resolves from the run's alignment mode.
"""
import argparse

import pytest

from fillet.cli import _resolve_composite_v2_damage_anchor
from fillet.config import load_config
from fillet.relic_lca import (
    COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT,
    COMPOSITE_V2_DAMAGE_ANCHOR_WHOLE_READ_DEFAULT,
    ReadAssignment,
    TaxonSummary,
    _composite_authenticity_v2,
    summarize_assignments,
)
from fillet.taxonomy import Taxon, Taxonomy


def _row(ct=0.16, ga=0.16, mean_dmg=0.0, evidence_reads=100, posterior=1.0):
    """A row without coverage terms (coverage_terms_available False): v2 = weighted mean of
    posterior (0.04), damage (0.15) and reads (0.18) terms only, so the damage effect is exact."""
    return TaxonSummary(
        taxid="7", name="Fam", rank="family", sample_id="s1",
        direct_hard_reads=10, direct_weighted_reads=10.0, cumulative_hard_reads=10,
        cumulative_weighted_reads=10.0, mean_posterior=posterior, conflicted_reads=0,
        evidence_reads=evidence_reads, terminus_ct_5p=ct, terminus_ga_3p=ga,
        mean_damage_score=mean_dmg, coverage_terms_available=False,
    )


def _expected_v2(dmg_ok, posterior=1.0, evidence_reads=100):
    import math
    post_ok = min(1.0, max(0.0, posterior))
    reads_ok = min(1.0, math.log10(max(evidence_reads, 1)) / 4.0)
    return (0.04 * post_ok + 0.15 * dmg_ok + 0.18 * reads_ok) / (0.04 + 0.15 + 0.18)


def test_defaults_are_the_documented_calibrations():
    assert COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT == pytest.approx(0.10)
    # whole-read default = local calibration (gate unchanged): re-anchoring to 0.40 was measured to
    # behave like a uniform ~0.59 v2 bar (2026-11 targeted-gate engagement), so it is opt-in only
    assert COMPOSITE_V2_DAMAGE_ANCHOR_WHOLE_READ_DEFAULT == pytest.approx(0.10)
    cfg = load_config(None)["summary"]
    assert cfg["composite_v2_damage_anchor"] == pytest.approx(0.10)
    assert cfg["composite_v2_damage_anchor_whole_read"] == pytest.approx(0.10)


def test_default_anchor_reproduces_previous_hardcoded_formula():
    """Not passing damage_anchor == passing 0.10 == the former hard-coded '/ 0.10' (terminus) and
    '/ 0.05' (mean_damage_score fallback) scales, so existing runs are byte-for-byte unchanged."""
    row = _row(ct=0.036, ga=0.044)                       # local-alignment-like pooled rates
    s_default, _ = _composite_authenticity_v2(row)
    s_explicit, _ = _composite_authenticity_v2(row, damage_anchor=0.10)
    assert s_default == pytest.approx(s_explicit)
    assert s_default == pytest.approx(_expected_v2((0.036 + 0.044) / 2 / 0.10))
    fallback = _row(ct=0.0, ga=0.0, mean_dmg=0.03)
    s_fb, _ = _composite_authenticity_v2(fallback)
    assert s_fb == pytest.approx(_expected_v2(0.03 / 0.05))


def test_whole_read_anchor_desaturates_the_damage_term():
    """Whole-read pooled rates (0.16/0.16) saturate the 0.10 anchor (dmg_ok 1.0) and give the
    row the full +0.15 damage weight; at the 0.40 anchor the same rates score dmg_ok 0.40."""
    row = _row(ct=0.16, ga=0.16)
    s10, _ = _composite_authenticity_v2(row, damage_anchor=0.10)
    s40, _ = _composite_authenticity_v2(row, damage_anchor=0.40)
    assert s10 == pytest.approx(_expected_v2(1.0))
    assert s40 == pytest.approx(_expected_v2(0.40))
    assert s10 - s40 == pytest.approx(0.15 * 0.6 / 0.37)
    # the mean_damage_score fallback keeps its 2:1 ratio to the terminus anchor
    fb = _row(ct=0.0, ga=0.0, mean_dmg=0.10)
    assert _composite_authenticity_v2(fb, damage_anchor=0.40)[0] == pytest.approx(_expected_v2(0.10 / 0.20))


def test_invalid_anchor_falls_back_to_default():
    row = _row(ct=0.16, ga=0.16)
    assert _composite_authenticity_v2(row, damage_anchor=0.0)[0] == pytest.approx(_composite_authenticity_v2(row)[0])
    assert _composite_authenticity_v2(row, damage_anchor=-1.0)[0] == pytest.approx(_composite_authenticity_v2(row)[0])


def _tiny_tax():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "kingdom", "Metazoa"),
        "3": Taxon("3", "2", "order", "Ord"),
        "7": Taxon("7", "3", "family", "Fam"),
        "8": Taxon("8", "7", "genus", "Gen"),
        "9": Taxon("9", "8", "species", "Gen sp"),
    }
    tax = Taxonomy(taxa)
    tax._rebuild_children()
    return tax


def _reads(taxid, n=10, ct_count=4, denom=25):
    """Direct reads with pooled terminal rates ct_count/denom on both termini (0.16 by default),
    no subject coordinates (so coverage terms are unavailable and v2 is the 3-term form)."""
    return [
        ReadAssignment(f"r{taxid}_{i}", "s1", taxid, f"t{taxid}", "family", 1.0, 0.0, "assigned", "",
                       1, 1, taxid, f"t{taxid}", 100.0, 99.0, 1.0,
                       damage_ct_5p=ct_count / denom, damage_ga_3p=ct_count / denom, damage_score=ct_count / denom,
                       damage_computable=True, damage_ct_denom=denom, damage_ga_denom=denom,
                       damage_ct_count=ct_count, damage_ga_count=ct_count)
        for i in range(n)
    ]


def test_summarize_assignments_reads_the_summary_anchor_key():
    tax = _tiny_tax()
    reads = _reads("7")
    base = {"min_composite_authenticity": 0.0, "min_composite_authenticity_v2": 0.0, "windows_rank_promote_threshold": 0.0}
    r10 = {r.taxid: r for r in summarize_assignments(tax, reads, config={"summary": dict(base, composite_v2_damage_anchor=0.10)})}
    r40 = {r.taxid: r for r in summarize_assignments(tax, reads, config={"summary": dict(base, composite_v2_damage_anchor=0.40)})}
    r_def = {r.taxid: r for r in summarize_assignments(tax, reads, config={"summary": dict(base)})}
    assert r10["7"].terminus_ct_5p == pytest.approx(0.16)
    assert r10["7"].composite_authenticity_v2 == pytest.approx(r_def["7"].composite_authenticity_v2)
    assert r10["7"].composite_authenticity_v2 - r40["7"].composite_authenticity_v2 == pytest.approx(0.15 * 0.6 / 0.37)
    # v1 is anchor-independent (it never used the pooled-rate scale)
    assert r10["7"].composite_authenticity == pytest.approx(r40["7"].composite_authenticity)


def test_gate_decision_follows_the_anchor_for_an_above_genus_row():
    """A family row whose v2 clears 0.50 only because the damage term is saturated at the
    local-alignment anchor is removed once the whole-read anchor is applied; a species row
    (v1-only under hybrid_above_genus) is unaffected either way."""
    tax = _tiny_tax()
    reads = _reads("7", n=10) + _reads("9", n=10)
    v2_10 = _expected_v2(1.0, evidence_reads=0)          # no coordinates -> evidence_reads 0 -> reads_ok 0
    v2_40 = _expected_v2(0.40, evidence_reads=0)
    thr = (v2_10 + v2_40) / 2.0
    base = {"min_composite_authenticity": 0.0, "min_composite_authenticity_v2": thr,
            "min_composite_authenticity_v2_leaf": thr, "windows_rank_promote_threshold": 0.0}
    kept10 = {r.taxid for r in summarize_assignments(tax, reads, config={"summary": dict(base, composite_v2_damage_anchor=0.10)})}
    kept40 = {r.taxid for r in summarize_assignments(tax, reads, config={"summary": dict(base, composite_v2_damage_anchor=0.40)})}
    assert "7" in kept10 and "9" in kept10
    assert "7" not in kept40, "family row must fall below the gate once the damage term is de-saturated"
    assert "9" in kept40, "species rows are judged by v1 only and must not be touched by the v2 anchor"


def _ns(**kw):
    return argparse.Namespace(**kw)


def test_resolver_keeps_local_anchor_when_alignment_mode_unknown():
    cfg = {"summary": {}}
    assert _resolve_composite_v2_damage_anchor(cfg, _ns()) == pytest.approx(0.10)
    assert cfg["summary"]["composite_v2_damage_anchor"] == pytest.approx(0.10)


def _cfg_whole_040():
    cfg = load_config(None)
    cfg["summary"]["composite_v2_damage_anchor_whole_read"] = 0.40
    return cfg


def test_shipped_defaults_leave_whole_read_gate_unchanged():
    for whole in (True, False):
        cfg = load_config(None)
        assert _resolve_composite_v2_damage_anchor(cfg, _ns(last_whole_read=whole)) == pytest.approx(0.10)


def test_resolver_applies_whole_read_anchor_from_pipeline_injection():
    cfg = _cfg_whole_040()
    args = _ns()
    args.__last_whole_read__ = True
    assert _resolve_composite_v2_damage_anchor(cfg, args) == pytest.approx(0.40)
    assert cfg["summary"]["composite_v2_damage_anchor"] == pytest.approx(0.40)
    cfg = _cfg_whole_040()
    args.__last_whole_read__ = False
    assert _resolve_composite_v2_damage_anchor(cfg, args) == pytest.approx(0.10)


def test_resolver_applies_whole_read_anchor_from_direct_classify_flag():
    cfg = _cfg_whole_040()
    assert _resolve_composite_v2_damage_anchor(cfg, _ns(last_whole_read=True)) == pytest.approx(0.40)
    cfg = _cfg_whole_040()
    assert _resolve_composite_v2_damage_anchor(cfg, _ns(last_whole_read=False)) == pytest.approx(0.10)


def test_resolver_honours_user_configured_anchors():
    cfg = {"summary": {"composite_v2_damage_anchor": 0.08, "composite_v2_damage_anchor_whole_read": 0.25}}
    assert _resolve_composite_v2_damage_anchor(cfg, _ns(last_whole_read=True)) == pytest.approx(0.25)
    cfg = {"summary": {"composite_v2_damage_anchor": 0.08, "composite_v2_damage_anchor_whole_read": 0.25}}
    assert _resolve_composite_v2_damage_anchor(cfg, _ns(last_whole_read=False)) == pytest.approx(0.08)
    # pipeline injection wins over a stale CLI attribute
    cfg = {"summary": {"composite_v2_damage_anchor": 0.08, "composite_v2_damage_anchor_whole_read": 0.25}}
    args = _ns(last_whole_read=False)
    args.__last_whole_read__ = True
    assert _resolve_composite_v2_damage_anchor(cfg, args) == pytest.approx(0.25)


def test_classify_subcommand_accepts_alignment_mode_declaration():
    from fillet.cli import build_parser
    p = build_parser()
    a = p.parse_args(["classify", "--input", "x.tsv", "--outdir", "o", "--taxonomy-tsv", "t.tsv", "--no-last-whole-read"])
    assert a.last_whole_read is False
    a = p.parse_args(["classify", "--input", "x.tsv", "--outdir", "o", "--taxonomy-tsv", "t.tsv"])
    assert a.last_whole_read is True
