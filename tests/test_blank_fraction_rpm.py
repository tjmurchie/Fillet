"""blank_rate_ratio compares per-library-read rates, blank_fraction stays count-based, and blank rows have a defined tier."""

from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.relic_lca import ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"
TAXID = "9"


def _a(read_id, sample_id, taxid=TAXID, posterior=1.0):
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id, assigned_taxid=taxid,
        assigned_name="test", assigned_rank="species", posterior=posterior,
        entropy=0.1, status="assigned", reason="test", n_hits_raw=2, n_hits_used=2,
        best_hit_taxid=taxid, best_hit_name="test", best_bitscore=150.0,
        best_pident=99.0, best_qcov=1.0,
    )


def _unassigned(read_id, sample_id):
    a = _a(read_id, sample_id, taxid="0")
    a.status = "unassigned"
    return a


@pytest.fixture
def env():
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    return tax, cfg


def _row(summaries, sample):
    rows = [s for s in summaries if s.sample_id == sample and s.taxid == TAXID]
    assert rows
    return rows[0]


def _shallow_enriched():
    # sample: 10 taxon reads in 1000 library reads (1%); blank: 5 in 10 (50%).
    asg = [_a(f"s{i}", "S") for i in range(10)] + [_unassigned(f"su{i}", "S") for i in range(990)]
    asg += [_a(f"b{i}", "B") for i in range(5)] + [_unassigned(f"bu{i}", "B") for i in range(5)]
    return asg


def test_shallow_enriched_blank_is_rejected_via_rate_ratio(env):
    tax, cfg = env
    out = summarize_assignments(tax, _shallow_enriched(), sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "S")
    # blank_fraction keeps its count-based meaning: 5 / (10 + 5)
    assert row.blank_fraction == pytest.approx(5 / 15, abs=1e-6)
    assert row.blank_rate_ratio == pytest.approx(0.5 / 0.01, abs=1e-6)
    assert row.authenticity_tier == 6   # W24: flagged is tier 6 in scheme c6 (the default)


def test_reject_key_zero_disables_ratio_override(env):
    tax, cfg = env
    cfg["summary"]["blank_rate_ratio_reject"] = 0
    out = summarize_assignments(tax, _shallow_enriched(), sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "S")
    assert row.blank_rate_ratio == pytest.approx(50.0)
    assert row.authenticity_tier not in (0, 6)


def _tiny_blank(n_blank_reads):
    # sample 10/1000 (1%); blank n/10 -> huge per-read ratio for a 1-2 read blank.
    asg = [_a(f"s{i}", "S") for i in range(10)] + [_unassigned(f"su{i}", "S") for i in range(990)]
    asg += [_a(f"b{i}", "B") for i in range(n_blank_reads)]
    asg += [_unassigned(f"bu{i}", "B") for i in range(10 - n_blank_reads)]
    return asg


def test_min_blank_reads_guard_blocks_chance_single_read_rejection(env):
    tax, cfg = env
    for n in (1, 2):
        out = summarize_assignments(tax, _tiny_blank(n), sample_roles={"B": "blank"}, config=cfg)
        row = _row(out, "S")
        assert row.blank_rate_ratio >= 3.0
        assert row.authenticity_tier not in (0, 6)


def test_min_blank_reads_met_and_ratio_high_rejects(env):
    tax, cfg = env
    out = summarize_assignments(tax, _tiny_blank(3), sample_roles={"B": "blank"}, config=cfg)
    assert _row(out, "S").authenticity_tier == 6   # W24: flagged is tier 6 in scheme c6 (the default)


def test_min_blank_reads_zero_disables_guard(env):
    tax, cfg = env
    cfg["summary"]["blank_rate_ratio_min_blank_reads"] = 0
    out = summarize_assignments(tax, _tiny_blank(1), sample_roles={"B": "blank"}, config=cfg)
    assert _row(out, "S").authenticity_tier == 6   # W24: flagged is tier 6 in scheme c6 (the default)


def test_default_min_blank_reads_is_three():
    assert load_config(None)["summary"]["blank_rate_ratio_min_blank_reads"] == 3.0


def test_default_reject_threshold_is_three():
    assert load_config(None)["summary"]["blank_rate_ratio_reject"] == 3.0


def test_rate_parity_is_not_rejected(env):
    tax, cfg = env
    # sample 10/1000 and blank 1/100: identical per-read rates.
    asg = [_a(f"s{i}", "S") for i in range(10)] + [_unassigned(f"su{i}", "S") for i in range(990)]
    asg += [_a("b0", "B")] + [_unassigned(f"bu{i}", "B") for i in range(99)]
    out = summarize_assignments(tax, asg, sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "S")
    assert row.blank_rate_ratio == pytest.approx(1.0)
    assert row.blank_fraction == pytest.approx(1 / 11)
    assert row.authenticity_tier not in (0, 6)


def test_cross_talk_mirror_does_not_reject_overlapping_taxa(env):
    tax, cfg = env
    # 5% of reads relabelled as a blank: same composition, so equal rates, and the
    # taxon keeps its blank-support evidence line (blank_fraction <= 0.10).
    asg = [_a(f"s{i}", "S") for i in range(190)] + [_unassigned(f"su{i}", "S") for i in range(1710)]
    asg += [_a(f"b{i}", "B") for i in range(10)] + [_unassigned(f"bu{i}", "B") for i in range(90)]
    out = summarize_assignments(tax, asg, sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "S")
    assert row.blank_rate_ratio == pytest.approx(1.0)
    assert row.blank_fraction == pytest.approx(10 / 200)
    assert row.authenticity_tier not in (0, 6)


def test_equal_depths_use_raw_count_formula(env):
    tax, cfg = env
    asg = [_a(f"s{i}", "S") for i in range(3)] + [_unassigned(f"su{i}", "S") for i in range(7)]
    asg += [_a("b0", "B", posterior=0.6)] + [_unassigned(f"bu{i}", "B") for i in range(9)]
    out = summarize_assignments(tax, asg, sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "S")
    assert row.blank_fraction == pytest.approx(0.6 / (row.cumulative_weighted_reads + 0.6))
    assert row.blank_rate_ratio == pytest.approx(0.6 / row.cumulative_weighted_reads)


def test_explicit_sample_depths_are_used_for_rate_ratio(env):
    tax, cfg = env
    asg = [_a("s0", "S"), _a("b0", "B")]
    out = summarize_assignments(
        tax, asg, sample_roles={"B": "blank"}, config=cfg,
        sample_depths={"S": 1_000_000, "B": 1000},
    )
    row = _row(out, "S")
    assert row.blank_fraction == pytest.approx(0.5)
    assert row.blank_rate_ratio == pytest.approx(1e-3 / 1e-6)


def test_ratio_is_zero_when_taxon_absent_from_blank(env):
    tax, cfg = env
    asg = [_a("s0", "S"), _unassigned("b0", "B")]
    out = summarize_assignments(tax, asg, sample_roles={"B": "blank"}, config=cfg)
    assert _row(out, "S").blank_rate_ratio == 0.0


def test_no_blank_unchanged(env):
    tax, cfg = env
    asg = [_a(f"s{i}", "S") for i in range(4)] + [_unassigned("u", "S")]
    out = summarize_assignments(tax, asg, config=cfg)
    row = _row(out, "S")
    assert row.blank_fraction == 0.0
    assert row.blank_rate_ratio == 0.0
    assert row.negative_weighted_reads == 0.0
    assert row.authenticity_tier in (1, 2, 3, 4, 5)


def test_blank_rows_have_defined_tier_badge_pch(env):
    tax, cfg = env
    asg = [_a("s0", "S"), _a("b0", "B")]
    out = summarize_assignments(tax, asg, sample_roles={"B": "blank"}, config=cfg)
    row = _row(out, "B")
    assert row.is_negative_control is True
    assert _row(out, "S").is_negative_control is False
    assert row.authenticity_tier == 5
    assert row.authenticity_badge == "○"
    assert row.authenticity_tier_pch == 1
