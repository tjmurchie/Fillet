"""Tests for per-taxon damage-likelihood scoring (relic_lca.py).

This mechanism is a port of one idea from the dormant relic_lca_bayes.py variant
(estimate_taxon_damage_rates / _damage_log_lr) into the base RelicLCAClassifier as
an additive, off-by-default scoring term -- NOT a revival of that module, and NOT
the Dirichlet-shrinkage half of it. See ~/.claude/plans/taxon-damage-likelihood-plan.md
for the full design and validation staging.

Two of the tests below (test_estimate_taxon_damage_rates_unbiased_includes_zero_damage
and test_taxon_damage_log_lr_uses_most_specific_ancestor_rate) are deliberately shaped
to fail against a naive port of the original relic_lca_bayes.py logic -- that logic has
a rate-estimator bias and a lineage-walk direction bug respectively, both fixed here.
"""

import math
from pathlib import Path

import pytest

from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier, ReadAssignment
from fillet.taxonomy import Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"

# Taxids from examples/synthetic/taxonomy.tsv:
# 9=Bison bison (species), 8=Bison (genus), 7=Bovidae (family), 10=Bos taurus (species)


def _make_taxonomy() -> Taxonomy:
    return Taxonomy.from_tsv(BASE / "taxonomy.tsv")


def _classifier(tax, **damage_overrides):
    cfg = {"damage": dict(damage_overrides)} if damage_overrides else {}
    return RelicLCAClassifier(tax, cfg)


def _hit(taxid, bitscore=100.0, qseq=None, sseq=None, read_id="r1", pident=95.0):
    return Hit(
        read_id=read_id,
        taxid=taxid,
        subject_id="ref_" + taxid,
        pident=pident,
        aln_len=50,
        mismatch=2,
        gapopen=0,
        qstart=1,
        qend=50,
        sstart=1,
        send=50,
        evalue=1e-20,
        bitscore=bitscore,
        qlen=50,
        qseq=qseq,
        sseq=sseq,
    )


def _damaged_hit(taxid, bitscore=100.0, read_id="r1"):
    # 5' window: reference all-C, query all-T -> pure C->T damage signal.
    q = "TTTTT" + "A" * 45
    s = "CCCCC" + "A" * 45
    return _hit(taxid, bitscore=bitscore, qseq=q, sseq=s, read_id=read_id)


def _undamaged_hit(taxid, bitscore=100.0, read_id="r1"):
    q = "CCCCC" + "A" * 45
    s = "CCCCC" + "A" * 45
    return _hit(taxid, bitscore=bitscore, qseq=q, sseq=s, read_id=read_id)


def _assignment(taxid, posterior=0.9, ct5p=0.0, computable=True, sample_id="s1", read_id="r1"):
    return ReadAssignment(
        read_id, sample_id, taxid, "taxon_" + taxid, "species", posterior, 0.1,
        "assigned", "", 3, 3, taxid, "taxon_" + taxid, 200.0, 99.0, 1.0,
        damage_ct_5p=ct5p, damage_ga_3p=0.0, damage_score=ct5p, damage_computable=computable,
    )


# ---------------------------------------------------------------------------
# Inertness: weight=0.0 (the default) must be bit-identical to the mechanism
# not existing at all.
# ---------------------------------------------------------------------------

class TestInertness:
    def test_base_score_identical_regardless_of_stash_when_weight_zero(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)  # weight defaults to 0.0
        h = _damaged_hit("9")
        score_no_stash = clf._base_score(h, 100.0, sample_id="s1")
        clf._taxon_damage_rates = {("s1", "9"): 0.5}
        score_with_stash = clf._base_score(h, 100.0, sample_id="s1")
        clf._taxon_damage_rates = None
        assert score_no_stash == score_with_stash

    def test_classify_groups_with_em_weight_zero_matches_no_damage_section(self):
        tax = _make_taxonomy()
        clf_default = RelicLCAClassifier(tax, {})
        clf_explicit_zero = _classifier(tax, taxon_damage_likelihood_weight=0.0)
        hits = [_hit("9", 120), _hit("10", 115)]
        res_default = clf_default.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=1)
        res_zero = clf_explicit_zero.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=1)
        assert res_default[0].assigned_taxid == res_zero[0].assigned_taxid
        assert res_default[0].posterior == pytest.approx(res_zero[0].posterior, abs=1e-9)
        assert res_default[0].damage_log_lr == 0.0
        assert res_zero[0].damage_log_lr == 0.0

    def test_stash_is_none_after_em_loop_completes(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_likelihood_weight=0.3)
        hits = [_damaged_hit("9", 120), _hit("10", 115)]
        clf.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=2)
        assert clf._taxon_damage_rates is None

    def test_stash_cleared_even_if_reclassification_raises(self, monkeypatch):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_likelihood_weight=0.3)
        # taxid 9 (Bison bison, order Artiodactyla) vs taxid 13 (Tursiops truncatus,
        # order Cetacea) -- unrelated clades, guaranteed "conflicted_cross_clade"
        # status regardless of score, so this read is guaranteed to land in
        # ambiguous_hits and get a second classify_read call during the EM loop.
        hits = [_hit("9", 100), _hit("13", 99)]

        original = clf.classify_read
        calls = {"n": 0}

        def _boom(*args, **kwargs):
            calls["n"] += 1
            if calls["n"] == 2:  # let the first-pass call through, fail on EM re-classify
                raise RuntimeError("injected failure")
            return original(*args, **kwargs)

        monkeypatch.setattr(clf, "classify_read", _boom)
        with pytest.raises(RuntimeError):
            clf.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=1)
        assert calls["n"] == 2, "test setup didn't actually reach the EM re-classify call"
        assert clf._taxon_damage_rates is None

    def test_classify_groups_direct_path_never_sets_stash(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_likelihood_weight=0.3)
        hits = [_damaged_hit("9", 120)]
        clf.classify_groups(iter([("r1", hits)]), sample_id="s1")
        assert clf._taxon_damage_rates is None

    def test_bare_classify_read_never_sees_stash(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_likelihood_weight=0.3)
        assert clf._taxon_damage_rates is None
        clf.classify_read("r1", [_damaged_hit("9", 120)], sample_id="s1")
        assert clf._taxon_damage_rates is None


# ---------------------------------------------------------------------------
# _terminal_ct_counts
# ---------------------------------------------------------------------------

class TestTerminalCtCounts:
    def test_all_reference_c_all_damaged(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        h = _hit("9", qseq="TTTTT" + "A" * 45, sseq="CCCCC" + "A" * 45)
        k, n = clf._terminal_ct_counts(h)
        assert (k, n) == (5, 5)

    def test_mixed_reference_bases_only_c_positions_count_as_denom(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        # 5' window: reference C,A,C,A,C (3 reference-C positions); query T,A,T,A,C
        # -> 2 of the 3 reference-C positions show C->T.
        h = _hit("9", qseq="TATAC" + "A" * 45, sseq="CACAC" + "A" * 45)
        k, n = clf._terminal_ct_counts(h)
        assert (k, n) == (2, 3)

    def test_gaps_skipped(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        h = _hit("9", qseq="T-TTT" + "A" * 45, sseq="C-CCC" + "A" * 45)
        k, n = clf._terminal_ct_counts(h)
        assert (k, n) == (4, 4)

    def test_no_qseq_returns_zero_zero(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        h = _hit("9")
        assert clf._terminal_ct_counts(h) == (0, 0)

    def test_ragged_lengths_returns_zero_zero(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        h = _hit("9", qseq="TT", sseq="CCC")
        assert clf._terminal_ct_counts(h) == (0, 0)


# ---------------------------------------------------------------------------
# _estimate_taxon_damage_rates
# ---------------------------------------------------------------------------

class TestEstimateTaxonDamageRates:
    def test_unbiased_includes_zero_damage_reads(self):
        """Regression guard for the bug already found+fixed once for the sample-level
        mean (test_damage_mean_unbiased_includes_zero_damage_reads) -- the dormant
        relic_lca_bayes.py source this was ported from never got that fix, so a naive
        port would reintroduce it here. 1 read at ct5p=0.7 + 9 reads at ct5p=0.0,
        all damage_computable=True -> mean must be 0.07, not 0.7."""
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=5, taxon_damage_min_posterior=0.8)
        assignments = [_assignment("9", posterior=0.9, ct5p=0.7, read_id="r1")] + [
            _assignment("9", posterior=0.9, ct5p=0.0, read_id=f"r{i}") for i in range(2, 11)
        ]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert rates[("s1", "9")] == pytest.approx(0.07, abs=0.005)

    def test_below_min_reads_excluded(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=5)
        assignments = [_assignment("9", posterior=0.9, ct5p=0.5, read_id=f"r{i}") for i in range(3)]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert ("s1", "9") not in rates

    def test_low_posterior_excluded(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=1, taxon_damage_min_posterior=0.8)
        assignments = [_assignment("9", posterior=0.5, ct5p=0.5, read_id="r1")]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert ("s1", "9") not in rates

    def test_non_computable_excluded(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=1, taxon_damage_min_posterior=0.8)
        assignments = [_assignment("9", posterior=0.9, ct5p=0.5, computable=False, read_id="r1")]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert ("s1", "9") not in rates

    def test_other_sample_excluded(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=1, taxon_damage_min_posterior=0.8)
        assignments = [_assignment("9", posterior=0.9, ct5p=0.5, sample_id="OTHER", read_id="r1")]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert rates == {}

    def test_unclassified_reads_excluded(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_min_reads=1, taxon_damage_min_posterior=0.8)
        assignments = [_assignment("0", posterior=0.9, ct5p=0.9, read_id="r1")]
        rates = clf._estimate_taxon_damage_rates(assignments, "s1")
        assert rates == {}


# ---------------------------------------------------------------------------
# _taxon_damage_log_lr
# ---------------------------------------------------------------------------

class TestTaxonDamageLogLr:
    def test_positive_for_damaged_hit_against_taxon_with_high_rate(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_modern_rate=0.02)
        clf._taxon_damage_rates = {("s1", "9"): 0.3}
        h = _damaged_hit("9")
        llr = clf._taxon_damage_log_lr(h, "s1")
        assert llr > 0.0

    def test_negative_for_undamaged_hit_against_taxon_with_high_rate(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_modern_rate=0.02)
        clf._taxon_damage_rates = {("s1", "9"): 0.3}
        h = _undamaged_hit("9")
        llr = clf._taxon_damage_log_lr(h, "s1")
        assert llr < 0.0

    def test_zero_without_alignment_strings(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        clf._taxon_damage_rates = {("s1", "9"): 0.3}
        h = _hit("9")  # no qseq/sseq
        assert clf._taxon_damage_log_lr(h, "s1") == 0.0

    def test_zero_when_stash_is_none(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        assert clf._taxon_damage_rates is None
        h = _damaged_hit("9")
        assert clf._taxon_damage_log_lr(h, "s1") == 0.0

    def test_zero_when_taxon_absent_from_map(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)
        clf._taxon_damage_rates = {("s1", "10"): 0.3}  # different taxon
        h = _damaged_hit("9")
        assert clf._taxon_damage_log_lr(h, "s1") == 0.0

    def test_zero_when_rate_at_or_below_modern_floor(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_modern_rate=0.3)
        clf._taxon_damage_rates = {("s1", "9"): 0.3}  # exactly at floor
        h = _damaged_hit("9")
        assert clf._taxon_damage_log_lr(h, "s1") == 0.0

    def test_clamped_to_max_log_lr(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_modern_rate=0.001, taxon_damage_max_log_lr=1.5)
        clf._taxon_damage_rates = {("s1", "9"): 0.999}
        h = _damaged_hit("9")
        llr = clf._taxon_damage_log_lr(h, "s1")
        assert llr == pytest.approx(1.5)

    def test_uses_most_specific_ancestor_rate(self):
        """Regression guard for the lineage-walk-direction bug: with BOTH the
        species (9) and its family (7, Bovidae) present in the rate map at
        different rates, the species' own rate must win, not the broader
        family rate. A naive (un-reversed) walk over Taxonomy.ancestors()
        (root-first) would find the family's rate first and use that instead."""
        tax = _make_taxonomy()
        # max_log_lr set very high (100) so the clamp doesn't mask the distinction
        # between the two rates below -- both 0.9 and 0.05 vs a 0.02 modern floor
        # can otherwise saturate the default 2.0 clamp at k=n=5, making the two
        # scenarios indistinguishable for the wrong reason.
        clf = _classifier(tax, taxon_damage_modern_rate=0.02, taxon_damage_max_log_lr=100.0)
        clf._taxon_damage_rates = {("s1", "9"): 0.9, ("s1", "7"): 0.05}
        h = _damaged_hit("9")
        llr_species_rate = clf._taxon_damage_log_lr(h, "s1")

        clf._taxon_damage_rates = {("s1", "9"): 0.05, ("s1", "7"): 0.9}
        llr_if_family_rate_used = clf._taxon_damage_log_lr(h, "s1")

        # These must differ (0.9 vs 0.05 as the effective rate) -- if the walk
        # direction were wrong, both configurations would collapse onto
        # whichever rate belongs to whichever ancestor is found first via the
        # WRONG order, making the two calls above return the SAME value
        # regardless of which taxid holds which rate.
        assert llr_species_rate != pytest.approx(llr_if_family_rate_used)
        # And the species-specific value should match a rate map with ONLY
        # the species entry present.
        clf._taxon_damage_rates = {("s1", "9"): 0.9}
        llr_species_only = clf._taxon_damage_log_lr(h, "s1")
        assert llr_species_rate == pytest.approx(llr_species_only)


# ---------------------------------------------------------------------------
# Differential scoring: the only test shape that can actually prove the
# mechanism works, since a uniform multiplier on all of a read's candidates
# cancels out under _score_hits' own normalization (§0.4 of the plan).
# ---------------------------------------------------------------------------

class TestDifferentialScoring:
    def test_damaged_read_shifts_ratio_toward_taxon_with_matching_rate(self):
        tax = _make_taxonomy()
        clf_off = _classifier(tax, taxon_damage_likelihood_weight=0.0)
        clf_on = _classifier(tax, taxon_damage_likelihood_weight=0.5, taxon_damage_modern_rate=0.02)
        clf_on._taxon_damage_rates = {("s1", "9"): 0.3}  # taxon 9 (Bison bison) is "ancient"

        h9 = _damaged_hit("9", bitscore=100.0)   # matches taxon 9's expected damage
        h10 = _damaged_hit("10", bitscore=100.0)  # taxon 10 has no estimated rate (modern)

        score_off_9 = clf_off._base_score(h9, 100.0, sample_id="s1")
        score_off_10 = clf_off._base_score(h10, 100.0, sample_id="s1")
        ratio_off = score_off_9 / score_off_10

        score_on_9 = clf_on._base_score(h9, 100.0, sample_id="s1")
        score_on_10 = clf_on._base_score(h10, 100.0, sample_id="s1")
        ratio_on = score_on_9 / score_on_10

        assert ratio_off == pytest.approx(1.0)  # identical hits -> identical score off
        assert ratio_on > ratio_off  # damaged taxon 9 pulls ahead once the weight is active

    def test_undamaged_read_does_not_favor_the_ancient_taxon(self):
        tax = _make_taxonomy()
        clf_on = _classifier(tax, taxon_damage_likelihood_weight=0.5, taxon_damage_modern_rate=0.02)
        clf_on._taxon_damage_rates = {("s1", "9"): 0.3}

        h9 = _undamaged_hit("9", bitscore=100.0)
        h10 = _undamaged_hit("10", bitscore=100.0)

        score_9 = clf_on._base_score(h9, 100.0, sample_id="s1")
        score_10 = clf_on._base_score(h10, 100.0, sample_id="s1")
        # Neither hit shows damage -> LLR should be <= 0 for taxon 9 (mismatch
        # with its expected ancient signature), so it must NOT be favored over
        # taxon 10 purely for being the "ancient" taxon in the rate map.
        assert score_9 <= score_10


# ---------------------------------------------------------------------------
# ReadAssignment.damage_log_lr population via classify_read
# ---------------------------------------------------------------------------

class TestDamageLogLrPopulation:
    def test_populated_when_active_and_ambiguous(self):
        tax = _make_taxonomy()
        clf = _classifier(tax, taxon_damage_likelihood_weight=0.5, taxon_damage_modern_rate=0.02,
                           taxon_damage_min_reads=1, taxon_damage_min_posterior=0.5)
        hits = [_damaged_hit("9", bitscore=100), _damaged_hit("10", bitscore=99)]
        results = clf.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=1)
        # Not asserting a specific nonzero value (depends on EM dynamics) -- just
        # that the field is a real float and the mechanism didn't crash end-to-end.
        assert isinstance(results[0].damage_log_lr, float)

    def test_stays_zero_when_weight_is_zero(self):
        tax = _make_taxonomy()
        clf = _classifier(tax)  # weight defaults to 0.0
        hits = [_damaged_hit("9", bitscore=100), _damaged_hit("10", bitscore=99)]
        results = clf.classify_groups_with_em(iter([("r1", hits)]), "s1", em_iterations=1)
        assert results[0].damage_log_lr == 0.0


# ---------------------------------------------------------------------------
# Config plumbing
# ---------------------------------------------------------------------------

class TestConfigPlumbing:
    def test_cli_flag_maps_to_config_key(self):
        from fillet.cli import apply_config_overrides, QUICK_LCA_FLAGS
        import argparse
        base = {key: None for _f, _s, key, _c in QUICK_LCA_FLAGS}
        base["taxon_damage_likelihood_weight"] = 0.3
        args = argparse.Namespace(suppress_unclassified_nodes=False, cross_clade_graduated_off=False, **base)
        cfg = apply_config_overrides({}, args)
        assert cfg["damage"]["taxon_damage_likelihood_weight"] == pytest.approx(0.3)

    def test_not_set_does_not_add_key(self):
        from fillet.cli import apply_config_overrides, QUICK_LCA_FLAGS
        import argparse
        base = {key: None for _f, _s, key, _c in QUICK_LCA_FLAGS}
        args = argparse.Namespace(suppress_unclassified_nodes=False, cross_clade_graduated_off=False, **base)
        cfg = apply_config_overrides({}, args)
        assert "taxon_damage_likelihood_weight" not in cfg.get("damage", {})

    def test_default_config_toml_defaults_to_zero(self):
        from fillet.config import load_config
        cfg = load_config(None)
        assert cfg["damage"]["taxon_damage_likelihood_weight"] == pytest.approx(0.0)
