"""Tests for experimental Bayesian RELIC-LCA extensions.

Covers:
- Option 1: Dirichlet-regularised EM (alpha shrinkage)
- Option 2: Damage-integrated likelihood scoring
- annotate_dirichlet_ci / compute_dirichlet_ci
- estimate_taxon_damage_rates
- Backward-compatibility: alpha=0 + damage_weight=0 matches base classifier
"""

import math
from pathlib import Path
import pytest

from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier, ReadAssignment
from fillet.relic_lca_bayes import (
    BayesianRelicLCAClassifier,
    annotate_dirichlet_ci,
    compute_dirichlet_ci,
    estimate_taxon_damage_rates,
)

from fillet.taxonomy import Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def _make_taxonomy() -> Taxonomy:
    return Taxonomy.from_tsv(BASE / "taxonomy.tsv")


# Taxids from examples/synthetic/taxonomy.tsv
# 9=Bison bison, 10=Bos taurus, 8=Bison(genus), 7=Bovidae, 13=Tursiops truncatus


def _make_classifier(tax, alpha=0.0, damage_weight=0.0):
    cfg = {}
    return BayesianRelicLCAClassifier(
        tax, cfg,
        dirichlet_alpha=alpha,
        damage_likelihood_weight=damage_weight,
    )


def _make_base_classifier(tax):
    return RelicLCAClassifier(tax, {})


def _hit(taxid, bitscore=100.0, qseq=None, sseq=None, read_id="r1"):
    return Hit(
        read_id=read_id,
        taxid=taxid,
        subject_id="ref_" + taxid,
        pident=95.0,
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


# ---------------------------------------------------------------------------
# 1. Alpha=0 produces identical results to base RelicLCAClassifier
# ---------------------------------------------------------------------------

def test_alpha_zero_matches_base():
    tax = _make_taxonomy()
    base = _make_base_classifier(tax)
    bayes = _make_classifier(tax, alpha=0.0, damage_weight=0.0)

    hits = [_hit("9", 120), _hit("10", 115)]  # Bison bison vs Bos taurus
    groups_base = [("r1", hits)]
    groups_bayes = [("r1", hits)]

    res_base = base.classify_groups_with_em(iter(groups_base), "s1", em_iterations=1)
    res_bayes = bayes.classify_groups_with_em(iter(groups_bayes), "s1", em_iterations=1)

    assert res_base[0].assigned_taxid == res_bayes[0].assigned_taxid
    assert abs(res_base[0].posterior - res_bayes[0].posterior) < 1e-9


def test_emit_unaligned_supported_for_both_em_iterations_branches():
    """BayesianRelicLCAClassifier overrides classify_groups_with_em() entirely
    (doesn't call super()), so it needs its own emit_unaligned support -- a
    real gap found via cmd_classify raising TypeError when --dirichlet-alpha/
    --damage-weight selected this classifier alongside
    --emit-unaligned-reads (read-fate ledger plan Phase 1)."""
    tax = _make_taxonomy()
    bayes = _make_classifier(tax, alpha=0.0, damage_weight=0.0)
    sequences = {"r1": "ACGT", "ghost": "TTTT"}

    for em_iterations in (0, 1):
        seqs = dict(sequences)
        asgn = bayes.classify_groups_with_em(
            iter([("r1", [_hit("9", 120)])]), "s1",
            sequences=seqs, em_iterations=em_iterations, emit_unaligned=True,
        )
        assert {a.read_id for a in asgn} == {"r1", "ghost"}
        ghost = next(a for a in asgn if a.read_id == "ghost")
        assert ghost.status == "unclassified:no_alignment"
        assert ghost.assigned_taxid == "0"
        assert seqs == {}, f"sequences must be consumed (em_iterations={em_iterations})"


def test_classify_groups_with_em_normalizes_list_shaped_sequences():
    """Regression guard (M2): cmd_classify's --query-fasta loads sequences via
    read_fasta_records_multi(), which always returns the collision-safe
    ``{read_id: [seq, ...]}`` shape. Before adopting
    _normalize_sequence_pool()/_pop_next_sequence() (matching the base
    RelicLCAClassifier), a list value here was bound directly to
    ``sequence`` -- read_sequence ended up holding the raw list instead of
    the nucleotide string, and read_len=len(sequence) silently returned the
    LIST length (1) instead of the true sequence length."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax)
    true_seq = "ACGTACGTAC"  # length 10
    sequences = {"r1": [true_seq]}  # collision-safe list shape

    for em_iterations in (0, 1):
        seqs = dict(sequences)
        result = clf.classify_groups_with_em(
            [("r1", [_hit("9", 120)])], "s1",
            sequences=seqs, em_iterations=em_iterations,
        )
        assert len(result) == 1
        a = result[0]
        assert a.read_sequence == true_seq, (
            f"read_sequence must be the string itself, not a list "
            f"(em_iterations={em_iterations}); got {a.read_sequence!r}"
        )
        assert a.read_len == len(true_seq), (
            f"read_len must be the true nucleotide length, not the list "
            f"length (em_iterations={em_iterations}); got {a.read_len!r}"
        )


# ---------------------------------------------------------------------------
# 2. Dirichlet shrinkage suppresses a low-count spurious taxon
# ---------------------------------------------------------------------------

def test_dirichlet_shrinkage_suppresses_weak_taxon():
    """A spurious low-count taxon below alpha should get zero EM boost."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=2.0)

    # Build raw_support as the EM pass would:
    # Bison bison=9, Bison genus=8, Bovidae=7 are dominant
    # Tursiops=13 (Delphinidae) is spurious with only 1.5 weighted reads
    raw_support = {
        ("s1", "9"):   95.0,   # Bison bison — dominant
        ("s1", "8"):   95.0,   # Bison genus
        ("s1", "7"):   95.0,   # Bovidae family
        ("s1", "13"):   1.5,   # Tursiops — spurious, below alpha=2
        ("s1", "12"):   1.5,   # Delphinidae
    }
    shrunk = clf._apply_dirichlet_shrinkage(raw_support, "s1")

    # Spurious taxa must be absent (count 1.5 < alpha 2.0)
    assert ("s1", "13") not in shrunk
    assert ("s1", "12") not in shrunk
    # Bison should survive
    assert ("s1", "9") in shrunk
    assert shrunk[("s1", "9")] == pytest.approx(95.0 - 2.0)


def test_dirichlet_shrinkage_passes_other_samples():
    """Entries for other samples must not be modified."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=5.0)

    raw = {
        ("s1", "9"): 3.0,   # below alpha → should be dropped
        ("s2", "9"): 3.0,   # different sample → must pass through unchanged
    }
    shrunk = clf._apply_dirichlet_shrinkage(raw, "s1")
    assert ("s1", "9") not in shrunk
    assert ("s2", "9") in shrunk
    assert shrunk[("s2", "9")] == pytest.approx(3.0)


def test_dirichlet_continuous_shrinkage():
    """Entries above alpha should be reduced by exactly alpha."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=1.0)

    raw = {("s1", "9"): 4.0}
    shrunk = clf._apply_dirichlet_shrinkage(raw, "s1")
    assert shrunk[("s1", "9")] == pytest.approx(3.0)


# ---------------------------------------------------------------------------
# 3. Damage-integrated likelihood: direction test
# ---------------------------------------------------------------------------

def _make_damaged_hit(taxid, bitscore=100.0, ct_fraction=0.8, read_id="r1"):
    """Return a hit whose 5' terminal bases show C→T damage at ct_fraction rate."""
    n = 5
    n_ct = round(ct_fraction * n)
    q_term = "T" * n_ct + "C" * (n - n_ct)
    s_term = "C" * n
    qseq = q_term + "A" * 45
    sseq = s_term + "A" * 45
    return Hit(
        read_id=read_id,
        taxid=taxid,
        subject_id="ref_" + taxid,
        pident=90.0,
        aln_len=50,
        mismatch=n_ct,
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


def test_damage_log_lr_positive_for_ancient_taxon():
    """LLR should be positive when the read has high damage and the taxon has high lambda."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)

    # Bison bison (taxid=9) has 25% C→T damage rate
    clf._current_damage_rates = {("s1", "9"): 0.25}
    clf._current_sample_id = "s1"

    h = _make_damaged_hit("9", ct_fraction=0.8)
    anc_map = {"9": tax.ancestors("9", include_self=True)}
    llr = clf._damage_log_lr(h, anc_map)

    clf._current_damage_rates = None
    clf._current_sample_id = ""

    assert llr > 0.0, "High damage hit should get positive LLR for ancient taxon"


def test_damage_log_lr_negative_for_undamaged_read():
    """A read with no damage hitting an ancient taxon should get a negative LLR."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)

    clf._current_damage_rates = {("s1", "9"): 0.25}
    clf._current_sample_id = "s1"

    h = _make_damaged_hit("9", ct_fraction=0.0)
    anc_map = {"9": tax.ancestors("9", include_self=True)}
    llr = clf._damage_log_lr(h, anc_map)

    clf._current_damage_rates = None
    clf._current_sample_id = ""

    assert llr < 0.0, "No-damage read should get negative LLR against ancient taxon"


def test_damage_log_lr_zero_without_alignment_strings():
    """LLR must be 0 when hit has no qseq/sseq (e.g., BLAST cap40 input)."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)

    clf._current_damage_rates = {("s1", "9"): 0.25}
    clf._current_sample_id = "s1"

    h = _hit("9")  # no qseq/sseq
    anc_map = {"9": tax.ancestors("9", include_self=True)}
    llr = clf._damage_log_lr(h, anc_map)

    clf._current_damage_rates = None
    clf._current_sample_id = ""

    assert llr == 0.0


def test_damage_log_lr_uses_most_specific_ancestor_rate():
    """Regression guard (M3): with BOTH the species (9) and its family (7,
    Bovidae) present in the rate map at different rates, the species' own
    (most specific) rate must win, not the broader family rate. Taxonomy
    .ancestors() returns root-first order (['1',...,'7','8','9'] for taxid 9),
    so a naive un-reversed walk finds '7' before '9' and would use the
    family's rate instead -- matching relic_lca.py's already-fixed
    _taxon_damage_log_lr and its test_uses_most_specific_ancestor_rate."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)
    h = _make_damaged_hit("9", ct_fraction=0.8)
    anc_map = {"9": tax.ancestors("9", include_self=True)}

    clf._current_damage_rates = {("s1", "9"): 0.9, ("s1", "7"): 0.05}
    clf._current_sample_id = "s1"
    llr_species_rate = clf._damage_log_lr(h, anc_map)

    clf._current_damage_rates = {("s1", "9"): 0.05, ("s1", "7"): 0.9}
    llr_if_family_rate_used = clf._damage_log_lr(h, anc_map)

    clf._current_damage_rates = None
    clf._current_sample_id = ""

    # These must differ (0.9 vs 0.05 as the effective rate) -- if the walk
    # direction were wrong, both configurations would collapse onto whichever
    # rate belongs to whichever ancestor is found first via the WRONG order,
    # making the two calls above return the SAME value regardless of which
    # taxid holds which rate.
    assert llr_species_rate != pytest.approx(llr_if_family_rate_used)
    assert llr_species_rate > llr_if_family_rate_used


def test_damage_weight_zero_unchanged():
    """With damage_weight=0, results must match a second run with same settings."""
    tax = _make_taxonomy()
    clf_a = _make_classifier(tax, alpha=0.0, damage_weight=0.0)
    clf_b = _make_classifier(tax, alpha=0.0, damage_weight=0.0)

    hits = [_make_damaged_hit("9", ct_fraction=0.6)]
    res_a = clf_a.classify_groups_with_em([("r1", hits)], "s1", em_iterations=1)
    res_b = clf_b.classify_groups_with_em([("r1", hits)], "s1", em_iterations=1)

    assert res_a[0].assigned_taxid == res_b[0].assigned_taxid
    assert abs(res_a[0].posterior - res_b[0].posterior) < 1e-9


# ---------------------------------------------------------------------------
# 4. estimate_taxon_damage_rates
# ---------------------------------------------------------------------------

def _make_assignment(taxid, posterior, ct_5p, sample_id="s1", read_id="r", computable=True):
    return ReadAssignment(
        read_id=read_id,
        sample_id=sample_id,
        assigned_taxid=taxid,
        assigned_name="X",
        assigned_rank="species",
        posterior=posterior,
        entropy=0.1,
        status="assigned",
        reason="",
        n_hits_raw=1,
        n_hits_used=1,
        best_hit_taxid=taxid,
        best_hit_name="X",
        best_bitscore=100.0,
        best_pident=95.0,
        best_qcov=1.0,
        damage_ct_5p=ct_5p,
        damage_score=ct_5p,
        damage_computable=computable,
    )


def test_estimate_damage_rates_basic():
    assignments = [
        _make_assignment("9", 0.95, 0.20),
        _make_assignment("9", 0.90, 0.18),
        _make_assignment("9", 0.85, 0.22),
        _make_assignment("9", 0.88, 0.16),
        _make_assignment("9", 0.92, 0.24),
    ]
    rates = estimate_taxon_damage_rates(assignments, "s1", min_reads=5)
    assert ("s1", "9") in rates
    expected = (0.20 + 0.18 + 0.22 + 0.16 + 0.24) / 5
    assert rates[("s1", "9")] == pytest.approx(expected)


def test_estimate_damage_rates_below_min_reads():
    assignments = [
        _make_assignment("9", 0.95, 0.20),
        _make_assignment("9", 0.90, 0.18),
    ]
    rates = estimate_taxon_damage_rates(assignments, "s1", min_reads=5)
    assert ("s1", "9") not in rates


def test_estimate_damage_rates_low_posterior_excluded():
    # 5 reads but only 2 above the posterior threshold
    assignments = [
        _make_assignment("9", 0.95, 0.20),
        _make_assignment("9", 0.90, 0.18),
        _make_assignment("9", 0.30, 0.90),  # low posterior — must not count
        _make_assignment("9", 0.25, 0.80),
        _make_assignment("9", 0.10, 0.70),
    ]
    rates = estimate_taxon_damage_rates(assignments, "s1", min_reads=5)
    assert ("s1", "9") not in rates


def test_estimate_damage_rates_unbiased_includes_zero_damage_reads():
    """Regression guard (L1): excluding damage_computable zero-damage reads from
    both the qualifying count and the mean biases the rate estimate upward. 1
    read at ct5p=0.7 + 9 reads at ct5p=0.0, all damage_computable=True (the
    default) -> the mean must be 0.07, not 0.7 (which is what the old code
    produced by silently dropping every ct5p==0.0 read from BOTH the count and
    the sum via the `a.damage_ct_5p <= 0.0` exclusion)."""
    assignments = [_make_assignment("9", 0.90, 0.7, read_id="r1")] + [
        _make_assignment("9", 0.90, 0.0, read_id=f"r{i}") for i in range(2, 11)
    ]
    rates = estimate_taxon_damage_rates(assignments, "s1", min_reads=5)
    assert ("s1", "9") in rates
    assert rates[("s1", "9")] == pytest.approx(0.07, abs=0.005)


def test_estimate_damage_rates_excludes_non_computable_reads():
    """damage_computable=False reads must never contribute, even with a
    positive damage_ct_5p value (e.g. a stale/bogus value from an upstream
    bug) -- only qseq/sseq-derived, genuinely computable reads may count."""
    assignments = [
        _make_assignment("9", 0.95, 0.20, read_id=f"r{i}", computable=False)
        for i in range(5)
    ]
    rates = estimate_taxon_damage_rates(assignments, "s1", min_reads=5)
    assert ("s1", "9") not in rates


# ---------------------------------------------------------------------------
# 5. compute_dirichlet_ci
# ---------------------------------------------------------------------------

def test_dirichlet_ci_mean_matches_proportion():
    """Posterior mean should equal (alpha + count) / (n*alpha + total)."""
    mean, lo, hi = compute_dirichlet_ci(
        weighted_count=80.0, total_weighted=100.0, n_taxa=5, alpha=1.0
    )
    expected_mean = (1.0 + 80.0) / (5 * 1.0 + 100.0)
    assert mean == pytest.approx(expected_mean, rel=1e-6)


def test_dirichlet_ci_low_le_mean_le_high():
    mean, lo, hi = compute_dirichlet_ci(
        weighted_count=10.0, total_weighted=100.0, n_taxa=10, alpha=0.5
    )
    assert lo <= mean <= hi


def test_dirichlet_ci_high_count_narrower_than_low_count():
    """More reads → narrower CI."""
    _, lo_high, hi_high = compute_dirichlet_ci(500.0, 1000.0, 5, alpha=1.0)
    _, lo_low, hi_low = compute_dirichlet_ci(5.0, 10.0, 5, alpha=1.0)
    width_high = hi_high - lo_high
    width_low = hi_low - lo_low
    assert width_high < width_low


def test_dirichlet_ci_bounds_in_unit_interval():
    mean, lo, hi = compute_dirichlet_ci(3.0, 50.0, 20, alpha=0.5)
    assert 0.0 <= lo <= mean <= hi <= 1.0


# ---------------------------------------------------------------------------
# 6. annotate_dirichlet_ci
# ---------------------------------------------------------------------------

def test_annotate_dirichlet_ci_populates_fields():
    """Higher-count sample should have narrower CI for the same proportion."""
    from fillet.relic_lca import TaxonSummary

    # Two separate samples each with one taxon at ~50% proportion,
    # but different total read counts — more reads → narrower CI.
    summaries = [
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s_many", cumulative_weighted_reads=500.0, direct_weighted_reads=500.0),
        TaxonSummary(taxid="10", name="Bos taurus", rank="species",
                     sample_id="s_many", cumulative_weighted_reads=500.0, direct_weighted_reads=500.0),
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s_few", cumulative_weighted_reads=5.0, direct_weighted_reads=5.0),
        TaxonSummary(taxid="10", name="Bos taurus", rank="species",
                     sample_id="s_few", cumulative_weighted_reads=5.0, direct_weighted_reads=5.0),
    ]
    annotated = annotate_dirichlet_ci(summaries, alpha=1.0)
    assert len(annotated) == 4

    bison_many = next(t for t in annotated if t.taxid == "9" and t.sample_id == "s_many")
    bison_few = next(t for t in annotated if t.taxid == "9" and t.sample_id == "s_few")

    # Both at ~50% proportion — but more reads gives narrower CI
    width_many = bison_many.proportion_ci_high - bison_many.proportion_ci_low
    width_few = bison_few.proportion_ci_high - bison_few.proportion_ci_low
    assert width_many < width_few, "More reads should give narrower CI"
    # Means should be close to 0.5 for both
    assert abs(bison_many.proportion_posterior_mean - 0.5) < 0.05
    assert abs(bison_few.proportion_posterior_mean - 0.5) < 0.1


def test_annotate_dirichlet_ci_attaches_damage_rates():
    from fillet.relic_lca import TaxonSummary

    summaries = [
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s1", cumulative_weighted_reads=50.0, direct_weighted_reads=50.0),
    ]
    damage_rates = {("s1", "9"): 0.18}
    annotated = annotate_dirichlet_ci(summaries, alpha=0.5, damage_rates=damage_rates)
    assert annotated[0].estimated_damage_rate == pytest.approx(0.18)


def test_annotate_dirichlet_ci_alpha_zero_still_computes():
    """alpha=0 is valid — mean should equal count/total."""
    from fillet.relic_lca import TaxonSummary

    summaries = [
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s1", cumulative_weighted_reads=30.0, direct_weighted_reads=30.0),
        TaxonSummary(taxid="10", name="Bos taurus", rank="species",
                     sample_id="s1", cumulative_weighted_reads=70.0, direct_weighted_reads=70.0),
    ]
    annotated = annotate_dirichlet_ci(summaries, alpha=0.0)
    x = next(t for t in annotated if t.taxid == "9")
    assert x.proportion_posterior_mean == pytest.approx(30.0 / 100.0, rel=1e-6)


def test_annotate_dirichlet_ci_negative_alpha_clamped():
    """alpha < 0 is clamped to 0 — should still produce valid output."""
    from fillet.relic_lca import TaxonSummary
    from fillet.relic_lca_bayes import annotate_dirichlet_ci

    summaries = [
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s1", cumulative_weighted_reads=80.0, direct_weighted_reads=80.0),
        TaxonSummary(taxid="10", name="Bos taurus", rank="species",
                     sample_id="s1", cumulative_weighted_reads=20.0, direct_weighted_reads=20.0),
    ]
    annotated = annotate_dirichlet_ci(summaries, alpha=-1.0)
    assert len(annotated) == 2
    assert all(0.0 <= t.proportion_posterior_mean <= 1.0 for t in annotated)


def test_annotate_dirichlet_ci_uses_direct_not_cumulative_weighted_reads():
    """cumulative_weighted_reads is an ANCESTOR-ROLLUP field -- a genus row's
    cumulative count already includes its own species child's reads. Using it
    as the Dirichlet total/count double-counts every read once per ancestor
    row present in the sample. direct_weighted_reads (a true partition) must
    be used instead."""
    from fillet.relic_lca import TaxonSummary

    summaries = [
        # Species "9" (Bison bison): 80 reads directly assigned to it.
        TaxonSummary(taxid="9", name="Bison bison", rank="species",
                     sample_id="s1", direct_weighted_reads=80.0, cumulative_weighted_reads=80.0),
        # Genus "8" (Bison): its OWN direct reads are 0 (pure LCA-collapsed
        # passthrough), but cumulative_weighted_reads rolls up its child "9"'s
        # 80 reads too (relic_lca.py convention) -- a real ancestor-rollup row.
        TaxonSummary(taxid="8", name="Bison", rank="genus",
                     sample_id="s1", direct_weighted_reads=0.0, cumulative_weighted_reads=80.0),
        # Species "10" (Bos taurus): 20 reads directly assigned, no ancestor row present.
        TaxonSummary(taxid="10", name="Bos taurus", rank="species",
                     sample_id="s1", direct_weighted_reads=20.0, cumulative_weighted_reads=20.0),
    ]
    annotated = annotate_dirichlet_ci(summaries, alpha=0.0)
    bison_species = next(t for t in annotated if t.taxid == "9")
    bison_genus = next(t for t in annotated if t.taxid == "8")
    bos = next(t for t in annotated if t.taxid == "10")

    # True partition: 80 + 0 + 20 = 100 reads total, NOT 80 + 80 + 20 = 180
    # (what summing cumulative_weighted_reads across these 3 rows would give).
    assert bison_species.proportion_posterior_mean == pytest.approx(80.0 / 100.0, rel=1e-6)
    assert bos.proportion_posterior_mean == pytest.approx(20.0 / 100.0, rel=1e-6)
    # The pure-passthrough ancestor row has zero DIRECT evidence of its own --
    # must not appear to hold 80% of the sample just because its rolled-up
    # cumulative count is high.
    assert bison_genus.proportion_posterior_mean == pytest.approx(0.0, abs=1e-6)


# ---------------------------------------------------------------------------
# Coverage gap tests — lines 122-127, 272, 304-306, 332, 350, 359, 372, 383-412
# ---------------------------------------------------------------------------

def test_compute_dirichlet_ci_scipy_fallback(monkeypatch):
    """Lines 122-127: Normal approximation used when scipy.stats raises."""
    import scipy.stats
    monkeypatch.setattr(scipy.stats.beta, "ppf", lambda *a, **kw: 1 / 0)
    mean, lo, hi = compute_dirichlet_ci(3.0, 7.0, 10, alpha=0.5)
    assert 0.0 < mean < 1.0
    assert 0.0 <= lo <= mean
    assert mean <= hi <= 1.0


def test_damage_log_lr_zero_for_low_lambda(monkeypatch):
    """Line 272: _damage_log_lr returns 0.0 when estimated rate ≤ _MODERN_DAMAGE_RATE."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)
    clf._current_damage_rates = {("s1", "9"): 0.01}  # below _MODERN_DAMAGE_RATE=0.02
    clf._current_sample_id = "s1"
    h = _make_damaged_hit("9", ct_fraction=0.8)
    anc_map = {"9": tax.ancestors("9", include_self=True)}
    llr = clf._damage_log_lr(h, anc_map)
    clf._current_damage_rates = None
    clf._current_sample_id = ""
    assert llr == 0.0


def test_base_score_with_active_damage_weight():
    """Lines 304-306: _base_score applies damage LLR when weight>0 and rates are set."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)
    h = _make_damaged_hit("9", ct_fraction=0.8)
    clf._current_damage_rates = {("s1", "9"): 0.25}
    clf._current_sample_id = "s1"
    anc_map = {"9": tax.ancestors("9", include_self=True)}
    score = clf._base_score(h, 100.0, anc_cache=anc_map)
    clf._current_damage_rates = None
    clf._current_sample_id = ""
    assert score > 0.0


def test_classify_groups_with_em_zero_iterations():
    """Line 332: em_iterations=0 uses streaming path (no EM loop)."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax)
    hits = [_hit("9", 120)]
    result = clf.classify_groups_with_em([("r1", hits)], "s1", em_iterations=0)
    assert len(result) == 1


def test_classify_groups_with_em_ambiguous_read():
    """Lines 350, 383-402: Reads with posterior < threshold enter ambiguous bucket and are re-classified."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=0.0)
    clf._em_reclass_threshold = 1.1  # impossible to reach → all reads become ambiguous
    hits = [_hit("9", 120)]
    result = clf.classify_groups_with_em([("r1", hits)], "s1", em_iterations=1)
    assert len(result) == 1
    assert result[0].assigned_taxid != ""


def test_classify_groups_with_em_unclassified_read_in_em_loop():
    """Line 359: The 'continue' branch fires for reads assigned taxid '0' in the EM loop."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax)
    # taxid "999" does not exist → _hit_passes returns False → read gets taxid "0"
    bad_hit = Hit(
        read_id="r1",
        taxid="999",
        subject_id="ref_999",
        pident=95.0,
        aln_len=50,
        mismatch=0,
        gapopen=0,
        qstart=1,
        qend=50,
        sstart=1,
        send=50,
        evalue=1e-20,
        bitscore=100.0,
        qlen=50,
        qseq=None,
        sseq=None,
    )
    good_hit = _hit("9", 120)
    result = clf.classify_groups_with_em(
        [("r1", [bad_hit]), ("r2", [good_hit])], "s1", em_iterations=1
    )
    taxids = {a.assigned_taxid for a in result}
    assert "0" in taxids  # the bad read stays unclassified


def test_classify_groups_with_em_damage_weight_active():
    """Line 372: damage_rates are estimated when damage_likelihood_weight > 0."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, damage_weight=0.3)
    clf._em_reclass_threshold = 1.1
    hits = [_make_damaged_hit("9", ct_fraction=0.6)]
    result = clf.classify_groups_with_em([("r1", hits)], "s1", em_iterations=1)
    assert len(result) == 1


def test_classify_groups_with_em_two_iterations():
    """Line 412: ambiguous_hits dict is updated after iteration N < em_iterations-1."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=0.0)
    clf._em_reclass_threshold = 1.1
    hits = [_hit("9", 120)]
    result = clf.classify_groups_with_em([("r1", hits)], "s1", em_iterations=2)
    assert len(result) == 1


def test_classify_groups_with_em_actually_changed_branch():
    """Lines 396-397: em_refined flag set when EM re-classification changes the assignment."""
    tax = _make_taxonomy()
    clf = _make_classifier(tax, alpha=0.0)
    # Amplify EM weight so strong evidence for taxid 9 overrides cross-clade conflict
    clf._w_em = 5.0
    clf._em_reclass_threshold = 1.1
    # r1 conflicts between taxid 9 (Bovidae) and 13 (Delphinidae) → LCA = Mammalia (5)
    # r2..r49 strongly support taxid 9 → large em_support for Bison bison lineage.
    # A near (not exact) tie: an exact cross-clade tie is deliberately held at its LCA
    # through EM (weights.cross_clade_tie_symmetric), so it would not exercise this path.
    hits_r1 = [_hit("9", 120), _hit("13", 119)]
    groups = [("r1", hits_r1)] + [
        (f"r{i}", [_hit("9", 200, read_id=f"r{i}")])
        for i in range(2, 50)
    ]
    result = clf.classify_groups_with_em(groups, "s1", em_iterations=1)
    r1 = next(r for r in result if r.read_id == "r1")
    assert r1.em_refined == 1  # assignment changed → dc_replace was called


class TestCmdClassifyWarnsOnBayesianModeGaps:
    """cmd_classify must always warn (not silently degrade) when --dirichlet-alpha/
    --damage-weight select BayesianRelicLCAClassifier, which has no constructor
    path for uniqueness_index/barcode_index at all and skips the base
    classifier's post-EM coherence-lift/rank-cap cleanup steps -- both real,
    confirmed gaps (see project_pending_decisions.md item 1). Currently a
    dormant path (both flags default 0.0, no production config touches them),
    so a loud warning (not a hard refuse) is the proportionate fix."""

    def _args(self, tmp_path, extra):
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n9606\t|\t1\t|\tspecies\t|\n")
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text("read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n")
        outdir = tmp_path / "out"
        parser = build_parser()
        return parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve", "--no-supplementary-report",
            "--no-damage-plots", "--em-iterations", "0",
            *extra,
        ])

    def test_warns_when_dirichlet_alpha_set(self, tmp_path, capsys):
        import fillet.cli as cli_mod

        args = self._args(tmp_path, ["--dirichlet-alpha", "0.5"])
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        err = capsys.readouterr().err
        assert "WARNING" in err and "UniqWeight" in err and "coherence-lift" in err

    def test_warns_when_damage_weight_set(self, tmp_path, capsys):
        import fillet.cli as cli_mod

        args = self._args(tmp_path, ["--damage-weight", "0.3"])
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        err = capsys.readouterr().err
        assert "WARNING" in err and "Bayesian" in err

    def test_no_warning_on_standard_classifier_path(self, tmp_path, capsys):
        import fillet.cli as cli_mod

        args = self._args(tmp_path, [])
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        err = capsys.readouterr().err
        assert "Bayesian" not in err
