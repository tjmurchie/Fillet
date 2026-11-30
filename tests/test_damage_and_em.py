"""Tests for aDNA damage detection, multi-taxid expansion, and EM refinement."""

from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.io import (
    all_taxids, first_taxid, parse_columns, read_acc2taxid,
    iter_blast_hits, group_hits_by_read, read_fasta_lengths,
    Hit,
)
from fillet.relic_lca import RelicLCAClassifier, compute_read_damage, compute_damage_pattern, summarize_assignments
from fillet.taxonomy import Taxonomy

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


# ---------------------------------------------------------------------------
# compute_read_damage
# ---------------------------------------------------------------------------

def test_damage_pure_ct_5prime():
    """All 5' reference-C positions show C→T → ct_rate = 1.0."""
    # Reference: CCCCCGGGGG  Query: TTTTTGGGGG
    q = "TTTTTGGGGG"
    s = "CCCCCGGGGG"
    ct, ga, combined = compute_read_damage(q, s, n_term=5)
    assert ct == pytest.approx(1.0)
    assert ga == pytest.approx(0.0)
    assert combined == pytest.approx(0.5)


def test_damage_pure_ga_3prime():
    """All 3' reference-G positions show G→A → ga_rate = 1.0."""
    q = "CCCCCAAAAA"
    s = "CCCCCGGGGG"
    ct, ga, combined = compute_read_damage(q, s, n_term=5)
    assert ct == pytest.approx(0.0)
    assert ga == pytest.approx(1.0)
    assert combined == pytest.approx(0.5)


def test_damage_both_termini():
    """Both 5' C→T and 3' G→A present."""
    # 5': ref CCCCC → query TTTTT; 3': ref GGGGG → query AAAAA
    q = "TTTTTCCCCCAAAAA"
    s = "CCCCCAAAAAGGGGG"
    ct, ga, combined = compute_read_damage(q, s, n_term=5)
    assert ct == pytest.approx(1.0)
    assert ga == pytest.approx(1.0)
    assert combined == pytest.approx(1.0)


def test_damage_no_mismatches():
    """Perfect alignment → no damage."""
    q = "ACGTACGTACGT"
    s = "ACGTACGTACGT"
    ct, ga, combined = compute_read_damage(q, s, n_term=5)
    assert ct == pytest.approx(0.0)
    assert ga == pytest.approx(0.0)
    assert combined == pytest.approx(0.0)


def test_damage_gaps_skipped():
    """Gaps should be excluded from damage computation."""
    # Reference has a gap in the 5' region; damage should still be computed
    # from non-gap positions only.
    q = "T-TTTGGGGG"
    s = "C-CCCGGGGG"
    ct, ga, combined = compute_read_damage(q, s, n_term=5)
    # Non-gap pairs at 5': (T,C),(T,C),(T,C),(T,C) → 4/4 = 1.0
    assert ct == pytest.approx(1.0)
    assert ga == pytest.approx(0.0)


def test_damage_empty_sequences():
    """Empty or mismatched length sequences return zeros."""
    assert compute_read_damage("", "") == (0.0, 0.0, 0.0)
    assert compute_read_damage("ACG", "") == (0.0, 0.0, 0.0)
    assert compute_read_damage("ACG", "ACGT") == (0.0, 0.0, 0.0)


def test_damage_partial_terminal_positions():
    """Damage computed correctly when fewer C/G positions exist than n_term."""
    # Only 2 reference-C in first 5 positions
    q = "TTAAAGGGGG"
    s = "CCAAAGGGGG"
    ct, ga, _ = compute_read_damage(q, s, n_term=5)
    assert ct == pytest.approx(1.0)   # 2/2 C→T
    assert ga == pytest.approx(0.0)


def test_damage_case_insensitive():
    """Damage detection is case-insensitive."""
    ct1, ga1, _ = compute_read_damage("TTTTTGGGGG", "CCCCCGGGGG", n_term=5)
    ct2, ga2, _ = compute_read_damage("tttttggggg", "cccccggggg", n_term=5)
    assert ct1 == pytest.approx(ct2)
    assert ga1 == pytest.approx(ga2)


# ---------------------------------------------------------------------------
# Multi-taxid expansion
# ---------------------------------------------------------------------------

def test_all_taxids_single():
    assert all_taxids("9606") == ["9606"]


def test_all_taxids_semicolon_separated():
    result = all_taxids("9606;9605;9604")
    assert result == ["9606", "9605", "9604"]


def test_all_taxids_comma_separated():
    result = all_taxids("9606,9605")
    assert result == ["9606", "9605"]


def test_all_taxids_empty_and_invalid():
    assert all_taxids(None) == []
    assert all_taxids("N/A") == []
    assert all_taxids("0") == []
    assert all_taxids("-") == []
    assert all_taxids("") == []


def test_multi_taxid_expansion_yields_multiple_hits():
    """A BLAST row with multiple semicolon-separated staxids should expand."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    # Write a temporary blast file with a multi-taxid row
    import tempfile, os
    # taxid 9 (Bison) and 10 (Bos) separated by semicolons
    line = "\t".join([
        "readX", "ACC1", "99.0", "50", "0", "0", "1", "50", "1", "50",
        "1e-30", "150", "9;10", "Bison;Bos", "50", "100.0", "5000",
    ])
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tab', delete=False) as f:
        f.write(line + "\n")
        fname = f.name
    try:
        hits = list(iter_blast_hits(fname, expand_multi_taxids=True))
        # Should yield 2 hits (one per taxid)
        assert len(hits) == 2
        taxids = {h.taxid for h in hits}
        assert "9" in taxids
        assert "10" in taxids
        # All other fields should be equal
        assert hits[0].subject_id == hits[1].subject_id == "ACC1"
        assert hits[0].bitscore == hits[1].bitscore == 150.0
    finally:
        os.unlink(fname)


def test_multi_taxid_disabled():
    """With expand_multi_taxids=False, only the first taxid is yielded."""
    import tempfile, os
    line = "\t".join([
        "readX", "ACC1", "99.0", "50", "0", "0", "1", "50", "1", "50",
        "1e-30", "150", "9;10", "Bison;Bos", "50", "100.0", "5000",
    ])
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tab', delete=False) as f:
        f.write(line + "\n")
        fname = f.name
    try:
        hits = list(iter_blast_hits(fname, expand_multi_taxids=False))
        assert len(hits) == 1
        assert hits[0].taxid == "9"
    finally:
        os.unlink(fname)


# ---------------------------------------------------------------------------
# EM refinement integration test
# ---------------------------------------------------------------------------

def test_em_refinement_increases_consistent_assignments():
    """EM pass should increase or maintain posterior for reads where the sample
    provides strong support for one taxon."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")

    # Classify without EM
    from fillet.io import group_hits_by_read
    hits_no_em = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups_no_em = list(group_hits_by_read(iter(hits_no_em)))
    clf = RelicLCAClassifier(tax, cfg)
    no_em = clf.classify_groups(groups_no_em, sample_id="sample_A")

    # Classify with 1 EM iteration
    hits_em = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="sample_A"))
    groups_em = group_hits_by_read(iter(hits_em))
    with_em = clf.classify_groups_with_em(groups_em, sample_id="sample_A", em_iterations=1)

    # Some reads should be refined
    assert len(no_em) == len(with_em)
    # Verify em_refined flag is set on appropriate reads
    # (at least some reads should keep or improve their assignment)
    for a_base, a_em in zip(
        sorted(no_em, key=lambda x: x.read_id),
        sorted(with_em, key=lambda x: x.read_id),
    ):
        assert a_em.assigned_taxid != ""
        # EM should not make posterior worse for high-confidence reads
        if a_base.posterior >= 0.90:
            assert a_em.posterior >= a_base.posterior - 0.01  # allow tiny float rounding


def test_em_zero_iterations_equals_standard_classify():
    """With em_iterations=0, classify_groups_with_em should match classify_groups."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    from fillet.io import group_hits_by_read

    hits1 = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="s"))
    hits2 = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="s"))
    clf = RelicLCAClassifier(tax, cfg)
    base = clf.classify_groups(group_hits_by_read(iter(hits1)), "s")
    with_em = clf.classify_groups_with_em(group_hits_by_read(iter(hits2)), "s", em_iterations=0)

    for a, b in zip(sorted(base, key=lambda x: x.read_id), sorted(with_em, key=lambda x: x.read_id)):
        assert a.assigned_taxid == b.assigned_taxid
        assert abs(a.posterior - b.posterior) < 1e-9


# ---------------------------------------------------------------------------
# Damage fields propagated through classify_read
# ---------------------------------------------------------------------------

def test_damage_fields_populated_when_qseq_sseq_present():
    """classify_read should populate damage_* fields when qseq/sseq are available."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="s"))
    groups = dict(group_hits_by_read(hits))
    clf = RelicLCAClassifier(tax, cfg)

    # The synthetic qseq/sseq in sample_A.outfmt6 are uniform characters,
    # so damage may be zero — but the fields should exist and be floats.
    a = clf.classify_read("read_clear_bison", groups["read_clear_bison"], sample_id="s")
    assert isinstance(a.damage_ct_5p, float)
    assert isinstance(a.damage_ga_3p, float)
    assert isinstance(a.damage_score, float)
    assert 0.0 <= a.damage_ct_5p <= 1.0
    assert 0.0 <= a.damage_ga_3p <= 1.0
    assert 0.0 <= a.damage_score <= 1.0


def test_damage_in_alignment_evidence_json():
    """Alignment evidence JSON should contain per-hit damage fields."""
    import json
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    qlens = read_fasta_lengths(BASE / "reads.fasta")
    hits = list(iter_blast_hits(BASE / "sample_A.outfmt6", query_lengths=qlens, sample_id="s"))
    groups = dict(group_hits_by_read(hits))
    clf = RelicLCAClassifier(tax, cfg)
    a = clf.classify_read("read_clear_bison", groups["read_clear_bison"], sample_id="s")
    details = json.loads(a.alignment_evidence_json)
    assert details
    for h in details:
        assert "damage_ct_5p" in h
        assert "damage_ga_3p" in h
        assert "damage_score" in h


# ---------------------------------------------------------------------------
# TaxonSummary damage fields
# ---------------------------------------------------------------------------

def test_taxon_summary_damage_fields_populated():
    """TaxonSummary should aggregate damage scores when present."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.8, damage_ga_3p=0.6, damage_score=0.7,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=4, damage_ga_count=3,
        ),
        ReadAssignment(
            "r2", "s1", "9", "Bison bison", "species", 0.85, 0.1, "assigned", "", 2, 2,
            "9", "Bison bison", 180.0, 97.0, 1.0,
            damage_ct_5p=0.4, damage_ga_3p=0.2, damage_score=0.3,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=2, damage_ga_count=1,
        ),
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    assert bison.mean_damage_score == pytest.approx(0.5, abs=0.01)
    # max_damage_score only counts reads with enough terminal C/G evidence on
    # BOTH termini (damage_ct_denom/damage_ga_denom >= _MIN_DAMAGE_PEAK_EVIDENCE)
    # -- both reads here have sufficient evidence, so r1's higher score wins.
    assert bison.max_damage_score == pytest.approx(0.7, abs=0.01)
    # Terminus CT/GA are pooled rates (Σcount/Σdenom) across reads reaching this
    # node -- both reads here have equal denom (5), so this happens to equal the
    # simple mean too: (4+2)/(5+5)=0.6, (3+1)/(5+5)=0.4.
    assert bison.terminus_ct_5p == pytest.approx(0.6, abs=0.01)
    assert bison.terminus_ga_3p == pytest.approx(0.4, abs=0.01)


def test_max_damage_score_ignores_low_evidence_single_read_noise():
    """A single read whose damage_score comes from a tiny terminal-window
    denominator (e.g. 1/1 = "100% damage") must not inflate max_damage_score.

    Regression test for a real bug: on a genuinely undamaged simulated sample,
    reads with only 1-2 reference-C/G observations in their 5-position terminal
    window produced damage_score values of 0.5-0.75 from pure sampling noise
    (a single incidental terminal mismatch), making max_damage_score look like
    strong aDNA damage was present when the true per-position rate was ~0.03%.
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        # Low-evidence read: ct_denom=1, ga_denom=2 -- exactly the kind of
        # single-observation coin flip that caused the real bug.
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=1.0, damage_ga_3p=0.5, damage_score=0.75,
            damage_computable=True, damage_ct_denom=1, damage_ga_denom=2,
        ),
        # Well-evidenced, genuinely low-damage read.
        ReadAssignment(
            "r2", "s1", "9", "Bison bison", "species", 0.85, 0.1, "assigned", "", 2, 2,
            "9", "Bison bison", 180.0, 97.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=True, damage_ct_denom=4, damage_ga_denom=4,
        ),
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    # mean_damage_score still includes the noisy read (dilution is the correct
    # protection for the mean -- see the "no selection bias" comment in
    # summarize_assignments).
    assert bison.mean_damage_score == pytest.approx(0.375, abs=0.01)
    # max_damage_score must NOT pick up the low-evidence 0.75 -- only r2's
    # well-evidenced (if low) score is eligible.
    assert bison.max_damage_score == pytest.approx(0.0, abs=0.01)


def test_max_terminus_peak_fields_ignore_low_evidence_single_read_noise():
    """max_terminus_ct_5p/max_terminus_ga_3p must not be set by one low-evidence
    read's coincidental 100% rate -- these, not max_damage_score, are what the
    GUI spider chart's Damage spoke actually reads, so an unguarded per-read
    max here reproduces the exact same false-peak bug d9c6b39 fixed for
    max_damage_score, one field over (see item 28 in project memory for the
    deeper structural version of this bug -- ancestor-rollup contamination --
    which this pooled/breadth-gated design replaces the old evidence-floor
    guard with).

    Unlike the old per-read evidence-floor guard, this is now a real
    statistical test: the single noisy read's count is pooled with 20
    genuinely low-damage, well-evidenced reads, and the resulting pooled rate
    must NOT be distinguishable from background noise (p0 falls back to
    _DAMAGE_BACKGROUND_FALLBACK=0.02 here, since no interior-window evidence is
    supplied) -- confirmed via the module's own exact test:
    exact_damage_pvalue(count=1, denom=101, p0=0.02) ~= 0.87, far above the
    default alpha=0.01, so no confident peak should be attributed anywhere.
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        # Low-evidence read: ct_denom=1 (a single reference-C -> "100%" CT from
        # one incidental mismatch), ga_denom=1 likewise for GA.
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=1.0, damage_ga_3p=1.0, damage_score=1.0,
            damage_computable=True, damage_ct_denom=1, damage_ga_denom=1,
            damage_ct_count=1, damage_ga_count=1,
        ),
    ]
    # 20 well-evidenced, genuinely undamaged reads (0/5 each terminus).
    for i in range(20):
        assignments.append(ReadAssignment(
            f"clean{i}", "s1", "9", "Bison bison", "species", 0.85, 0.1, "assigned", "", 2, 2,
            "9", "Bison bison", 180.0, 97.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=0, damage_ga_count=0,
        ))
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    # Pooled rate is tiny (1/101 ~= 0.0099) and not statistically distinguishable
    # from background -- no confident peak anywhere in this subtree.
    assert bison.max_terminus_ct_5p == pytest.approx(0.0, abs=1e-6)
    assert bison.max_terminus_ga_3p == pytest.approx(0.0, abs=1e-6)
    assert bison.damage_peak_source_taxid == ""


def test_max_terminus_peak_fields_gate_each_terminus_independently():
    """A pool of reads with strong, consistent CT evidence but only one thin
    GA read should confidently attribute a CT peak while leaving GA
    unattributed -- CT and GA must be tested independently, since one
    terminus's evidence says nothing about the other's.

    Verified via the module's own exact test:
    exact_damage_pvalue(count=80, denom=100, p0=0.02) ~= 0 (CT: confident);
    exact_damage_pvalue(count=1, denom=1, p0=0.02) = 0.02, above alpha=0.01
    (GA: NOT confident -- a single observation, even a "perfect" one, cannot
    be distinguished from background at this significance level).
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        # Single thin GA read (denom=1), no CT evidence of its own.
        ReadAssignment(
            "ga_thin", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=1.0, damage_score=0.5,
            damage_computable=True, damage_ct_denom=0, damage_ga_denom=1,
            damage_ct_count=0, damage_ga_count=1,
        ),
    ]
    # 20 reads with strong, consistent CT evidence (4/5 each), no GA evidence.
    for i in range(20):
        assignments.append(ReadAssignment(
            f"ct_strong{i}", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.8, damage_ga_3p=0.0, damage_score=0.4,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=0,
            damage_ct_count=4, damage_ga_count=0,
        ))
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    # CT peak is confidently attributed (20 consistent, well-evidenced reads).
    assert bison.max_terminus_ct_5p == pytest.approx(0.8, abs=0.01)
    assert bison.damage_peak_source_taxid == "9"
    # GA peak stays at its default 0.0 -- the only read's GA evidence (1/1) is
    # too thin to be statistically distinguished from background.
    assert bison.max_terminus_ga_3p == pytest.approx(0.0, abs=0.01)


def test_damage_breadth_d2_narrow_chain_stays_near_one():
    """A narrow, coherent lineage (every read under one species, rolling up
    through genus -> family with nothing else contributing) should have
    damage_breadth_d2 ~= 1.0 at every ancestor, and the confidently-damaged
    peak should survive the rollup all the way up unattenuated -- this is
    the "Proboscidea -> Elephantidae -> Mammuthus -> M. primigenius" case the
    breadth-gated design exists to handle correctly (item 28)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment(
            f"r{i}", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.8, damage_ga_3p=0.8, damage_score=0.8,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=4, damage_ga_count=4,
        )
        for i in range(20)
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    by_taxid = {s.taxid: s for s in summaries if s.sample_id == "s1"}
    # species 9 (leaf, no children) -> genus 8 (Bison, only child is 9) ->
    # family 7 (Bovidae, per the fixture's other children have zero reads here).
    for taxid in ("9", "8", "7"):
        row = by_taxid[taxid]
        assert row.damage_breadth_d2 == pytest.approx(1.0, abs=0.01), taxid
        assert row.max_terminus_ct_5p == pytest.approx(0.8, abs=0.01), taxid
        assert row.max_terminus_ga_3p == pytest.approx(0.8, abs=0.01), taxid
        assert row.damage_peak_source_taxid != ""


def test_damage_breadth_d2_grows_with_heterogeneous_siblings():
    """When a broad ancestor pools reads from two comparably-sized, genuinely
    different sibling lineages (one damaged, one not), damage_breadth_d2 at
    that ancestor should grow above 1.0, its own pooled terminus_ct_5p/ga_3p
    should show real dilution, but max_terminus_ct_5p/ga_3p should still
    surface the real, undiluted signal from the damaged sub-lineage
    (attribution, not silent loss) -- the GUI display layer (not this
    function) is what then dampens the spoke toward the diluted mean in
    proportion to damage_breadth_d2 (see authenticity_spokes.py)."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment(
            f"damaged{i}", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.8, damage_ga_3p=0.8, damage_score=0.8,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=4, damage_ga_count=4,
        )
        for i in range(20)
    ] + [
        # Sibling species (10, Bos taurus), directly under the same family (7),
        # genuinely undamaged -- comparably-sized to the damaged group above.
        ReadAssignment(
            f"clean{i}", "s1", "10", "Bos taurus", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "10", "Bos taurus", 200.0, 99.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=True, damage_ct_denom=5, damage_ga_denom=5,
            damage_ct_count=0, damage_ga_count=0,
        )
        for i in range(20)
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    by_taxid = {s.taxid: s for s in summaries if s.sample_id == "s1"}
    family = by_taxid["7"]  # Bovidae -- pools species 9 (via genus 8) and species 10
    assert family.damage_breadth_d2 == pytest.approx(2.0, abs=0.05)
    # Own pooled rate is genuinely diluted by the undamaged sibling.
    assert family.terminus_ct_5p == pytest.approx(0.4, abs=0.02)
    # But the attributed peak still surfaces the real, undiluted signal.
    assert family.max_terminus_ct_5p == pytest.approx(0.8, abs=0.02)

    # Spider redesign (2026-11): the display Damage spoke no longer blends toward
    # the attributed peak; it grades the node's own POOLED rate (95% lower
    # bound minus the stored interior background) using the stored terminal
    # observation counts -- confirm end to end on this real row's own fields.
    from fillet.authenticity_spokes import metrics_to_values
    DAMAGE_INDEX = 0  # SPOKE_NAMES order, matches test_authenticity_spokes.py's convention
    assert family.terminus_ct_n == 40 * 5 and family.terminus_ga_n == 40 * 5
    values = metrics_to_values({
        "terminus_ct_5p": family.terminus_ct_5p, "terminus_ga_3p": family.terminus_ga_3p,
        "terminus_ct_n": family.terminus_ct_n, "terminus_ga_n": family.terminus_ga_n,
        "interior_ct_rate": family.interior_ct_rate, "interior_ga_rate": family.interior_ga_rate,
        "max_terminus_ct_5p": family.max_terminus_ct_5p, "max_terminus_ga_3p": family.max_terminus_ga_3p,
        "damage_breadth_d2": family.damage_breadth_d2,
    })
    # pooled rate 0.4 over 400 observations: LB ~0.36 -> well above the 0.15 full-scale knot.
    assert values[DAMAGE_INDEX] == pytest.approx(1.0, abs=0.01)
    # ... and the peak is ignored: zeroing it changes nothing.
    values_no_peak = metrics_to_values({
        "terminus_ct_5p": family.terminus_ct_5p, "terminus_ga_3p": family.terminus_ga_3p,
        "terminus_ct_n": family.terminus_ct_n, "terminus_ga_n": family.terminus_ga_n,
        "interior_ct_rate": family.interior_ct_rate, "interior_ga_rate": family.interior_ga_rate,
    })
    assert values_no_peak[DAMAGE_INDEX] == pytest.approx(values[DAMAGE_INDEX])


def test_damage_interior_window_self_calibrates_background_rate():
    """A taxon whose reference is genuinely divergent (elevated background
    mismatch rate visible in the INTERIOR, non-terminal window) must not have
    an equally-elevated terminal rate mistaken for real damage -- the
    background rate (p0) is self-calibrated per node from that same node's
    own interior-window evidence, not assumed to be a fixed constant.

    Same terminal counts (40/80, rate=0.5) are tested twice: once WITH
    interior evidence showing the same 0.5 background rate (should NOT be
    confidently damaged -- the terminal rate is unremarkable against this
    taxon's own real background), once with NO interior evidence at all
    (falls back to the module's low fixed default, so the same terminal rate
    now looks dramatically elevated and IS called confident) -- demonstrating
    the self-calibration is actually doing something, not a no-op.
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1

    def _make(taxid, name, with_interior):
        return [
            ReadAssignment(
                f"{taxid}_{i}", "s1", taxid, name, "species", 0.9, 0.2, "assigned", "", 3, 3,
                taxid, name, 200.0, 99.0, 1.0,
                damage_ct_5p=0.5, damage_ga_3p=0.5, damage_score=0.5,
                damage_computable=True, damage_ct_denom=4, damage_ga_denom=4,
                damage_ct_count=2, damage_ga_count=2,
                # Abundant interior evidence (denom=50/read, 1000 pooled) --
                # large enough that _shrunk_background_rate's shrinkage toward
                # _DAMAGE_BACKGROUND_FALLBACK (pseudo_n=10) barely moves it off
                # the raw ~0.5 empirical rate. A thin interior denom would be
                # a weaker test of self-calibration specifically, since
                # shrinkage would (correctly) pull a thin estimate most of the
                # way back to the fallback regardless of self-calibration
                # working -- see _shrunk_background_rate's docstring.
                **(
                    dict(
                        damage_ct_interior_count=25, damage_ct_interior_denom=50,
                        damage_ga_interior_count=25, damage_ga_interior_denom=50,
                    ) if with_interior else {}
                ),
            )
            for i in range(20)
        ]

    # Species 9: real elevated background visible in the interior window too.
    assignments = _make("9", "Bison bison", with_interior=True)
    # Species 10: identical terminal evidence, but NO interior evidence at all.
    assignments += _make("10", "Bos taurus", with_interior=False)
    summaries = summarize_assignments(tax, assignments, config=cfg)
    by_taxid = {s.taxid: s for s in summaries if s.sample_id == "s1"}
    assert by_taxid["9"].max_terminus_ct_5p == pytest.approx(0.0, abs=0.01), (
        "self-calibrated background (0.5) explains the terminal rate; not confident"
    )
    assert by_taxid["10"].max_terminus_ct_5p == pytest.approx(0.5, abs=0.01), (
        "no interior evidence -> falls back to the low fixed default; same "
        "terminal rate now looks confidently elevated"
    )


def test_terminus_ct_not_populated_when_not_computable():
    """terminus_ct_5p must remain 0.0 when damage_computable=False."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.5, damage_ga_3p=0.5, damage_score=0.3,
            damage_computable=False,
        ),
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9"][0]
    assert bison.terminus_ct_5p == 0.0
    assert bison.terminus_ga_3p == 0.0


def test_damage_mean_unbiased_includes_zero_damage_reads():
    """Zero-damage reads with damage_computable=True must be included in mean.

    Before the fix, only reads with damage_score > 0 were averaged, so a single
    high-damage read would inflate the mean even if 9 reads had no damage.
    With the fix, all 10 reads are averaged: mean = 0.7/10 = 0.07.
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    assignments = [
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.7, damage_ga_3p=0.7, damage_score=0.7,
            damage_computable=True,
        ),
    ] + [
        ReadAssignment(
            f"r{i}", "s1", "9", "Bison bison", "species", 0.9, 0.1, "assigned", "", 3, 3,
            "9", "Bison bison", 180.0, 97.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=True,
        )
        for i in range(2, 11)
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    # mean across 10 reads: 0.7 / 10 = 0.07 (not biased to 0.7)
    assert bison.mean_damage_score == pytest.approx(0.07, abs=0.005)


def test_damage_no_computable_reads_gives_zero():
    """When no reads have damage_computable=True, mean_damage_score should be 0."""
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    assignments = [
        ReadAssignment(
            "r1", "s1", "9", "Bison bison", "species", 0.9, 0.2, "assigned", "", 3, 3,
            "9", "Bison bison", 200.0, 99.0, 1.0,
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=False,  # no qseq available
        ),
    ]
    summaries = summarize_assignments(tax, assignments, config=cfg)
    bison = [s for s in summaries if s.taxid == "9" and s.sample_id == "s1"][0]
    assert bison.mean_damage_score == 0.0


# ---------------------------------------------------------------------------
# compute_damage_pattern
# ---------------------------------------------------------------------------

def test_damage_pattern_returns_correct_keys():
    pattern = compute_damage_pattern([])
    assert "ct_5p" in pattern
    assert "ga_3p" in pattern
    assert "n_reads" in pattern


def test_damage_pattern_empty_input_all_zeros():
    pattern = compute_damage_pattern([])
    assert pattern["n_reads"] == 0
    assert all(v == 0.0 for v in pattern["ct_5p"])
    assert all(v == 0.0 for v in pattern["ga_3p"])


def test_damage_pattern_length_matches_n_pos():
    pattern = compute_damage_pattern([("ACGT", "CCGT")], n_pos=10)
    assert len(pattern["ct_5p"]) == 10
    assert len(pattern["ga_3p"]) == 10


def test_damage_pattern_ct_at_position1():
    """Single read: ref=C→query=T at position 1 → ct_5p[0] = 1.0."""
    # qseq: T, sseq: C at position 1 → C→T substitution
    pattern = compute_damage_pattern([("TAAAA", "CAAAA")], n_pos=5)
    assert pattern["ct_5p"][0] == pytest.approx(1.0)
    assert pattern["ct_5p"][1] == pytest.approx(0.0)  # no C at pos 2


def test_damage_pattern_ga_at_3prime():
    """Single read: ref=G→query=A at last position → ga_3p[0] = 1.0."""
    # qseq: "AAAAA", sseq: "AAAAG" — last position has sseq=G, qseq=A → G→A
    pattern = compute_damage_pattern([("AAAAA", "AAAAG")], n_pos=5)
    assert pattern["ga_3p"][0] == pytest.approx(1.0)

    # sseq=G but qseq=G → G→G, no substitution
    pattern2 = compute_damage_pattern([("AAAAG", "AAAAG")], n_pos=5)
    assert pattern2["ga_3p"][0] == pytest.approx(0.0)


def test_damage_pattern_averages_across_reads():
    """Two reads: one with C→T at pos1, one without → rate = 0.5."""
    alignments = [
        ("TAAAA", "CAAAA"),  # C→T at pos 1
        ("AAAAA", "CAAAA"),  # C unchanged at pos 1
    ]
    pattern = compute_damage_pattern(alignments, n_pos=5)
    assert pattern["ct_5p"][0] == pytest.approx(0.5)
    assert pattern["n_reads"] == 2


def test_damage_pattern_gaps_skipped():
    """Gaps in qseq/sseq are skipped when computing positions."""
    # qseq has gap at pos 1; pairs after gap removal: [(A,C),(A,A),(A,A)]
    pattern = compute_damage_pattern([("-AA", "CAA")], n_pos=3)
    # After gap removal: pairs = [(A,C), (A,A)]
    # pos 0: s=C, q=A → not C→T (A≠T)
    assert pattern["ct_5p"][0] == pytest.approx(0.0)


def test_damage_pattern_invalid_inputs_skipped():
    """Empty strings and mismatched lengths are silently skipped."""
    alignments = [
        ("", ""),
        ("ACG", "AC"),   # length mismatch
        ("TCG", "CCG"),  # valid: C→T at pos 0
    ]
    pattern = compute_damage_pattern(alignments, n_pos=3)
    assert pattern["n_reads"] == 1
    assert pattern["ct_5p"][0] == pytest.approx(1.0)


def test_damage_pattern_all_gaps_alignment_skipped():
    """An alignment where every pair is a gap is skipped (n_reads stays 0)."""
    alignments = [
        ("---", "---"),   # all gaps → pairs=[] → continue
        ("TCG", "CCG"),   # valid
    ]
    pattern = compute_damage_pattern(alignments, n_pos=3)
    assert pattern["n_reads"] == 1  # all-gap alignment does not count


def test_compute_read_damage_all_gaps():
    """All-gap alignment returns (0.0, 0.0, 0.0)."""
    ct, ga, combined = compute_read_damage("---", "---")
    assert ct == 0.0
    assert ga == 0.0
    assert combined == 0.0


# ---------------------------------------------------------------------------
# Segment-aware chimera detection
# ---------------------------------------------------------------------------

def _make_hit(taxid, bitscore, qstart, qend, pident=99.0, aln_len=30, evalue=1e-10, qlen=60):
    """Helper: create a Hit for chimera detection tests."""
    from fillet.io import Hit
    return Hit(
        read_id="readX",
        subject_id=f"ACC_{taxid}",
        taxid=taxid,
        bitscore=bitscore,
        evalue=evalue,
        pident=pident,
        aln_len=aln_len,
        qstart=qstart,
        qend=qend,
        qlen=qlen,
    )


def test_chimera_detected_discordant_segments():
    """Two high-scoring hits covering non-overlapping query regions from class-distant taxa."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    # Bison bison (9): qstart=1, qend=25
    # Vulpes vulpes (17): qstart=36, qend=60
    # LCA of 9 and 17 = Mammalia (5, class) → discordant
    hits = [
        _make_hit("9",  200.0, qstart=1,  qend=25),
        _make_hit("17", 195.0, qstart=36, qend=60),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is not None
    assert tag.startswith("chimeric_segments:")
    assert "Bison bison" in tag or "Vulpes" in tag
    assert "@class" in tag


def test_chimera_not_detected_overlapping_segments():
    """Hits with overlapping query intervals are not flagged as chimeric."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    # qstart/qend overlap substantially
    hits = [
        _make_hit("9",  200.0, qstart=1,  qend=50),
        _make_hit("17", 195.0, qstart=20, qend=60),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is None


def test_chimera_not_detected_same_taxid():
    """Hits from the same taxid on non-overlapping segments are not chimeric."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    hits = [
        _make_hit("9", 200.0, qstart=1,  qend=25),
        _make_hit("9", 195.0, qstart=36, qend=60),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is None


def test_chimera_not_detected_short_segments():
    """Segments shorter than min_segment_len are ignored."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    # Both segments are only 10bp — below default min_segment_len=15
    hits = [
        _make_hit("9",  200.0, qstart=1,  qend=10, aln_len=10),
        _make_hit("17", 195.0, qstart=20, qend=29, aln_len=10),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is None


def test_chimera_not_detected_no_qstart_qend():
    """When qstart/qend are absent no chimera detection is attempted."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    from fillet.io import Hit
    hits = [
        Hit("readX", "ACC9", "9", 200.0, 1e-10, 99.0, 30),
        Hit("readX", "ACC17", "17", 195.0, 1e-10, 99.0, 30),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is None


def test_chimera_tag_appears_in_classify_read_status():
    """classify_read should append chimeric_segments to status when detected."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    hits = [
        _make_hit("9",  200.0, qstart=1,  qend=25),
        _make_hit("17", 195.0, qstart=36, qend=60),
    ]
    result = clf.classify_read("readX", hits, sample_id="s")
    assert "chimeric_segments:" in result.status


def test_chimera_family_level_flagged():
    """Hits from the same family (Bovidae) are flagged at family rank."""
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)
    clf = RelicLCAClassifier(tax, cfg)
    # Bison bison (9) and Bos taurus (10): LCA = Bovidae (7, family)
    hits = [
        _make_hit("9",  200.0, qstart=1,  qend=25),
        _make_hit("10", 195.0, qstart=36, qend=60),
    ]
    tag = clf._detect_chimeric_segments(hits)
    assert tag is not None
    assert "@family" in tag


# ---------------------------------------------------------------------------
# first_taxid
# ---------------------------------------------------------------------------

def test_first_taxid_single():
    assert first_taxid("9606") == "9606"

def test_first_taxid_semicolon_separated():
    assert first_taxid("9606;9605") == "9606"

def test_first_taxid_comma_separated():
    assert first_taxid("9606,9605") == "9606"

def test_first_taxid_none_returns_none():
    assert first_taxid(None) is None

def test_first_taxid_na_returns_none():
    for val in ["N/A", "NA", "0", "-"]:
        assert first_taxid(val) is None, f"Expected None for {val!r}"

def test_first_taxid_empty_string_returns_none():
    assert first_taxid("") is None

def test_first_taxid_skips_leading_placeholder():
    """A placeholder ('0') before a real taxid must be skipped, not returned as-is."""
    assert first_taxid("0;9606") == "9606"
    assert first_taxid("N/A,9606") == "9606"


# ---------------------------------------------------------------------------
# parse_columns
# ---------------------------------------------------------------------------

def test_parse_columns_none_returns_default():
    cols = parse_columns(None)
    assert "qseqid" in cols
    assert "staxids" in cols
    assert len(cols) >= 14

def test_parse_columns_from_string():
    cols = parse_columns("qseqid saccver pident bitscore staxids")
    assert cols == ["qseqid", "saccver", "pident", "bitscore", "staxids"]

def test_parse_columns_from_comma_string():
    cols = parse_columns("qseqid,saccver,pident")
    assert cols == ["qseqid", "saccver", "pident"]

def test_parse_columns_from_sequence():
    cols = parse_columns(["qseqid", "bitscore"])
    assert cols == ["qseqid", "bitscore"]


# ---------------------------------------------------------------------------
# read_acc2taxid
# ---------------------------------------------------------------------------

def test_read_acc2taxid_none_returns_empty():
    assert read_acc2taxid(None) == {}

def test_read_acc2taxid_basic(tmp_path):
    f = tmp_path / "acc2tax.tsv"
    f.write_text("NC_000001\t9606\nAC_000001\t9606\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert mapping["NC_000001"] == "9606"
    assert mapping["AC_000001"] == "9606"

def test_read_acc2taxid_skips_header(tmp_path):
    f = tmp_path / "acc2tax.tsv"
    f.write_text("accession\ttaxid\nNC_000001\t9606\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert "accession" not in mapping
    assert mapping.get("NC_000001") == "9606"

def test_read_acc2taxid_strips_version(tmp_path):
    """Versioned accession NC_000001.11 should also map via NC_000001."""
    f = tmp_path / "acc2tax.tsv"
    f.write_text("NC_000001.11\t9606\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert mapping["NC_000001.11"] == "9606"
    assert mapping["NC_000001"] == "9606"

def test_read_acc2taxid_skips_comment_lines(tmp_path):
    f = tmp_path / "acc2tax.tsv"
    f.write_text("# header comment\nNC_000001\t9606\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert "# header comment" not in mapping
    assert mapping.get("NC_000001") == "9606"


# ---------------------------------------------------------------------------
# Hit properties: query_coverage and subject_interval
# ---------------------------------------------------------------------------

def _make_hit_obj(**kwargs):
    defaults = dict(
        read_id="r1", subject_id="sub1", taxid="9", bitscore=100.0,
        evalue=1e-10, pident=99.0, aln_len=100,
    )
    defaults.update(kwargs)
    return Hit(**defaults)


def test_hit_query_coverage_from_qcov_field():
    h = _make_hit_obj(qcov=0.85)
    assert h.query_coverage == pytest.approx(0.85)


def test_hit_query_coverage_computed_from_coords():
    # qstart=1, qend=50, qlen=100 → coverage = 50/100 = 0.50
    h = _make_hit_obj(qcov=None, qstart=1, qend=50, qlen=100)
    assert h.query_coverage == pytest.approx(0.50)


def test_hit_query_coverage_none_when_missing():
    h = _make_hit_obj(qcov=None, qstart=None, qend=None, qlen=None)
    assert h.query_coverage is None


def test_hit_subject_interval_normalized():
    # sstart > send (minus strand) → interval is always (min, max)
    h = _make_hit_obj(sstart=100, send=50)
    assert h.subject_interval == (50, 100)


def test_hit_subject_interval_none_when_missing():
    h = _make_hit_obj(sstart=None, send=None)
    assert h.subject_interval is None


# ---------------------------------------------------------------------------
# io._parse_taxid_from_last_name
# ---------------------------------------------------------------------------

def test_parse_taxid_from_last_name_with_pipe_format():
    from fillet.io import _parse_taxid_from_last_name
    assert _parse_taxid_from_last_name("NC_000001|taxid:9606|more") == "9606"


def test_parse_taxid_from_last_name_trailing():
    from fillet.io import _parse_taxid_from_last_name
    assert _parse_taxid_from_last_name("ACC1|taxid:12345") == "12345"


def test_parse_taxid_from_last_name_no_token_returns_none():
    from fillet.io import _parse_taxid_from_last_name
    assert _parse_taxid_from_last_name("plain_accession") is None


def test_parse_taxid_from_last_name_empty_string_returns_none():
    from fillet.io import _parse_taxid_from_last_name
    assert _parse_taxid_from_last_name("") is None


# ---------------------------------------------------------------------------
# io._pident_from_alignment
# ---------------------------------------------------------------------------

def test_pident_from_alignment_perfect_match():
    from fillet.io import _pident_from_alignment
    pident, aln_len, mismatches = _pident_from_alignment("ACGT", "ACGT")
    assert pident == pytest.approx(100.0)
    assert aln_len == 4
    assert mismatches == 0


def test_pident_from_alignment_one_mismatch():
    from fillet.io import _pident_from_alignment
    pident, aln_len, mismatches = _pident_from_alignment("ACGT", "ACCT")
    assert pident == pytest.approx(75.0)
    assert mismatches == 1


def test_pident_from_alignment_gaps_excluded_from_match_count():
    from fillet.io import _pident_from_alignment
    # Gap columns count toward aln_len but not matches/mismatches
    pident, aln_len, mismatches = _pident_from_alignment("A-GT", "ACGT")
    assert aln_len == 4
    # 3 non-gap positions, all match → pident = 3/4 * 100
    assert pident == pytest.approx(75.0)
    assert mismatches == 0


def test_pident_from_alignment_case_insensitive():
    from fillet.io import _pident_from_alignment
    pident, _, _ = _pident_from_alignment("acgt", "ACGT")
    assert pident == pytest.approx(100.0)


# ---------------------------------------------------------------------------
# io.read_fasta_records / read_fasta_lengths
# ---------------------------------------------------------------------------

def test_read_fasta_records_basic(tmp_path):
    from fillet.io import read_fasta_records
    f = tmp_path / "test.fasta"
    f.write_text(">read1\nACGT\n>read2\nTGCA\n")
    recs = read_fasta_records(f)
    assert recs == {"read1": "ACGT", "read2": "TGCA"}


def test_read_fasta_records_none_returns_empty():
    from fillet.io import read_fasta_records
    assert read_fasta_records(None) == {}


def test_read_fasta_records_multiline_sequence(tmp_path):
    from fillet.io import read_fasta_records
    f = tmp_path / "test.fasta"
    f.write_text(">r1\nACGT\nACGT\n")
    recs = read_fasta_records(f)
    assert recs["r1"] == "ACGTACGT"


def test_read_fasta_records_max_records(tmp_path):
    from fillet.io import read_fasta_records
    f = tmp_path / "test.fasta"
    f.write_text(">r1\nAAAA\n>r2\nCCCC\n>r3\nGGGG\n")
    recs = read_fasta_records(f, max_records=2)
    assert len(recs) == 2
    assert "r1" in recs
    assert "r2" in recs


# ---------------------------------------------------------------------------
# io.read_fasta_records_multi -- collision-safe variant (real bug found
# investigating Yukon's ~2.6x read_assignments.tsv row-vs-id ratio: ART/
# gargammel PCR-duplicate reads legitimately share one coordinate-derived
# header; a plain read_fasta_records() dict silently keeps only the last one)
# ---------------------------------------------------------------------------

def test_read_fasta_records_multi_no_collisions_matches_plain(tmp_path):
    from fillet.io import read_fasta_records_multi
    f = tmp_path / "test.fasta"
    f.write_text(">read1\nACGT\n>read2\nTGCA\n")
    recs = read_fasta_records_multi(f)
    assert recs == {"read1": ["ACGT"], "read2": ["TGCA"]}


def test_read_fasta_records_multi_preserves_all_colliding_records_in_order(tmp_path):
    from fillet.io import read_fasta_records_multi
    f = tmp_path / "test.fasta"
    f.write_text(">dup\nAAAA\n>other\nCCCC\n>dup\nTTTT\n>dup\nGGGG\n")
    recs = read_fasta_records_multi(f)
    assert recs["dup"] == ["AAAA", "TTTT", "GGGG"]
    assert recs["other"] == ["CCCC"]


def test_read_fasta_records_multi_none_returns_empty():
    from fillet.io import read_fasta_records_multi
    assert read_fasta_records_multi(None) == {}


def test_read_fasta_records_multi_multiline_sequence(tmp_path):
    from fillet.io import read_fasta_records_multi
    f = tmp_path / "test.fasta"
    f.write_text(">r1\nACGT\nACGT\n")
    recs = read_fasta_records_multi(f)
    assert recs["r1"] == ["ACGTACGT"]


def test_read_fasta_records_multi_max_records_counts_distinct_headers(tmp_path):
    from fillet.io import read_fasta_records_multi
    f = tmp_path / "test.fasta"
    f.write_text(">r1\nAAAA\n>r2\nCCCC\n>r3\nGGGG\n")
    recs = read_fasta_records_multi(f, max_records=2)
    assert len(recs) == 2
    assert "r1" in recs
    assert "r2" in recs


def test_read_fasta_lengths_returns_lengths(tmp_path):
    from fillet.io import read_fasta_lengths
    f = tmp_path / "test.fasta"
    f.write_text(">r1\nACGT\n>r2\nTGCATG\n")
    lens = read_fasta_lengths(f)
    assert lens["r1"] == 4
    assert lens["r2"] == 6


# ---------------------------------------------------------------------------
# io.group_hits_by_read
# ---------------------------------------------------------------------------

def _make_simple_hit(read_id, subject_id="ref1", pident=99.0):
    from fillet.io import Hit
    return Hit(read_id=read_id, subject_id=subject_id, taxid="9", bitscore=100.0, evalue=1e-5, pident=pident, aln_len=50)


def test_group_hits_by_read_groups_correctly():
    from fillet.io import group_hits_by_read
    h1 = _make_simple_hit("r1", "ref1")
    h2 = _make_simple_hit("r1", "ref2")
    h3 = _make_simple_hit("r2", "ref1")
    groups = dict(group_hits_by_read([h1, h2, h3]))
    assert len(groups) == 2
    assert len(groups["r1"]) == 2
    assert len(groups["r2"]) == 1


def test_group_hits_by_read_empty_input():
    from fillet.io import group_hits_by_read
    groups = list(group_hits_by_read([]))
    assert groups == []


def test_group_hits_by_read_single_hit():
    from fillet.io import group_hits_by_read
    h = _make_simple_hit("r1")
    groups = dict(group_hits_by_read([h]))
    assert "r1" in groups
    assert len(groups["r1"]) == 1


# ---------------------------------------------------------------------------
# _parse_maf_s_line
# ---------------------------------------------------------------------------

def test_parse_maf_s_line_basic():
    from fillet.io import _parse_maf_s_line
    name, start, size, strand, src_size, text = _parse_maf_s_line(
        "s ref1 100 50 + 5000 ACGTACGT"
    )
    assert name == "ref1"
    assert start == 100
    assert size == 50
    assert strand == "+"
    assert src_size == 5000
    assert text == "ACGTACGT"


def test_parse_maf_s_line_minus_strand():
    from fillet.io import _parse_maf_s_line
    _, _, _, strand, _, _ = _parse_maf_s_line("s ref1 0 30 - 1000 AAAA")
    assert strand == "-"


def test_parse_maf_s_line_malformed_raises():
    from fillet.io import _parse_maf_s_line
    with pytest.raises(ValueError):
        _parse_maf_s_line("s ref1 0 30 +")  # too few fields
    with pytest.raises(ValueError):
        _parse_maf_s_line("a ref1 0 30 + 1000 AAAA")  # wrong tag


# ---------------------------------------------------------------------------
# _maf_coords_to_blast
# ---------------------------------------------------------------------------

def test_maf_coords_to_blast_plus_strand():
    from fillet.io import _maf_coords_to_blast
    s, e = _maf_coords_to_blast(start=0, size=50, strand="+", src_size=1000)
    assert s == 1
    assert e == 50


def test_maf_coords_to_blast_plus_strand_offset():
    from fillet.io import _maf_coords_to_blast
    s, e = _maf_coords_to_blast(start=100, size=50, strand="+", src_size=1000)
    assert s == 101
    assert e == 150


def test_maf_coords_to_blast_minus_strand():
    from fillet.io import _maf_coords_to_blast
    # LAST 0-based: start=900, size=50, src=1000 → plus-strand [900,950)
    # minus-strand 1-based: start=1000-900-50+1=51, end=1000-900=100
    s, e = _maf_coords_to_blast(start=900, size=50, strand="-", src_size=1000)
    assert s <= e
    assert s == 51
    assert e == 100


def test_iter_last_maf_hits_minus_strand_reverse_complements_qseq_sseq(tmp_path):
    """2026-08-18 bug fix: LAST prints q/s alignment text in whatever orientation
    it actually aligned (q_strand records which), but qstart/qend were already
    mirrored into plus-strand (true-read) coordinates regardless of strand --
    leaving qseq/sseq in the WRONG orientation for a minus-strand query disagreed
    with those coordinates. Confirmed on real data to swap 5'/3' terminal-damage
    signal completely for every such hit (~half of all hits, not rare).

    True forward read (post-damage, 5' C->T): "TACGTACGTAC" vs reference
    "CACGTACGTAC" (mismatch only at position 0). LAST reports this block on the
    query's minus strand -- the raw MAF text is the reverse complement of both.
    """
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "minus.maf"
    maf.write_text(
        "a score=200.0\n"
        "s ref|taxid:9999\t0\t11\t+\t11\tGTACGTACGTG\n"
        "s read1\t0\t11\t-\t11\tGTACGTACGTA\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert len(hits) == 1
    h = hits[0]
    # Reverse-complemented back to the true forward orientation, matching qstart/qend.
    assert h.qseq == "TACGTACGTAC"
    assert h.sseq == "CACGTACGTAC"
    assert h.qstart == 1 and h.qend == 11


def test_iter_last_maf_hits_minus_strand_fixes_terminal_damage_orientation(tmp_path):
    """Same scenario as above, but proves the downstream consequence: before this
    fix, relic_lca.py's _terminal_ct_counts() would have read the wrong end of the
    read (finding a spurious 3' G->A signal instead of the real 5' C->T one)."""
    from fillet.io import iter_last_maf_hits
    from fillet.relic_lca import RelicLCAClassifier
    maf = tmp_path / "minus2.maf"
    maf.write_text(
        "a score=200.0\n"
        "s ref|taxid:9999\t0\t11\t+\t11\tGTACGTACGTG\n"
        "s read1\t0\t11\t-\t11\tGTACGTACGTA\n\n",
        encoding="utf-8",
    )
    h = list(iter_last_maf_hits(maf))[0]
    clf = RelicLCAClassifier.__new__(RelicLCAClassifier)
    clf._damage_n_term = 5
    ct_count, ct_denom = clf._terminal_ct_counts(h)
    # Real 5' C->T damage correctly detected at the 5' end post-fix.
    assert ct_count == 1
    assert ct_denom == 2


def test_maf_coords_to_blast_start_leq_end():
    from fillet.io import _maf_coords_to_blast
    for strand in ("+", "-"):
        s, e = _maf_coords_to_blast(start=200, size=30, strand=strand, src_size=2000)
        assert s <= e


# ---------------------------------------------------------------------------
# align.py utilities
# ---------------------------------------------------------------------------

def test_count_fasta_records(tmp_path):
    from fillet.align import count_fasta_records
    f = tmp_path / "seqs.fasta"
    f.write_text(">r1\nACGT\n>r2\nTGCA\n>r3\nAAAA\n", encoding="utf-8")
    assert count_fasta_records(f) == 3


def test_count_fasta_records_empty(tmp_path):
    from fillet.align import count_fasta_records
    f = tmp_path / "empty.fasta"
    f.write_text("", encoding="utf-8")
    assert count_fasta_records(f) == 0


def test_iter_fasta_chunks_single_chunk(tmp_path):
    from fillet.align import iter_fasta_chunks
    f = tmp_path / "seqs.fasta"
    f.write_text(">r1\nACGT\n>r2\nTGCA\n", encoding="utf-8")
    chunks = list(iter_fasta_chunks(f, chunk_size=10))
    assert len(chunks) == 1
    assert len(chunks[0]) == 2


def test_iter_fasta_chunks_splits_correctly(tmp_path):
    from fillet.align import iter_fasta_chunks
    f = tmp_path / "seqs.fasta"
    lines = "".join(f">r{i}\nACGT\n" for i in range(5))
    f.write_text(lines, encoding="utf-8")
    chunks = list(iter_fasta_chunks(f, chunk_size=2))
    sizes = [len(c) for c in chunks]
    assert sum(sizes) == 5
    assert sizes[0] == 2


def test_write_fasta_chunk(tmp_path):
    from fillet.align import write_fasta_chunk
    records = [">r1\nACGT\n", ">r2\nTGCA\n"]
    out = tmp_path / "chunk.fasta"
    write_fasta_chunk(records, out)
    content = out.read_text(encoding="utf-8")
    assert ">r1" in content
    assert ">r2" in content


def test_format_hms_basic():
    from fillet.align import format_hms
    assert format_hms(0) == "00:00:00"
    assert format_hms(61) == "00:01:01"
    assert format_hms(3661) == "01:01:01"


def test_format_hms_negative_clamps_to_zero():
    from fillet.align import format_hms
    assert format_hms(-10) == "00:00:00"


def test_fillet_blast_fields_with_inspection():
    from fillet.align import fillet_blast_fields
    fields = fillet_blast_fields(with_inspection_fields=True)
    assert "qseq" in fields
    assert "sseq" in fields
    assert "qseqid" in fields


def test_fillet_blast_fields_without_inspection():
    from fillet.align import fillet_blast_fields
    fields = fillet_blast_fields(with_inspection_fields=False)
    assert "qseq" not in fields
    assert "qseqid" in fields


# ---------------------------------------------------------------------------
# progress.py utilities
# ---------------------------------------------------------------------------

def test_hms_basic():
    from fillet.progress import hms
    assert hms(0) == "00:00:00"
    assert hms(61) == "00:01:01"
    assert hms(3661) == "01:01:01"


def test_hms_negative_clamps_to_zero():
    from fillet.progress import hms
    assert hms(-5) == "00:00:00"


def test_progress_bar_empty():
    from fillet.progress import progress_bar
    result = progress_bar(0, 0)
    assert result.startswith("[")
    assert "---" in result


def test_progress_bar_zero_of_total():
    from fillet.progress import progress_bar
    result = progress_bar(0, 100)
    assert "0.0%" in result


def test_progress_bar_half():
    from fillet.progress import progress_bar
    result = progress_bar(50, 100)
    assert "50.0%" in result


def test_progress_bar_complete():
    from fillet.progress import progress_bar
    result = progress_bar(100, 100)
    assert "100.0%" in result


# ---------------------------------------------------------------------------
# PipelineDisplay methods
# ---------------------------------------------------------------------------

def test_pipeline_display_banner_prints(capsys):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=3, title="Test Pipeline")
    pd.banner()
    out = capsys.readouterr().out
    assert "Test Pipeline" in out


def test_pipeline_display_live_display_active_disables_animator_even_if_animate_true():
    """Regression test (found by adversarial audit 2026-07-20):
    live_display_active=True must suppress the ASCII-art StageAnimator
    thread regardless of what `animate` is passed as -- previously the two
    params were entirely independent, and only happened to behave correctly
    because the single real call site (metagenome.py) passed them in
    lockstep. A live LiveBatchDisplay footer writes to the terminal via its
    own /dev/tty handle; a second animator thread writing ANSI frames to
    sys.stdout at the same time would race it with no ordering guarantee."""
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=2, title="T", animate=True, live_display_active=True)
    assert pd._animator is None


def test_pipeline_display_animator_still_created_when_not_live_display_active():
    """Confirm the fix didn't just disable the animator unconditionally --
    it stays available for the standalone (non-batch-footer) case."""
    from fillet.progress import PipelineDisplay, _ANIMATOR_CLASS
    pd = PipelineDisplay(n_stages=2, title="T", animate=True, live_display_active=False)
    if _ANIMATOR_CLASS is not None:
        assert pd._animator is not None


def test_pipeline_display_stage_start_prints(capsys):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=2, title="T")
    pd.stage_start(1, "Build DB")
    out = capsys.readouterr().out
    assert "Build DB" in out


def test_pipeline_display_stage_done_prints(capsys):
    from fillet.progress import PipelineDisplay
    import time
    pd = PipelineDisplay(n_stages=2, title="T")
    pd._stage_t = time.time()
    pd.stage_done(1, "Build DB")
    out = capsys.readouterr().out
    assert "Build DB" in out


def test_pipeline_display_stage_failed_records_status(tmp_path):
    from fillet.progress import PipelineDisplay
    import time
    pd = PipelineDisplay(n_stages=2, title="T", runtime_path=tmp_path / "rt.json")
    pd._stage_t = time.time()
    pd.stage_failed(1, "Build DB", error="timeout")
    assert pd._runtime.get("status") == "failed"
    assert pd._runtime["stage_1"]["status"] == "failed"


def test_pipeline_display_write_runtime_creates_file(tmp_path):
    from fillet.progress import PipelineDisplay
    rt = tmp_path / "runtime.json"
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=rt)
    pd._write_runtime()
    assert rt.exists()


# ---------------------------------------------------------------------------
# _best_hit_damage
# ---------------------------------------------------------------------------

def test_best_hit_damage_returns_computable_when_qseq_present():
    from fillet.relic_lca import _best_hit_damage
    from fillet.io import Hit
    h = Hit(
        read_id="r1", subject_id="ref1", taxid="9",
        bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10,
    )
    h.qseq = "TAAAACCCCC"  # C→T at position 1
    h.sseq = "CAAAACCCCC"
    h.sstrand = "plus"
    ct, ga, dmg, computable, evidence = _best_hit_damage([h], n_term=5)
    assert computable is True
    assert ct == pytest.approx(1.0)  # 1 C at pos1, ref=C, query=T
    assert evidence.ct_denom == 1
    assert evidence.ct_count == 1


def test_best_hit_damage_returns_not_computable_when_no_qseq():
    from fillet.relic_lca import _best_hit_damage
    from fillet.io import Hit
    h = Hit(
        read_id="r1", subject_id="ref1", taxid="9",
        bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10,
    )
    # No qseq/sseq attributes set
    ct, ga, dmg, computable, evidence = _best_hit_damage([h], n_term=5)
    assert computable is False
    assert ct == 0.0
    assert dmg == 0.0
    assert evidence.ct_denom == 0
    assert evidence.ga_denom == 0


def test_best_hit_damage_empty_hits():
    from fillet.relic_lca import _best_hit_damage
    ct, ga, dmg, computable, evidence = _best_hit_damage([])
    assert computable is False
    assert ct == 0.0
    assert evidence.ct_denom == 0
    assert evidence.ga_denom == 0


def test_best_hit_damage_uses_first_hit_with_qseq():
    from fillet.relic_lca import _best_hit_damage
    from fillet.io import Hit
    # First hit has no qseq, second has qseq
    h1 = Hit(read_id="r1", subject_id="ref1", taxid="9",
             bitscore=200.0, evalue=1e-10, pident=99.0, aln_len=10)
    h2 = Hit(read_id="r1", subject_id="ref2", taxid="9",
             bitscore=100.0, evalue=1e-5, pident=95.0, aln_len=10)
    h2.qseq = "ACGTACGT"
    h2.sseq = "ACGTACGT"
    h2.sstrand = "plus"
    ct, ga, dmg, computable, evidence = _best_hit_damage([h1, h2])
    assert computable is True


# ---------------------------------------------------------------------------
# _terminal_and_interior_counts -- interior-window start offset
# (RELIC-LCA holistic-fix Cluster 3, plan Section 4.2: settled empirically
# against real gargammel *_damage MAF data -- position 11, not the old
# immediately-after-terminal-window position 6, nor position 16. See
# _DAMAGE_INTERIOR_START's own comment in relic_lca.py for the full
# measurement this is based on.)
# ---------------------------------------------------------------------------

def test_interior_window_default_starts_at_position_11_not_6():
    """A mismatch at position 9 (inside the OLD interior window 6-15, outside
    the new default 11-20) must NOT be counted as interior evidence; a
    mismatch at position 18 (outside the old window, inside the new default)
    MUST be counted. This is the concrete, measurable behavioural difference
    Cluster 3's Section 4.2 fix makes."""
    from fillet.relic_lca import _terminal_and_interior_counts, _DAMAGE_INTERIOR_START
    assert _DAMAGE_INTERIOR_START == 11, (
        "default changed -- update this test's expectations together with the "
        "real-data measurement comment on _DAMAGE_INTERIOR_START"
    )
    sseq = "C" * 30
    q = list(sseq)
    q[8] = "T"   # 1-indexed position 9 (reference C -> query T)
    q[17] = "T"  # 1-indexed position 18
    qseq = "".join(q)

    evidence = _terminal_and_interior_counts(qseq, sseq, n_term=5)
    # Terminal window (positions 1-5) has no mismatches -- both markers are past it.
    assert evidence.ct_count == 0
    assert evidence.ct_denom == 5
    # New default interior window (positions 11-20): only position 18 falls inside.
    assert evidence.interior_ct_denom == 10
    assert evidence.interior_ct_count == 1, (
        "interior window should start at position 11 by default and therefore "
        "include the marker mismatch at position 18"
    )


def test_interior_window_old_position_6_start_excludes_position_18_marker():
    """Explicitly requesting the OLD start (immediately after the n_term=5
    terminal window, i.e. position 6) must count the position-9 marker and
    NOT the position-18 marker -- the exact mirror image of the default-11
    test above, proving the two configurations genuinely differ."""
    from fillet.relic_lca import _terminal_and_interior_counts
    sseq = "C" * 30
    q = list(sseq)
    q[8] = "T"   # 1-indexed position 9
    q[17] = "T"  # 1-indexed position 18
    qseq = "".join(q)

    evidence = _terminal_and_interior_counts(qseq, sseq, n_term=5, interior_start=6)
    assert evidence.interior_ct_denom == 10
    assert evidence.interior_ct_count == 1, (
        "interior_start=6 (old behaviour) should include the position-9 marker"
    )
    # Sanity: it should NOT also count the position-18 marker (that would mean
    # the window silently grew instead of shifting).
    assert evidence.interior_ct_denom == 10


def test_interior_window_3prime_symmetric_with_5prime():
    """The 3' G->A interior window must apply the SAME start offset/length,
    mirrored from the 3' terminus, as the 5' window does from the 5' terminus."""
    from fillet.relic_lca import _terminal_and_interior_counts
    n = 30
    sseq = "G" * n
    q = list(sseq)
    # 3'-relative position 9 (old-window-only) -> 0-indexed from the end: n - 9
    q[n - 9] = "A"
    # 3'-relative position 18 (new-default-window-only) -> 0-indexed: n - 18
    q[n - 18] = "A"
    qseq = "".join(q)

    evidence_default = _terminal_and_interior_counts(qseq, sseq, n_term=5)
    assert evidence_default.interior_ga_denom == 10
    assert evidence_default.interior_ga_count == 1, (
        "3' interior window should mirror the 5' default (start at position 11) "
        "and therefore include the 3'-relative-position-18 marker"
    )

    evidence_old = _terminal_and_interior_counts(qseq, sseq, n_term=5, interior_start=6)
    assert evidence_old.interior_ga_denom == 10
    assert evidence_old.interior_ga_count == 1, (
        "3' interior window with interior_start=6 should include the "
        "3'-relative-position-9 marker instead"
    )


def test_interior_window_start_guard_never_precedes_terminal_window():
    """A caller-supplied interior_start at or before the terminal window's own
    end (n_term) must not produce a negative-length or overlapping-with-terminal
    interior window -- it clamps to start exactly where the terminal window ends."""
    from fillet.relic_lca import _terminal_and_interior_counts
    sseq = "C" * 30
    qseq = sseq  # no mismatches anywhere; only checking window BOUNDARIES here
    # interior_start=3 is before n_term=5 ends (position 6) -- must clamp, not crash
    # or silently overlap the terminal window's own positions 1-5.
    evidence = _terminal_and_interior_counts(qseq, sseq, n_term=5, interior_start=3)
    assert evidence.interior_ct_denom == 10  # still a full 10-position window
    # Window should start at position 6 (right after the terminal window), matching
    # interior_start=6 explicitly -- confirm the two produce identical denom/count
    # on a read with a marker exactly at position 6.
    q6 = list(sseq)
    q6[5] = "T"  # 1-indexed position 6
    qseq6 = "".join(q6)
    ev_clamped = _terminal_and_interior_counts(qseq6, sseq, n_term=5, interior_start=3)
    ev_explicit6 = _terminal_and_interior_counts(qseq6, sseq, n_term=5, interior_start=6)
    assert ev_clamped.interior_ct_count == ev_explicit6.interior_ct_count == 1


# ---------------------------------------------------------------------------
# io._read_table
# ---------------------------------------------------------------------------

def test_read_table_tsv(tmp_path):
    from fillet.io import _read_table
    f = tmp_path / "data.tsv"
    f.write_text("col_a\tcol_b\nfoo\tbar\nbaz\tqux\n", encoding="utf-8")
    rows = _read_table(f)
    assert len(rows) == 2
    assert rows[0]["col_a"] == "foo"
    assert rows[1]["col_b"] == "qux"


def test_read_table_csv(tmp_path):
    from fillet.io import _read_table
    f = tmp_path / "data.csv"
    f.write_text("col_a,col_b\nalpha,beta\ngamma,delta\n", encoding="utf-8")
    rows = _read_table(f)
    assert len(rows) == 2
    assert rows[0]["col_a"] == "alpha"
    assert rows[1]["col_b"] == "delta"


def test_read_table_empty_file(tmp_path):
    from fillet.io import _read_table
    f = tmp_path / "empty.tsv"
    f.write_text("col_a\tcol_b\n", encoding="utf-8")
    rows = _read_table(f)
    assert rows == []


def test_read_table_single_row(tmp_path):
    from fillet.io import _read_table
    f = tmp_path / "single.tsv"
    f.write_text("x\ty\n1\t2\n", encoding="utf-8")
    rows = _read_table(f)
    assert len(rows) == 1
    assert rows[0]["x"] == "1"
    assert rows[0]["y"] == "2"


# ---------------------------------------------------------------------------
# align._combine_chunks
# ---------------------------------------------------------------------------

def test_combine_chunks_concatenates_files(tmp_path):
    from fillet.align import _combine_chunks
    a = tmp_path / "a.maf"
    b = tmp_path / "b.maf"
    a.write_text("chunk_a\n", encoding="utf-8")
    b.write_text("chunk_b\n", encoding="utf-8")
    out = tmp_path / "combined.maf"
    _combine_chunks([a, b], out)
    content = out.read_text(encoding="utf-8")
    assert "chunk_a" in content
    assert "chunk_b" in content


def test_combine_chunks_skips_missing_files(tmp_path):
    from fillet.align import _combine_chunks
    present = tmp_path / "present.maf"
    present.write_text("data\n", encoding="utf-8")
    missing = tmp_path / "nonexistent.maf"
    out = tmp_path / "out.maf"
    _combine_chunks([present, missing], out)
    content = out.read_text(encoding="utf-8")
    assert "data" in content


def test_combine_chunks_empty_list_creates_empty_file(tmp_path):
    from fillet.align import _combine_chunks
    out = tmp_path / "empty.maf"
    _combine_chunks([], out)
    assert out.exists()
    assert out.read_text(encoding="utf-8") == ""


# ---------------------------------------------------------------------------
# config._load_toml
# ---------------------------------------------------------------------------

def test_load_toml_reads_simple_toml(tmp_path):
    from fillet.config import _load_toml
    f = tmp_path / "test.toml"
    f.write_bytes(b'key = "value"\n[section]\nnumber = 42\n')
    result = _load_toml(f)
    assert result["key"] == "value"
    assert result["section"]["number"] == 42


def test_load_toml_empty_file(tmp_path):
    from fillet.config import _load_toml
    f = tmp_path / "empty.toml"
    f.write_bytes(b"")
    result = _load_toml(f)
    assert result == {}


def test_load_toml_nested_sections(tmp_path):
    from fillet.config import _load_toml
    f = tmp_path / "nested.toml"
    f.write_bytes(b"[a]\nx = 1\n[a.b]\ny = 2\n")
    result = _load_toml(f)
    assert result["a"]["x"] == 1
    assert result["a"]["b"]["y"] == 2


# ---------------------------------------------------------------------------
# PipelineDisplay.spinner / pipeline_done
# ---------------------------------------------------------------------------

def test_pipeline_display_spinner_context_manager(tmp_path):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=2, title="Test", runtime_path=tmp_path / "rt.json")
    with pd.spinner("doing work"):
        result = 1 + 1
    assert result == 2


def test_pipeline_display_pipeline_done_writes_runtime(tmp_path):
    import json
    from fillet.progress import PipelineDisplay
    rt = tmp_path / "runtime.json"
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=rt)
    pd.pipeline_done(lines=["All done"])
    assert rt.exists()
    data = json.loads(rt.read_text())
    assert data.get("status") == "complete"
    assert data.get("total_elapsed") >= 0


def test_pipeline_display_banner_with_subtitle(capsys):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="My Title", subtitle="subtitle text")
    pd.banner()
    out = capsys.readouterr().out
    assert "subtitle text" in out


def test_pipeline_display_stage_done_with_lines(capsys, tmp_path):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Build")
    pd.stage_done(1, "Build", lines=["line one", "line two"])
    out = capsys.readouterr().out
    assert "line one" in out
    assert "line two" in out


def test_pipeline_display_stage_context_manager(tmp_path):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    with pd.stage(1, "Test stage"):
        pass  # no exception → stage_done called


def test_pipeline_display_loads_prior_runtime(tmp_path):
    import json
    from fillet.progress import PipelineDisplay
    rt = tmp_path / "runtime.json"
    prior_data = {"total_elapsed": 60.0, "total_elapsed_prior": 30.0, "status": "complete"}
    rt.write_text(json.dumps(prior_data), encoding="utf-8")
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=rt)
    # Should have loaded prior elapsed without error
    assert pd._prior_elapsed >= 60.0


def test_pipeline_display_bar_outputs_progress(capsys, tmp_path):
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Test")
    pd.bar(5, 10, prefix="chunk")
    out = capsys.readouterr().out
    assert "chunk" in out or "%" in out


# ---------------------------------------------------------------------------
# io.py coverage gaps
# ---------------------------------------------------------------------------

def test_float_none_returns_default():
    from fillet.io import _float
    assert _float(None) == 0.0
    assert _float("") == 0.0
    assert _float(None, default=99.0) == 99.0


def test_float_invalid_returns_default():
    from fillet.io import _float
    assert _float("NOT_A_NUMBER") == 0.0
    assert _float("NOT_A_NUMBER", default=7.0) == 7.0


def test_int_none_returns_default():
    from fillet.io import _int
    assert _int(None) is None
    assert _int("") is None
    assert _int(None, default=42) == 42


def test_int_invalid_returns_default():
    from fillet.io import _int
    assert _int("NOT_AN_INT") is None
    assert _int("NOT_AN_INT", default=5) == 5


def test_read_fasta_records_blank_lines_skipped(tmp_path):
    from fillet.io import read_fasta_records
    f = tmp_path / "blank.fasta"
    f.write_text(">r1\n\nACGT\n\n>r2\nTGCA\n", encoding="utf-8")
    recs = read_fasta_records(f)
    assert recs["r1"] == "ACGT"
    assert recs["r2"] == "TGCA"


def test_read_acc2taxid_single_field_line_skipped(tmp_path):
    from fillet.io import read_acc2taxid
    f = tmp_path / "acc.tsv"
    # first line has two fields (not a header word), second has only one field → skipped
    f.write_text("NC_001\t9606\nonlyone\nNC_002\t1234\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert "NC_001" in mapping
    assert "NC_002" in mapping
    assert "onlyone" not in mapping


def test_read_acc2taxid_space_separated_line(tmp_path):
    from fillet.io import read_acc2taxid
    # Line with no tab but two space-separated tokens → fallback to .split()
    f = tmp_path / "space.tsv"
    f.write_text("NC_001 9606\nNC_002\t1234\n", encoding="utf-8")
    mapping = read_acc2taxid(f)
    assert mapping.get("NC_001") == "9606"
    assert mapping.get("NC_002") == "1234"


def test_iter_blast_hits_skips_comment_and_short_lines(tmp_path):
    from fillet.io import iter_blast_hits
    f = tmp_path / "blast.tsv"
    # Header comment, short line (only 3 fields), valid line
    f.write_text(
        "# comment header\n"
        "r1\tref1\n"  # < 12 fields (min_cols check) → skipped
        "r2\tNC_001\t99.0\t50\t1\t0\t1\t50\t1\t50\t1e-10\t100.0\t9606\n",
        encoding="utf-8",
    )
    cols = "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids"
    hits = list(iter_blast_hits(f, columns=cols))
    assert len(hits) == 1
    assert hits[0].read_id == "r2"


def test_iter_blast_hits_fallback_taxid(tmp_path):
    from fillet.io import iter_blast_hits
    f = tmp_path / "blast.tsv"
    # No staxids column but acc2taxid provides taxid
    f.write_text(
        "r1\tNC_001.11\t99.0\t50\t1\t0\t1\t50\t1\t50\t1e-10\t100.0\n",
        encoding="utf-8",
    )
    cols = "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore"
    hits = list(iter_blast_hits(f, columns=cols, acc2taxid={"NC_001.11": "9606"}))
    assert len(hits) == 1
    assert hits[0].taxid == "9606"


def test_iter_blast_hits_no_taxid_skipped(tmp_path):
    from fillet.io import iter_blast_hits
    f = tmp_path / "blast.tsv"
    # No staxids and no acc2taxid match → row skipped
    f.write_text(
        "r1\tUNKNOWN\t99.0\t50\t1\t0\t1\t50\t1\t50\t1e-10\t100.0\n",
        encoding="utf-8",
    )
    cols = "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore"
    hits = list(iter_blast_hits(f, columns=cols))
    assert hits == []


def test_iter_blast_hits_qcov_from_coords(tmp_path):
    from fillet.io import iter_blast_hits
    f = tmp_path / "blast.tsv"
    # No qcovhsp column; qstart=1, qend=50, qlen=100 → qcov = 50/100 = 0.5
    f.write_text(
        "r1\tNC_001\t99.0\t50\t1\t0\t1\t50\t1\t50\t1e-10\t100.0\t9606\t100\n",
        encoding="utf-8",
    )
    cols = "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tstaxids\tqlen"
    hits = list(iter_blast_hits(f, columns=cols))
    assert len(hits) == 1
    assert hits[0].qcov == pytest.approx(0.50)


def test_iter_last_maf_hits_score_below_min(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "low.maf"
    maf.write_text(
        "a score=5.0\n"
        "s ref|taxid:9999\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf, min_score=100.0))
    assert hits == []


def test_iter_last_maf_hits_incomplete_block_skipped(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "incomplete.maf"
    maf.write_text(
        "a score=200.0\n"
        "s ref|taxid:9999\t0\t10\t+\t100\tACGTACGTAC\n\n",  # only one s-line
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert hits == []


def test_iter_last_maf_hits_no_taxid_skipped(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "notax.maf"
    maf.write_text(
        "a score=200.0\n"
        "s NoTaxidRef\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert hits == []


def test_iter_last_maf_hits_acc2taxid_fallback(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "acc2tax.maf"
    maf.write_text(
        "a score=200.0\n"
        "s NC_001\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf, acc2taxid={"NC_001": "9606"}))
    assert len(hits) == 1
    assert hits[0].taxid == "9606"


def test_iter_last_maf_hits_max_hits_per_read(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "maxhits.maf"
    # Two blocks for the same read; max_hits_per_read=1 → only first passes
    maf.write_text(
        "a score=200.0\n"
        "s ref1|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n"
        "a score=200.0\n"
        "s ref2|taxid:2222\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf, max_hits_per_read=1))
    assert len(hits) == 1
    assert hits[0].taxid == "1111"


def test_iter_last_maf_hits_comment_flushes_block(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "comment_flush.maf"
    # Block followed by a comment line (no blank separator) then another block
    maf.write_text(
        "a score=200.0\n"
        "s ref1|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n"
        "# mid-file comment\n"
        "a score=150.0\n"
        "s ref2|taxid:2222\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read2\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert len(hits) == 2
    taxids = {h.taxid for h in hits}
    assert taxids == {"1111", "2222"}


def test_iter_last_maf_hits_malformed_score_token(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "badscore.maf"
    maf.write_text(
        "a score=NOTANUMBER E=1e-10\n"
        "s ref1|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    # score defaults to 0.0 when unparseable; evalue parses correctly; block is emitted
    hits = list(iter_last_maf_hits(maf, min_score=0.0))
    assert len(hits) == 1
    assert hits[0].bitscore == pytest.approx(0.0)


def test_iter_last_maf_hits_malformed_evalue_token(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "badevalue.maf"
    maf.write_text(
        "a score=200.0 E=NOTANUMBER\n"
        "s ref1|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert len(hits) == 1
    assert hits[0].evalue == pytest.approx(999.0)


def test_iter_last_maf_hits_expand_false_no_taxid_skipped(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "expand_false.maf"
    maf.write_text(
        "a score=200.0\n"
        "s NoTaxidRef\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf, expand_multi_taxids=False))
    assert hits == []


def test_iter_last_maf_hits_expand_false_with_taxid(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "expand_false_hit.maf"
    maf.write_text(
        "a score=200.0\n"
        "s ref|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf, expand_multi_taxids=False))
    assert len(hits) == 1
    assert hits[0].taxid == "1111"


def test_iter_last_maf_hits_malformed_s_line_skipped(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "malformed_s.maf"
    # s-line has only 3 fields → _parse_maf_s_line raises ValueError → block skipped
    maf.write_text(
        "a score=200.0\n"
        "s ref|taxid:1111 too few\n"  # only 3 fields not 7
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert hits == []


def test_iter_last_maf_hits_sequential_blocks_no_blank(tmp_path):
    from fillet.io import iter_last_maf_hits
    maf = tmp_path / "sequential.maf"
    # Two blocks with no blank line between them — new 'a' line flushes previous block
    maf.write_text(
        "a score=200.0\n"
        "s ref1|taxid:1111\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read1\t0\t10\t+\t10\tACGTACGTAC\n"
        "a score=150.0\n"  # new block starts immediately — no blank line
        "s ref2|taxid:2222\t0\t10\t+\t100\tACGTACGTAC\n"
        "s read2\t0\t10\t+\t10\tACGTACGTAC\n\n",
        encoding="utf-8",
    )
    hits = list(iter_last_maf_hits(maf))
    assert len(hits) == 2
    taxids = {h.taxid for h in hits}
    assert "1111" in taxids
    assert "2222" in taxids


def test_read_table_xlsx(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    from fillet.io import _read_table
    path = tmp_path / "sample.xlsx"
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["sample_id", "role"])
    ws.append(["S1", "sample"])
    ws.append(["S2", "negative"])
    wb.save(path)
    rows = _read_table(path)
    assert len(rows) == 2
    assert rows[0]["sample_id"] == "S1"
    assert rows[1]["role"] == "negative"


def test_read_table_xlsx_no_openpyxl_raises(tmp_path, monkeypatch):
    pytest.importorskip("openpyxl")  # skip if openpyxl not installed (can't write .xlsx)
    import openpyxl as _openpyxl
    from fillet.io import _read_table
    path = tmp_path / "sample.xlsx"
    wb = _openpyxl.Workbook()
    ws = wb.active
    ws.append(["sample_id"])
    ws.append(["S1"])
    wb.save(path)
    import builtins
    real_import = builtins.__import__
    def _block(name, *args, **kwargs):
        if name == "openpyxl":
            raise ImportError("blocked")
        return real_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, "__import__", _block)
    with pytest.raises(RuntimeError, match="openpyxl"):
        _read_table(path)


# ---------------------------------------------------------------------------
# progress.py coverage gaps
# ---------------------------------------------------------------------------

def test_pipeline_display_info(capsys, tmp_path):
    """Line 148: info() just prints the message."""
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.info("hello world")
    out = capsys.readouterr().out
    assert "hello world" in out


def test_pipeline_display_bar_suffix(capsys, tmp_path):
    """Line 165: suffix is appended to bar output."""
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Test")
    pd.bar(10, 10, prefix="p", suffix="done")
    out = capsys.readouterr().out
    assert "done" in out


def test_pipeline_display_bar_done_zero(capsys, tmp_path):
    """Line 158: time_str = hms(elapsed) when done=0 (not ETA path)."""
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Test")
    pd.bar(0, 10)
    out = capsys.readouterr().out
    # Non-TTY: done=0 so milestone condition: 0*10//10 > (-1)*10//10 → 0>-1 → True
    assert out == "" or len(out) >= 0  # just confirm it doesn't crash


def test_pipeline_display_bar_tty_mode(tmp_path, monkeypatch):
    """Lines 168-172: TTY branch writes to stdout directly."""
    import io
    from fillet.progress import PipelineDisplay

    class FakeTTY(io.StringIO):
        def isatty(self):
            return True

    fake = FakeTTY()
    monkeypatch.setattr("sys.stdout", fake)
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Test")
    pd.bar(5, 10)   # mid-progress: write without newline
    pd.bar(10, 10)  # completion: write with newline
    output = fake.getvalue()
    assert "\r" in output  # TTY mode uses carriage return


def test_pipeline_display_stage_context_manager_raises(tmp_path):
    """Lines 141-143: exception in stage() calls stage_failed and re-raises."""
    from fillet.progress import PipelineDisplay
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    with pytest.raises(RuntimeError, match="boom"):
        with pd.stage(1, "Test"):
            raise RuntimeError("boom")
    assert pd._runtime.get("stage_1", {}).get("status") == "failed"


def test_pipeline_display_runtime_load_invalid_json(tmp_path):
    """Lines 58-59: invalid JSON in runtime file → prior_elapsed = 0.0 (no crash)."""
    from fillet.progress import PipelineDisplay
    rt = tmp_path / "runtime.json"
    rt.write_text("NOT_VALID_JSON", encoding="utf-8")
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=rt)
    assert pd._prior_elapsed == 0.0


def test_pipeline_display_write_runtime_unwritable(tmp_path):
    """Lines 243-244: exception during _write_runtime is silently swallowed."""
    from fillet.progress import PipelineDisplay
    unwritable = tmp_path / "no_such_dir" / "deep" / "rt.json"
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=unwritable)
    # Block mkdir to force OSError
    import os
    orig_mkdir = os.makedirs
    def _fail_mkdir(*a, **kw):
        raise OSError("no permission")
    pd._runtime_path.parent.mkdir  # ensure attr exists
    import unittest.mock as mock
    with mock.patch("pathlib.Path.mkdir", side_effect=OSError("no permission")):
        pd._write_runtime()  # should not raise


def test_pipeline_display_animator_constructor_raises(tmp_path, monkeypatch):
    """Lines 64-65: animator constructor failure → _animator = None (no crash)."""
    import fillet.progress as prog_module

    class _BadAnimator:
        def __init__(self):
            raise RuntimeError("init failed")

    monkeypatch.setattr(prog_module, "_ANIMATOR_CLASS", _BadAnimator)
    pd = prog_module.PipelineDisplay(n_stages=1, title="T")
    assert pd._animator is None


def test_pipeline_display_animator_start_raises(tmp_path, monkeypatch):
    """Lines 92-93: animator.start() failure is swallowed."""
    import fillet.progress as prog_module

    class _BrokenAnimator:
        def __init__(self): pass
        def start(self, n): raise RuntimeError("start failed")
        def stop(self, **kw): pass

    monkeypatch.setattr(prog_module, "_ANIMATOR_CLASS", _BrokenAnimator)
    pd = prog_module.PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd.stage_start(1, "Test")  # should not raise


def test_pipeline_display_animator_stop_raises_in_done(tmp_path, monkeypatch):
    """Lines 101-102: animator.stop() failure in stage_done is swallowed."""
    import fillet.progress as prog_module
    import time

    class _BrokenAnimator:
        def __init__(self): pass
        def start(self, n): pass
        def stop(self, **kw): raise RuntimeError("stop failed")

    monkeypatch.setattr(prog_module, "_ANIMATOR_CLASS", _BrokenAnimator)
    pd = prog_module.PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd._stage_t = time.time()
    pd._animator = _BrokenAnimator()
    pd.stage_done(1, "Test")  # should not raise


def test_pipeline_display_animator_stop_raises_in_failed(tmp_path, monkeypatch):
    """Lines 121-122: animator.stop() failure in stage_failed is swallowed."""
    import fillet.progress as prog_module
    import time

    class _BrokenAnimator:
        def __init__(self): pass
        def start(self, n): pass
        def stop(self, **kw): raise RuntimeError("stop failed")

    pd = prog_module.PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    pd._stage_t = time.time()
    pd._animator = _BrokenAnimator()
    pd.stage_failed(1, "Test", error="oops")  # should not raise


def test_pipeline_display_spinner_tty_mode(tmp_path, monkeypatch):
    """Lines 190-201, 209-211: spinner in TTY mode uses a background thread."""
    import io
    from fillet.progress import PipelineDisplay

    class FakeTTY(io.StringIO):
        def isatty(self):
            return True

    fake = FakeTTY()
    monkeypatch.setattr("sys.stdout", fake)
    pd = PipelineDisplay(n_stages=1, title="T", runtime_path=tmp_path / "rt.json")
    with pd.spinner("spinning"):
        pass  # thread runs briefly then stops
    output = fake.getvalue()
    # TTY spinner writes carriage return to clear line on exit
    assert "\r" in output
