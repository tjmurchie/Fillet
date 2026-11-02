"""Tests for organelle_locus.py -- the coordinate-based (not gene-name-based)
organelle coverage-deficit metric. See the module docstring and project
memory [[project_refking_mito_locus_naming_gap]] for the motivating
Dasycercus cristicauda (FP) vs. Vombatus ursinus (TP) case this was built
from and validated against."""

import pytest

from fillet.organelle_locus import (
    OrganelleCoverageStats,
    compute_organelle_coverage_stats,
    expected_occupied_bins,
    expected_max_bin_depth,
    organelle_gap_weight,
    organelle_locus_weight,
    eco_implausibility_weight,
)


class _FakeOrganelleIndex:
    """Minimal stand-in for io.OrganelleRefIndex, avoids a real sidecar file."""

    def __init__(self, organelle_accessions, lengths=None):
        self._organelle = set(organelle_accessions)
        self._lengths = lengths or {}

    def is_organelle(self, accession):
        return accession in self._organelle

    def reference_length(self, accession):
        return self._lengths.get(accession, 0)


class TestExpectedOccupiedBins:
    def test_zero_reads_or_bins(self):
        assert expected_occupied_bins(0, 100) == 0.0
        assert expected_occupied_bins(100, 0) == 0.0

    def test_many_reads_saturates_near_all_bins(self):
        # Far more reads than bins -- essentially every bin should be hit.
        result = expected_occupied_bins(100_000, 340)
        assert result == pytest.approx(340.0, abs=0.5)

    def test_few_reads_relative_to_bins_gives_partial_coverage(self):
        # Standard occupancy-problem sanity check: n_reads == n_bins gives
        # roughly 63% expected coverage (1 - 1/e).
        result = expected_occupied_bins(342, 342)
        assert 0.60 < result / 342 < 0.66

    def test_large_ratio_avoids_float_precision_issues(self):
        # x = n_reads/n_bins > 50 -- exp(-x) underflow guard path.
        assert expected_occupied_bins(1_000_000, 100) == 100.0


class TestExpectedMaxBinDepth:
    def test_zero_reads_or_bins(self):
        assert expected_max_bin_depth(0, 100) == 0.0
        assert expected_max_bin_depth(100, 0) == 0.0

    def test_single_bin_all_reads_land_there(self):
        assert expected_max_bin_depth(50, 1) == 50.0

    def test_result_exceeds_mean_per_bin_load(self):
        # The expected MAXIMUM of many bins must be strictly greater than the
        # mean per-bin load (lambda) whenever there is more than one bin --
        # otherwise this isn't measuring a peak at all.
        lam = 1000 / 340
        result = expected_max_bin_depth(1000, 340)
        assert result > lam

    def test_more_bins_gives_higher_expected_peak_at_fixed_lambda(self):
        # Holding lambda (reads/bin) fixed but scaling up both reads and bins
        # together increases the expected peak (more independent draws, more
        # chance of an extreme one) -- a basic sanity check on the ln(n_bins)
        # term's direction.
        small = expected_max_bin_depth(100, 100)   # lambda=1, 100 bins
        large = expected_max_bin_depth(1000, 1000)  # lambda=1, 1000 bins
        assert large > small


class TestComputeOrganelleCoverageStats:
    def test_none_index_returns_safe_noop(self):
        coverage = {"NC_000001.1": [(100, 150, 1000)]}
        stats = compute_organelle_coverage_stats(coverage, None)
        assert stats.organelle_reads == 0
        assert stats.total_reads == 1
        assert stats.coverage_ratio == 1.0
        assert stats.organelle_read_fraction == 0.0

    def test_non_organelle_accession_ignored(self):
        idx = _FakeOrganelleIndex(organelle_accessions=set())
        coverage = {"XM_12345.1": [(100, 150, 5000)] * 5}
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.organelle_reads == 0
        assert stats.total_reads == 5

    def test_missing_reference_length_skips_ratio_contribution(self):
        """An organelle accession with no known length can't have an
        occupancy expectation computed -- still counted in organelle_reads,
        but doesn't corrupt coverage_ratio with a guess."""
        idx = _FakeOrganelleIndex(organelle_accessions={"ACC1"}, lengths={"ACC1": 0})
        coverage = {"ACC1": [(100, 150, None), (200, 250, None)]}
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.organelle_reads == 2
        assert stats.coverage_ratio == 1.0  # no accession contributed -- stays at default

    def test_dasycercus_like_case_low_coverage_ratio(self):
        """Real motivating case (Australia Phase 11): ~1200 reads on one
        17085bp mitogenome, concentrated in a couple of narrow hotspots ->
        far fewer distinct occupied 50bp bins than 1200 random reads would
        produce on a 342-bin reference (expected ~332) -- should score a low
        coverage_ratio, unlike naive cluster-counting which scored this HIGH."""
        idx = _FakeOrganelleIndex(organelle_accessions={"NC_057634.1"}, lengths={"NC_057634.1": 17085})
        # Two dense hotspots (each spanning a handful of consecutive 50bp bins)
        # totalling ~63 distinct occupied bins out of 342 possible -- mirrors
        # the real n_covered_windows=63 observed for this exact case.
        reads = []
        for base in (2400, 12300):
            for i in range(600):
                start = base + (i % 30) * 50  # cycles through 30 distinct bins per hotspot
                reads.append((start, start + 40, 17085))
        coverage = {"NC_057634.1": reads}
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.organelle_reads == 1200
        assert stats.coverage_ratio < 0.3  # far below what 1200 random reads would achieve

    def test_vombatus_like_case_high_coverage_ratio(self):
        """Real motivating case: a true positive with abundant reads spread
        genuinely across nearly the whole reference -- expect a high (near 1.0)
        coverage_ratio, the opposite of the Dasycercus-like case above."""
        idx = _FakeOrganelleIndex(organelle_accessions={"NC_003322.1"}, lengths={"NC_003322.1": 16996})
        n_bins = -(-16996 // 50)
        # One read landing in every single bin -- genuinely broad coverage.
        reads = [(b * 50, b * 50 + 40, 16996) for b in range(n_bins)]
        coverage = {"NC_003322.1": reads}
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.coverage_ratio > 0.9

    def test_suffixed_subject_id_still_matches_bare_keyed_index(self):
        """Regression test for a real bug caught by adversarial review
        (2026-07-27): relic_lca.py's coverage dict is keyed by the hit's RAW
        subject_id, which carries the ">accession|taxid:NNN" header suffix
        (e.g. "NC_057634.1|taxid:9315") -- but OrganelleRefIndex (like
        BarcodeIndex) is keyed by the bare accession. Before the fix, this
        mismatch made every real lookup miss silently, so the metric never
        engaged on any actual production run despite the validation harness
        (which stripped the suffix itself) showing it working. Must strip the
        suffix before calling is_organelle()/reference_length()."""
        idx = _FakeOrganelleIndex(organelle_accessions={"NC_057634.1"}, lengths={"NC_057634.1": 17085})
        reads = []
        for base in (2400, 12300):
            for i in range(600):
                start = base + (i % 30) * 50
                reads.append((start, start + 40, 17085))
        coverage = {"NC_057634.1|taxid:9315": reads}  # raw, suffixed subject_id
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.organelle_reads == 1200  # would be 0 if the suffix wasn't stripped
        assert stats.coverage_ratio < 0.3

    def test_multi_accession_weighted_by_read_count(self):
        """Two organelle accessions for the same taxon -- the taxon-level
        ratio should be a read-count-weighted average, not a plain mean (so a
        thin, low-read second accession doesn't distort a dominant one)."""
        idx = _FakeOrganelleIndex(
            organelle_accessions={"DOMINANT", "TINY"},
            lengths={"DOMINANT": 17000, "TINY": 17000},
        )
        n_bins = -(-17000 // 50)
        dominant_reads = [(b * 50, b * 50 + 40, 17000) for b in range(n_bins)]  # full, high ratio
        tiny_reads = [(1000, 1040, 17000), (1005, 1045, 17000), (1010, 1050, 17000)]  # 3 reads, 1 bin, low ratio
        coverage = {"DOMINANT": dominant_reads, "TINY": tiny_reads}
        stats = compute_organelle_coverage_stats(coverage, idx)
        # Dominant accession has vastly more reads -- weighted average should
        # stay close to its high ratio, not be dragged down to the mean of (high, low).
        assert stats.coverage_ratio > 0.9


class TestOrganelleLocusWeight:
    def test_no_organelle_reads_returns_full_trust(self):
        stats = OrganelleCoverageStats(organelle_reads=0, total_reads=100, coverage_ratio=0.1)
        assert organelle_locus_weight(stats) == 1.0

    def test_high_ratio_gives_high_weight(self):
        stats = OrganelleCoverageStats(organelle_reads=100, total_reads=100, coverage_ratio=0.99)
        assert organelle_locus_weight(stats) == pytest.approx(0.99, abs=1e-6)

    def test_low_ratio_floored_not_zeroed(self):
        stats = OrganelleCoverageStats(organelle_reads=100, total_reads=100, coverage_ratio=0.0)
        assert organelle_locus_weight(stats) == 0.05  # DEFAULT_WEIGHT_FLOOR, not literal 0

    def test_weight_never_exceeds_one(self):
        stats = OrganelleCoverageStats(organelle_reads=100, total_reads=100, coverage_ratio=5.0)
        assert organelle_locus_weight(stats) == 1.0


class TestMinAccessionRatio:
    def test_no_accessions_falls_back_to_coverage_ratio(self):
        stats = OrganelleCoverageStats(organelle_reads=0, total_reads=100, coverage_ratio=1.0)
        assert stats.min_accession_ratio == 1.0

    def test_surfaces_worst_accession_not_weighted_average(self):
        """A dominant well-covered accession plus a thin patchy one -- the
        weighted-average coverage_ratio stays high (see
        test_multi_accession_weighted_by_read_count), but min_accession_ratio
        should surface the thin one's low ratio instead of hiding it
        (adversarial-review finding M4)."""
        idx = _FakeOrganelleIndex(
            organelle_accessions={"DOMINANT", "TINY"},
            lengths={"DOMINANT": 17000, "TINY": 17000},
        )
        n_bins = -(-17000 // 50)
        dominant_reads = [(b * 50, b * 50 + 40, 17000) for b in range(n_bins)]
        tiny_reads = [(1000, 1040, 17000), (1005, 1045, 17000), (1010, 1050, 17000)]
        coverage = {"DOMINANT": dominant_reads, "TINY": tiny_reads}
        stats = compute_organelle_coverage_stats(coverage, idx)
        assert stats.coverage_ratio > 0.9  # weighted average hides the thin accession
        assert stats.min_accession_ratio < 0.5  # min_accession_ratio does not


class TestOrganelleGapWeight:
    """The multi-signal-gated redesign (rank + reference count + barcode
    recognition + coverage ratio must ALL agree) -- see the empirical
    justification in organelle_locus.py's module comment above
    organelle_gap_weight, and project memory
    [[project_refking_mito_locus_naming_gap]] for the full cross-region
    ground-truth validation these thresholds were chosen from."""

    def test_no_organelle_reads_returns_untouched(self):
        stats = OrganelleCoverageStats(organelle_reads=0, total_reads=100, coverage_ratio=0.1)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=2, barcode_fraction=0.1)
        assert weight == 1.0
        assert flagged is False

    def test_all_signals_agree_triggers_gate(self):
        """The real Dasycercus cristicauda signature: species rank, thin
        reference support, low barcode recognition, low coverage ratio."""
        stats = OrganelleCoverageStats(organelle_reads=1200, total_reads=1200, coverage_ratio=0.19)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=3, barcode_fraction=0.44)
        assert flagged is True
        assert weight == pytest.approx(0.19, abs=1e-6)

    def test_ancestor_rank_exempt_even_with_low_ratio(self):
        """The real Yukon counter-example: Sciuridae (family rank) is a
        genuine ground-truth-derived call with coverage_ratio=0.189 --
        statistically identical to Dasycercus's 0.182 FP score. Rank
        restriction must protect it."""
        stats = OrganelleCoverageStats(organelle_reads=698, total_reads=698, coverage_ratio=0.189)
        weight, flagged = organelle_gap_weight(stats, rank="family", unique_references=29, barcode_fraction=0.015)
        assert flagged is False
        assert weight == 1.0

    def test_well_referenced_species_exempt_despite_low_ratio(self):
        """The real Patagonia counter-example: Panthera onca (real ground
        truth jaguar), species rank, ratio=0.438, but backed by 10 distinct
        reference accessions -- too well-referenced to be a thin-reference
        naming-gap case. Must not be flagged."""
        stats = OrganelleCoverageStats(organelle_reads=1356, total_reads=1356, coverage_ratio=0.438)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=10, barcode_fraction=0.006)
        assert flagged is False
        assert weight == 1.0

    def test_high_barcode_recognition_exempt_despite_low_ratio(self):
        """The real Patagonia counter-example: Nothofagus antarctica (real
        ground truth), species rank, only 1 reference, ratio=0.438 -- but
        barcode_fraction=1.0 means the existing barcode system already
        recognizes and downweights it elsewhere. Must not be double-flagged."""
        stats = OrganelleCoverageStats(organelle_reads=847, total_reads=847, coverage_ratio=0.438)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=1, barcode_fraction=1.0)
        assert flagged is False
        assert weight == 1.0

    def test_low_gap_weight_still_floored_not_zeroed(self):
        stats = OrganelleCoverageStats(organelle_reads=100, total_reads=100, coverage_ratio=0.0)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=1, barcode_fraction=0.0)
        assert flagged is True
        assert weight == 0.05

    def test_eco_support_exempts_even_when_all_other_gates_would_fire(self):
        """The real Yukon counter-example that motivated this 5th signal:
        Bison priscus (species, 1 reference, low barcode_fraction, low
        coverage_ratio -- would trip all 4 original gates) is real ground
        truth confirmed present in this sample's region/period via GBIF/
        palaeo data. eco_support=True must override everything else."""
        stats = OrganelleCoverageStats(organelle_reads=100, total_reads=100, coverage_ratio=0.19)
        weight, flagged = organelle_gap_weight(
            stats, rank="species", unique_references=1, barcode_fraction=0.1, eco_support=True,
        )
        assert flagged is False
        assert weight == 1.0

    def test_eco_support_false_does_not_change_existing_behavior(self):
        """eco_support defaults to False (no regional-taxa data supplied) --
        must reproduce the exact pre-existing 4-signal behavior for every
        caller that doesn't pass it."""
        stats = OrganelleCoverageStats(organelle_reads=1200, total_reads=1200, coverage_ratio=0.19)
        weight, flagged = organelle_gap_weight(stats, rank="species", unique_references=3, barcode_fraction=0.44)
        weight_explicit, flagged_explicit = organelle_gap_weight(
            stats, rank="species", unique_references=3, barcode_fraction=0.44, eco_support=False,
        )
        assert (weight, flagged) == (weight_explicit, flagged_explicit)
        assert flagged is True  # the real Dasycercus signature still fires


class TestEcoImplausibilityWeight:
    """Direct ecological-implausibility downweight, independent of reference
    thinness/coverage -- see eco_implausibility_weight's docstring for the
    real Bos gaurus (implausible FP, absorbing Bison priscus reads in Yukon
    aDNA data via a real hybridization/introgression history) vs. Bison
    priscus (real Pleistocene Beringian fauna) motivating case, confirmed
    live 2026-07-30."""

    def test_bos_gaurus_real_signature_fires(self):
        """Bos gaurus in real Yukon production data: species rank,
        eco_support=False, kingdom (animals) IS eco-checked -- must fire."""
        weight, flagged = eco_implausibility_weight(rank="species", eco_support=False, eco_checked=True)
        assert flagged is True
        assert weight == pytest.approx(0.5)

    def test_bison_priscus_real_signature_exempt(self):
        """Bison priscus in real Yukon production data: eco_support=True
        (confirmed present) -- must be fully exempt regardless of anything
        else, same override precedence as organelle_gap_weight."""
        weight, flagged = eco_implausibility_weight(rank="species", eco_support=True, eco_checked=True)
        assert flagged is False
        assert weight == 1.0

    def test_unchecked_kingdom_never_fires_even_when_eco_support_false(self):
        """eco_support=False for a taxon in a kingdom plausibility.py never
        even checks (bacteria/archaea/viruses/algae/chromista) must NOT be
        treated as evidence of implausibility -- eco_checked=False exempts
        unconditionally. This is the over-suppression guard: without it,
        every uncurated bacterial/protist species would look identical to a
        confirmed-implausible one."""
        weight, flagged = eco_implausibility_weight(rank="species", eco_support=False, eco_checked=False)
        assert flagged is False
        assert weight == 1.0

    def test_non_species_rank_exempt(self):
        """Only species/subspecies-rank calls are evaluated -- an ancestor-
        level (e.g. genus) call is a different, already-conservative bucket,
        not what this gate is scoped to judge."""
        weight, flagged = eco_implausibility_weight(rank="genus", eco_support=False, eco_checked=True)
        assert flagged is False
        assert weight == 1.0

    def test_weight_is_moderate_not_maximal(self):
        """Default weight (0.5) is a moderate downweight, not a near-zero
        floor like organelle_gap_weight's coverage-deficit gate -- eco
        implausibility is one strong signal, not proof on its own."""
        weight, flagged = eco_implausibility_weight(rank="species", eco_support=False, eco_checked=True)
        assert flagged is True
        assert 0.0 < weight < 1.0
        assert weight != pytest.approx(0.05)  # not organelle_gap_weight's floor

    def test_custom_weight_override(self):
        weight, flagged = eco_implausibility_weight(rank="species", eco_support=False, eco_checked=True, weight=0.3)
        assert flagged is True
        assert weight == pytest.approx(0.3)
