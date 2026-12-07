"""Tests for fillet.gui.community_engine — community analysis statistics and data helpers."""
import math
import pytest
import numpy as np

from fillet.gui.community_engine import (
    CommunityScope,
    SampleGroupRegistry,
    build_kingdom_map,
    build_scoped_matrix,
    compute_distance,
    alpha_diversity,
    rarefaction_curve,
    rarefaction_plateau,
    run_pcoa,
    run_nmds,
    run_permanova,
    run_anosim,
    run_betadisper,
    run_simper,
    species_scores,
    run_envfit,
    alpha_significance,
    KINGDOM_FILTER_LABELS,
    RANK_FILTER_LABELS,
    AUTH_FILTER_LABELS,
    DISTANCE_METRICS,
    ALPHA_METRICS,
    SCOPE_PRESETS,
    _passes_auth,
)

# ─────────────────────────────────────────────────────────────────────────────
# Fixtures
# ─────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def simple_tree():
    """Minimal tree: root → 2 bacteria, 1 animal (species level)."""
    return {
        "name": "root",
        "taxid": "1",
        "rank": "no rank",
        "children": [
            {
                "name": "Bacteria",
                "taxid": "2",
                "rank": "superkingdom",
                "children": [
                    {
                        "name": "Mycobacterium tuberculosis",
                        "taxid": "1773",
                        "rank": "species",
                        "metrics": {
                            "hard_reads": 50,
                            "authenticity_tier": 1,
                            "composite_authenticity": 0.75,
                            "mean_damage_score": 0.12,
                            "by_sample": {
                                "S1": {"hard_reads": 30},
                                "S2": {"hard_reads": 20},
                                "S3": {"hard_reads": 0},
                            },
                        },
                        "children": [],
                    },
                    {
                        "name": "Bacillus anthracis",
                        "taxid": "1392",
                        "rank": "species",
                        "metrics": {
                            "hard_reads": 15,
                            "authenticity_tier": 2,
                            "composite_authenticity": 0.55,
                            "mean_damage_score": 0.08,
                            "by_sample": {
                                "S1": {"hard_reads": 5},
                                "S2": {"hard_reads": 10},
                                "S3": {"hard_reads": 0},
                            },
                        },
                        "children": [],
                    },
                ],
            },
            {
                "name": "Eukaryota",
                "taxid": "2759",
                "rank": "superkingdom",
                "children": [
                    {
                        "name": "Metazoa",
                        "taxid": "33208",
                        "rank": "kingdom",
                        "children": [
                            {
                                "name": "Bison bison",
                                "taxid": "9895",
                                "rank": "species",
                                "metrics": {
                                    "hard_reads": 100,
                                    "authenticity_tier": 1,
                                    "composite_authenticity": 0.92,
                                    "mean_damage_score": 0.25,
                                    "by_sample": {
                                        "S1": {"hard_reads": 10},
                                        "S2": {"hard_reads": 5},
                                        "S3": {"hard_reads": 85},
                                    },
                                },
                                "children": [],
                            },
                        ],
                    },
                ],
            },
        ],
    }


@pytest.fixture
def mat_3taxa_3samples():
    """taxa × samples matrix (3 taxa × 3 samples)."""
    return np.array([
        [30, 20, 0],
        [5, 10, 0],
        [10, 5, 85],
    ], dtype=np.int64)


@pytest.fixture
def samples_3():
    return ["S1", "S2", "S3"]


@pytest.fixture
def groups_3():
    return ["A", "A", "B"]


# ─────────────────────────────────────────────────────────────────────────────
# Constants and catalogues
# ─────────────────────────────────────────────────────────────────────────────

def test_kingdom_filter_labels_non_empty():
    assert len(KINGDOM_FILTER_LABELS) >= 8
    assert "All organisms" in KINGDOM_FILTER_LABELS
    assert "Bacteria" in KINGDOM_FILTER_LABELS
    assert "Eukaryotes" in KINGDOM_FILTER_LABELS


def test_rank_filter_labels():
    assert "genus_below" in RANK_FILTER_LABELS
    assert "species" in RANK_FILTER_LABELS
    assert RANK_FILTER_LABELS["all"] == "All ranks"


def test_auth_filter_labels():
    assert "All assigned" in AUTH_FILTER_LABELS
    assert "Supported (Tier 1–3)" in AUTH_FILTER_LABELS
    assert "High confidence (Tier 1–2)" in AUTH_FILTER_LABELS


def test_distance_metrics_list():
    assert "Bray-Curtis" in DISTANCE_METRICS
    assert "Horn-Morisita (sedaDNA)" in DISTANCE_METRICS
    assert "Jaccard" in DISTANCE_METRICS
    assert "Aitchison (CLR)" in DISTANCE_METRICS


def test_alpha_metrics_list():
    assert "Shannon H′" in ALPHA_METRICS
    assert "Chao1 ⚠" in ALPHA_METRICS
    assert "Observed richness" in ALPHA_METRICS


def test_scope_presets_structure():
    assert len(SCOPE_PRESETS) >= 4
    for p in SCOPE_PRESETS:
        assert "name" in p
        assert "kingdom_filter" in p
        assert "rank_filter" in p
        assert "auth_filter" in p


# ─────────────────────────────────────────────────────────────────────────────
# CommunityScope
# ─────────────────────────────────────────────────────────────────────────────

def test_scope_defaults():
    s = CommunityScope()
    assert s.kingdom_filter == "All organisms"
    assert s.rank_filter == "genus_below"
    assert s.auth_filter == "Supported (Tier 1–3)"
    assert s.min_reads == 1
    assert s.sedadna_mode is True
    assert s.leaf_priority is True


def test_scope_default_distance_metric():
    s = CommunityScope(sedadna_mode=True)
    assert "Horn" in s.default_distance_metric
    s2 = CommunityScope(sedadna_mode=False)
    assert s2.default_distance_metric == "Bray-Curtis"


def test_scope_custom():
    s = CommunityScope(
        kingdom_filter="Bacteria",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=5,
        sedadna_mode=False,
    )
    assert s.kingdom_filter == "Bacteria"
    assert s.rank_filter == "species"
    assert s.min_reads == 5


# ─────────────────────────────────────────────────────────────────────────────
# SampleGroupRegistry
# ─────────────────────────────────────────────────────────────────────────────

def test_registry_empty():
    r = SampleGroupRegistry()
    r.set_samples([])
    assert r.available_group_fields() == []


def test_registry_grouping_none_metadata():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2", "S3"])
    result = r.get_grouping("site_name")
    assert result == {"S1": "Unknown", "S2": "Unknown", "S3": "Unknown"}


def test_registry_load_metadata():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2"])
    r.load_metadata({
        "S1": {"site_name": "CaveA", "batch_id": "B1"},
        "S2": {"site_name": "CaveB", "batch_id": "B1"},
    })
    assert r.available_group_fields() == ["site_name"]
    result = r.get_grouping("site_name")
    assert result["S1"] == "CaveA"
    assert result["S2"] == "CaveB"


def test_registry_manual_groups():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2", "S3"])
    r.set_manual_groups({"Grp1": ["S1", "S2"], "Grp2": ["S3"]})
    result = r.get_grouping("manual")
    assert result["S1"] == "Grp1"
    assert result["S3"] == "Grp2"


def test_registry_group_colors():
    r = SampleGroupRegistry()
    grouping = {"S1": "A", "S2": "A", "S3": "B"}
    colors = r.group_colors(grouping)
    assert "A" in colors
    assert "B" in colors
    assert colors["A"].startswith("#")


def test_registry_group_shapes():
    r = SampleGroupRegistry()
    grouping = {"S1": "A", "S2": "B"}
    shapes = r.group_shapes(grouping)
    assert "A" in shapes
    assert "B" in shapes
    assert shapes["A"] != shapes["B"]


def test_registry_age_bins_insufficient():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2"])
    r.load_metadata({"S1": {"age_BP": "100"}, "S2": {"age_BP": "200"}})
    result = r.get_grouping("age_BP_bin")
    # < 4 samples → "All" bin
    assert all(v == "All" for v in result.values())


def test_registry_age_bins_four_samples():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2", "S3", "S4"])
    r.load_metadata({
        "S1": {"age_BP": "100"},
        "S2": {"age_BP": "500"},
        "S3": {"age_BP": "2000"},
        "S4": {"age_BP": "10000"},
    })
    result = r.get_grouping("age_BP_bin")
    vals = set(result.values())
    assert len(vals) >= 2


def test_registry_continuous_metadata():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2", "S3"])
    r.load_metadata({
        "S1": {"age_BP": "100"},
        "S2": {"age_BP": "500"},
        "S3": {"age_BP": "2000"},
    })
    vals = r.get_continuous_metadata("age_BP")
    assert vals == [100.0, 500.0, 2000.0]


def test_registry_continuous_metadata_missing_returns_none():
    r = SampleGroupRegistry()
    r.set_samples(["S1", "S2"])
    r.load_metadata({"S1": {"age_BP": "100"}, "S2": {}})
    assert r.get_continuous_metadata("age_BP") is None


# ─────────────────────────────────────────────────────────────────────────────
# Kingdom map
# ─────────────────────────────────────────────────────────────────────────────

def test_build_kingdom_map_none():
    result = build_kingdom_map(None)
    assert result == {}


def test_build_kingdom_map_basic(simple_tree):
    kmap = build_kingdom_map(simple_tree)
    # M. tuberculosis should have superkingdom = Bacteria
    assert kmap["1773"]["superkingdom"] == "Bacteria"
    # Bison bison: superkingdom = Eukaryota, kingdom = Metazoa
    assert kmap["9895"]["superkingdom"] == "Eukaryota"
    assert kmap["9895"]["kingdom"] == "Metazoa"


def test_build_kingdom_map_bacteria_no_kingdom(simple_tree):
    kmap = build_kingdom_map(simple_tree)
    # Bacteria taxid=2 is a superkingdom node itself
    assert kmap["2"]["superkingdom"] == "Bacteria"


# ─────────────────────────────────────────────────────────────────────────────
# build_scoped_matrix
# ─────────────────────────────────────────────────────────────────────────────

def test_scoped_matrix_basic(simple_tree):
    scope = CommunityScope(
        kingdom_filter="All organisms",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=1,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    assert len(taxa) == 3
    assert mat.shape == (3, 3)
    assert mat.sum() > 0


def test_scoped_matrix_bacteria_only(simple_tree):
    scope = CommunityScope(
        kingdom_filter="Bacteria",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=1,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    assert len(taxa) == 2
    assert all("bison" not in t.lower() for t in taxa)


def test_scoped_matrix_eukaryotes_only(simple_tree):
    scope = CommunityScope(
        kingdom_filter="Eukaryotes",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=1,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    assert len(taxa) == 1
    assert "Bison" in taxa[0]


def test_scoped_matrix_auth_filter_tier1(simple_tree):
    scope = CommunityScope(
        kingdom_filter="All organisms",
        rank_filter="species",
        auth_filter="Strictest (Tier 1 only)",
        min_reads=1,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    # Only tier 1 taxa: M. tuberculosis (tier 1) + Bison bison (tier 1)
    assert len(taxa) == 2


def test_scoped_matrix_min_reads(simple_tree):
    scope = CommunityScope(
        kingdom_filter="All organisms",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=20,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    # M. tuberculosis: max 30; Bison bison: max 85; B. anthracis: max 10
    # Only M. tuberculosis and Bison bison pass min_reads=20
    assert len(taxa) == 2


def test_scoped_matrix_no_data():
    taxa, mat, nodes = build_scoped_matrix(None, ["S1"], CommunityScope())
    assert len(taxa) == 0
    assert mat.size == 0


def test_scoped_matrix_leaf_priority(simple_tree):
    """With leaf_priority=True, parent taxa with passing children are suppressed."""
    # Add a genus node with Bison as child to test suppression
    tree = {
        "name": "root",
        "taxid": "1",
        "rank": "no rank",
        "children": [
            {
                "name": "Bacteria",
                "taxid": "2",
                "rank": "superkingdom",
                "children": [
                    {
                        "name": "Bacillaceae",
                        "taxid": "186817",
                        "rank": "genus",
                        "metrics": {
                            "hard_reads": 30,
                            "authenticity_tier": 1,
                            "by_sample": {"S1": {"hard_reads": 30}},
                        },
                        "children": [
                            {
                                "name": "Bacillus anthracis",
                                "taxid": "1392",
                                "rank": "species",
                                "metrics": {
                                    "hard_reads": 30,
                                    "authenticity_tier": 1,
                                    "by_sample": {"S1": {"hard_reads": 30}},
                                },
                                "children": [],
                            }
                        ],
                    }
                ],
            }
        ],
    }
    scope = CommunityScope(
        kingdom_filter="Bacteria",
        rank_filter="genus_below",
        auth_filter="All assigned",
        min_reads=1,
        leaf_priority=True,
    )
    taxa, mat, nodes = build_scoped_matrix(tree, ["S1"], scope)
    # Genus should be suppressed since species is present
    assert len(taxa) == 1
    assert taxa[0] == "Bacillus anthracis"


def test_scoped_matrix_leaf_priority_keeps_parent_direct_reads():
    """2026-07 audit finding: leaf_priority previously dropped a suppressed
    parent taxon ENTIRELY, even when it had real reads that resolved no
    further than its own rank (direct_hard_reads > 0, distinct from its
    child's own reads) -- silently understating total sample depth for any
    mixed-resolution lineage, affecting rarefaction/alpha-diversity totals.
    A suppressed parent WITH direct reads must now be kept as a separate
    "unresolved to species" row using ONLY its direct count -- never the
    cumulative hard_reads rollup, which would double-count the child."""
    tree = {
        "name": "root", "taxid": "1", "rank": "no rank",
        "children": [{
            "name": "Bacteria", "taxid": "2", "rank": "superkingdom",
            "children": [{
                "name": "Bacillaceae", "taxid": "186817", "rank": "genus",
                "metrics": {
                    "hard_reads": 50,           # cumulative: 30 direct + 20 from the child
                    "direct_hard_reads": 30,    # resolved no further than genus
                    "authenticity_tier": 1,
                    "by_sample": {
                        "S1": {"hard_reads": 50, "direct_hard_reads": 30},
                    },
                },
                "children": [{
                    "name": "Bacillus anthracis", "taxid": "1392", "rank": "species",
                    "metrics": {
                        "hard_reads": 20,
                        "direct_hard_reads": 20,
                        "authenticity_tier": 1,
                        "by_sample": {"S1": {"hard_reads": 20, "direct_hard_reads": 20}},
                    },
                    "children": [],
                }],
            }],
        }],
    }
    scope = CommunityScope(
        kingdom_filter="Bacteria", rank_filter="genus_below",
        auth_filter="All assigned", min_reads=1, leaf_priority=True,
    )
    taxa, mat, nodes = build_scoped_matrix(tree, ["S1"], scope)
    assert len(taxa) == 2
    genus_row = next(i for i, t in enumerate(taxa) if "Bacillaceae" in t)
    species_row = next(i for i, t in enumerate(taxa) if t == "Bacillus anthracis")
    assert "unresolved below genus" in taxa[genus_row]   # label names the rank (it said "species" under any scope)
    assert mat[genus_row, 0] == 30       # the genus's OWN direct reads, not the 50-read rollup
    assert mat[species_row, 0] == 20     # the child's own reads, unaffected
    assert mat.sum() == 50                # total sample depth preserved, no double-count


# ─────────────────────────────────────────────────────────────────────────────
# Distance metrics
# ─────────────────────────────────────────────────────────────────────────────

def test_bray_curtis_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    assert D.shape == (3, 3)
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0)


def test_bray_curtis_range(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    assert D.min() >= 0
    assert D.max() <= 1.0 + 1e-9


def test_jaccard_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Jaccard")
    assert np.allclose(D, D.T)
    assert D.max() <= 1.0 + 1e-9


def test_horn_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Horn-Morisita (sedaDNA)")
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0)


def test_horn_zero_sample():
    mat = np.array([[30, 0], [5, 0]], dtype=np.int64)
    D = compute_distance(mat, "Horn-Morisita (sedaDNA)")
    # Zero-total sample → distance = 1.0 vs any other
    assert D[0, 1] == pytest.approx(1.0)


def test_aitchison_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Aitchison (CLR)")
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0)


def test_hellinger_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Hellinger")
    assert np.allclose(D, D.T)
    assert D.max() <= 1.0 + 1e-9


def test_pearson_symmetric(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Pearson (sedaDNA)")
    assert np.allclose(D, D.T)


def test_unknown_metric_falls_back_to_bray_curtis(mat_3taxa_3samples):
    D1 = compute_distance(mat_3taxa_3samples, "nonexistent_metric")
    D2 = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    assert np.allclose(D1, D2)


def test_identical_samples_zero_distance():
    mat = np.array([[30, 30], [5, 5]], dtype=np.int64)
    D = compute_distance(mat, "Bray-Curtis")
    assert D[0, 1] == pytest.approx(0.0)
    D2 = compute_distance(mat, "Horn-Morisita (sedaDNA)")
    assert D2[0, 1] == pytest.approx(0.0)


# ─────────────────────────────────────────────────────────────────────────────
# Alpha diversity
# ─────────────────────────────────────────────────────────────────────────────

def test_shannon_known():
    col = np.array([25, 25, 25, 25], dtype=np.int64)
    vals = alpha_diversity(col.reshape(4, 1), "Shannon H′")
    expected = math.log(4)
    assert vals[0] == pytest.approx(expected, abs=1e-6)


def test_shannon_zero():
    col = np.array([0, 0, 0], dtype=np.int64)
    vals = alpha_diversity(col.reshape(3, 1), "Shannon H′")
    # 1.1.1 (C5): a sample with no reads has no defined diversity (NaN), like Simpson (was the maximum 1.0)
    assert np.isnan(vals[0])


def test_simpson_known():
    col = np.array([50, 50], dtype=np.int64)
    vals = alpha_diversity(col.reshape(2, 1), "Simpson 1-D")
    assert vals[0] == pytest.approx(0.5, abs=1e-6)


def test_pielou_even():
    col = np.array([10, 10, 10, 10], dtype=np.int64)
    vals = alpha_diversity(col.reshape(4, 1), "Pielou J′ (evenness)")
    assert vals[0] == pytest.approx(1.0, abs=1e-6)


def test_chao1_no_singletons():
    col = np.array([5, 5, 5], dtype=np.int64)
    vals = alpha_diversity(col.reshape(3, 1), "Chao1 ⚠")
    assert vals[0] == pytest.approx(3.0, abs=1e-6)


def test_observed_richness():
    col = np.array([10, 0, 5, 0, 3], dtype=np.int64)
    vals = alpha_diversity(col.reshape(5, 1), "Observed richness")
    assert vals[0] == pytest.approx(3.0)


def test_goods_coverage_all_singletons():
    col = np.array([1, 1, 1, 1], dtype=np.int64)
    vals = alpha_diversity(col.reshape(4, 1), "Good's coverage")
    assert vals[0] == pytest.approx(0.0)


def test_goods_coverage_no_singletons():
    col = np.array([5, 5, 5], dtype=np.int64)
    vals = alpha_diversity(col.reshape(3, 1), "Good's coverage")
    assert vals[0] == pytest.approx(1.0)


def test_alpha_diversity_multiple_samples(mat_3taxa_3samples):
    for metric in ALPHA_METRICS:
        vals = alpha_diversity(mat_3taxa_3samples, metric)
        assert len(vals) == 3
        assert all(np.isfinite(vals))


# ─────────────────────────────────────────────────────────────────────────────
# Rarefaction
# ─────────────────────────────────────────────────────────────────────────────

def test_rarefaction_curve_basic():
    col = np.array([10, 20, 30, 40], dtype=np.int64)
    depths, richness = rarefaction_curve(col, steps=10)
    assert len(depths) == len(richness)
    assert depths[0] == 0
    assert richness[0] == 0.0
    assert depths[-1] == col.sum()
    assert richness[-1] == pytest.approx(4.0, abs=0.5)


def test_rarefaction_curve_single_taxon():
    col = np.array([100, 0, 0], dtype=np.int64)
    depths, richness = rarefaction_curve(col, steps=5)
    assert all(r <= 1.0 + 1e-6 for r in richness)


def test_rarefaction_curve_zero():
    col = np.zeros(5, dtype=np.int64)
    depths, richness = rarefaction_curve(col, steps=5)
    assert depths == [0]
    assert richness == [0.0]


class TestRarefactionCurveIsAnalyticalNotMonteCarlo:
    """2026-07 audit finding: rarefaction_curve() previously drew ONE random
    subsample per depth (rng.choice(..., replace=False)) instead of an
    averaged/analytical expected value -- adding avoidable stochastic
    jaggedness to a curve presented as deterministic (two calls at the same
    depth could return different richness purely from sampling noise). Now
    uses Hurlbert's (1971) analytical expected-richness formula instead."""

    def test_repeated_calls_are_byte_identical(self):
        """The whole point of the fix: no RNG-driven variance between calls."""
        col = np.array([3, 7, 1, 12, 0, 4], dtype=np.int64)
        d1, r1 = rarefaction_curve(col, steps=15)
        d2, r2 = rarefaction_curve(col, steps=15)
        assert d1 == d2
        assert r1 == r2  # exact equality, not approx -- deterministic, not "usually similar"

    def test_matches_hand_computed_expected_richness(self):
        """2 species, 2 individuals each (AABB), sample depth 2: brute-force
        enumeration of all C(4,2)=6 possible draws gives E[richness] =
        (1*{AA} + 1*{BB} + 4*{AB, richness 2}) / 6 = 10/6 = 5/3 -- an exact,
        independently-verifiable check that the formula itself is correct,
        not just "looks plausible"."""
        col = np.array([2, 2], dtype=np.int64)
        depths, richness = rarefaction_curve(col, steps=2)  # depths: 0, 2, 4
        assert depths == [0, 2, 4]
        assert richness[depths.index(2)] == pytest.approx(5.0 / 3.0, abs=1e-9)

    def test_single_draw_expected_richness_matches_uniform_pick_probability(self):
        """1 individual sampled from 2 equally-abundant species must always
        yield exactly 1 species (trivially, any single draw is one species) --
        an exact sanity check independent of the AABB case above."""
        col = np.array([1, 1], dtype=np.int64)
        depths, richness = rarefaction_curve(col, steps=2)  # depths: 0, 1, 2
        assert depths == [0, 1, 2]
        assert richness[depths.index(1)] == pytest.approx(1.0)

    def test_richness_never_decreases_with_depth(self):
        """A real property of any correct rarefaction curve -- adding more
        individuals to the sample can never reduce expected richness."""
        col = np.array([5, 15, 2, 30, 1, 8], dtype=np.int64)
        depths, richness = rarefaction_curve(col, steps=25)
        for prev, cur in zip(richness, richness[1:]):
            assert cur >= prev - 1e-9

    def test_rng_argument_accepted_but_no_longer_changes_the_result(self):
        """Backward compatibility: community_panel.py still passes rng= --
        must not error, and (since there's no randomness left) must return
        the identical curve regardless of what's passed."""
        col = np.array([4, 9, 2, 17], dtype=np.int64)
        d_none, r_none = rarefaction_curve(col, steps=10, rng=None)
        d_seeded, r_seeded = rarefaction_curve(col, steps=10, rng=np.random.default_rng(123))
        assert d_none == d_seeded
        assert r_none == r_seeded


def test_rarefaction_plateau_flat():
    depths = list(range(0, 101, 10))
    richness = [d / 10 if d < 50 else 5.0 for d in depths]
    assert rarefaction_plateau(depths, richness) is True


def test_rarefaction_plateau_rising():
    depths = list(range(0, 101, 10))
    richness = [d / 5.0 for d in depths]
    assert rarefaction_plateau(depths, richness) is False


def test_rarefaction_plateau_short():
    assert rarefaction_plateau([0, 1], [0.0, 1.0]) is False


# ─────────────────────────────────────────────────────────────────────────────
# Ordination
# ─────────────────────────────────────────────────────────────────────────────

def test_run_pcoa_shape(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, var_exp = run_pcoa(D)
    assert coords.shape[0] == 3
    assert coords.shape[1] >= 2
    assert len(var_exp) >= 1
    assert abs(var_exp.sum() - 1.0) < 1e-6


def test_run_pcoa_too_small():
    D = np.array([[0, 0.5], [0.5, 0]])
    coords, var_exp = run_pcoa(D)
    assert coords.shape[0] == 2


def test_run_nmds_shape(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, stress = run_nmds(D, n_components=2, n_init=2)
    assert coords.shape == (3, 2)
    assert stress is None or stress >= 0


def test_run_nmds_stress_range(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Horn-Morisita (sedaDNA)")
    _, stress = run_nmds(D, n_init=3)
    assert stress is None or 0.0 <= stress


def test_run_nmds_few_samples():
    D = np.zeros((2, 2))
    coords, stress = run_nmds(D, n_components=2)
    assert coords.shape[0] == 2


def test_run_nmds_sklearn_missing_reports_none_not_zero(mat_3taxa_3samples, monkeypatch):
    """A missing scikit-learn must not be indistinguishable from a perfect-fit NMDS.

    Regression for a real bug: the fallback used to return stress=0.0, which
    the GUI (community_panel.py) rendered as a green "Stress = 0.000 (perfect
    fit)" badge — a fabricated result a user could mistake for genuine NMDS
    convergence. The fallback must report stress=None instead, so callers
    can tell "no real NMDS was computed" apart from "NMDS converged to 0".
    """
    import builtins

    real_import = builtins.__import__

    def _blocked_import(name, *args, **kwargs):
        if name == "sklearn" or name.startswith("sklearn."):
            raise ImportError("sklearn blocked for this test")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _blocked_import)
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, stress = run_nmds(D, n_components=2, n_init=2)
    assert stress is None
    assert coords.shape[0] == 3


# ─────────────────────────────────────────────────────────────────────────────
# PERMANOVA
# ─────────────────────────────────────────────────────────────────────────────

def test_permanova_returns_keys(mat_3taxa_3samples, groups_3):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    result = run_permanova(D, groups_3, n_perm=99)
    assert "F" in result
    assert "R2" in result
    assert "p" in result
    assert result["n_samples"] == 3


def test_permanova_r2_range(mat_3taxa_3samples, groups_3):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    result = run_permanova(D, groups_3, n_perm=99)
    assert 0.0 <= result["R2"] <= 1.0


def test_permanova_single_group():
    D = np.array([[0, 0.5, 0.3], [0.5, 0, 0.4], [0.3, 0.4, 0]])
    result = run_permanova(D, ["A", "A", "A"], n_perm=99)
    assert result["p"] == 1.0


def test_permanova_f_non_negative(mat_3taxa_3samples, groups_3):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    result = run_permanova(D, groups_3, n_perm=99)
    assert result["F"] >= 0


# ─────────────────────────────────────────────────────────────────────────────
# ANOSIM
# ─────────────────────────────────────────────────────────────────────────────

def test_anosim_returns_keys(mat_3taxa_3samples, groups_3):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    result = run_anosim(D, groups_3, n_perm=99)
    assert "R" in result
    assert "p" in result


def test_anosim_r_range(mat_3taxa_3samples, groups_3):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    result = run_anosim(D, groups_3, n_perm=99)
    assert -1.0 <= result["R"] <= 1.0


def test_anosim_single_group():
    D = np.array([[0, 0.5, 0.3], [0.5, 0, 0.4], [0.3, 0.4, 0]])
    result = run_anosim(D, ["A", "A", "A"], n_perm=99)
    assert result["R"] == pytest.approx(0.0, abs=1e-9)


# ─────────────────────────────────────────────────────────────────────────────
# betadisper
# ─────────────────────────────────────────────────────────────────────────────

def test_betadisper_returns_dict():
    # Need ≥ 2 samples per group for betadisper to work
    mat = np.array([
        [30, 20, 10, 5],
        [5, 10, 40, 30],
        [10, 5, 0, 0],
    ], dtype=np.int64)
    D = compute_distance(mat, "Bray-Curtis")
    result = run_betadisper(D, ["A", "A", "B", "B"])
    assert result is not None
    assert "F" in result
    assert "p" in result
    assert "group_dispersions" in result


def test_betadisper_single_group():
    D = np.array([[0, 0.5, 0.3], [0.5, 0, 0.4], [0.3, 0.4, 0]])
    result = run_betadisper(D, ["A", "A", "A"])
    assert result is None


def test_betadisper_uses_all_axes_not_just_first_two():
    """Regression: run_betadisper() used to truncate distance-to-centroid to
    coords[:, :2], discarding real variance on axis 3+. Constructed so the
    group-A/group-B dispersion difference lives entirely on the 3rd PCoA
    axis, invisible on axes 1-2 alone -- a 2-axis-only computation reports
    "no significant difference" (p > 0.05) while the true, all-axes result
    is highly significant (p << 0.05). This is a real correctness bug, not a
    contrived edge case: PERMDISP is specifically meant to catch dispersion
    differences that could invalidate a PERMANOVA result, and one hidden on
    a real, lower-variance axis is exactly the failure mode it exists for.
    """
    from scipy.spatial.distance import pdist, squareform

    pts_a = [[10, 3, 3], [10, 3, -3], [10, -3, 3], [10, -3, -3]]      # spread on axis 3 (z=+-3)
    pts_b = [[-10, 3, 0.1], [-10, 3, -0.1], [-10, -3, 0.1], [-10, -3, -0.1]]  # tight on axis 3
    pts = np.array(pts_a + pts_b, dtype=float)
    groups = ["A"] * 4 + ["B"] * 4
    D = squareform(pdist(pts))

    result = run_betadisper(D, groups)
    assert result is not None
    # The true dispersion difference is large and highly significant.
    assert result["p"] < 0.01
    assert result["group_dispersions"]["A"] > result["group_dispersions"]["B"]


# ─────────────────────────────────────────────────────────────────────────────
# SIMPER
# ─────────────────────────────────────────────────────────────────────────────

def test_simper_returns_dict(mat_3taxa_3samples, groups_3):
    taxa = ["Taxon A", "Taxon B", "Taxon C"]
    result = run_simper(mat_3taxa_3samples, taxa, groups_3, top_n=3)
    assert len(result) >= 1
    pair = ("A", "B")
    assert pair in result


def test_simper_pct_sum(mat_3taxa_3samples, groups_3):
    taxa = ["Taxon A", "Taxon B", "Taxon C"]
    result = run_simper(mat_3taxa_3samples, taxa, groups_3, top_n=10)
    for pair, entries in result.items():
        total_pct = sum(e["pct"] for e in entries)
        assert total_pct == pytest.approx(100.0, abs=1.0)


def test_simper_single_group():
    mat = np.array([[30, 20], [5, 10]], dtype=np.int64)
    result = run_simper(mat, ["A", "B"], ["G1", "G1"], top_n=2)
    assert result == {}


def test_simper_entry_keys(mat_3taxa_3samples, groups_3):
    taxa = ["T1", "T2", "T3"]
    result = run_simper(mat_3taxa_3samples, taxa, groups_3)
    for entries in result.values():
        for e in entries:
            assert "taxon" in e
            assert "pct" in e
            assert "ratio" in e


# ─────────────────────────────────────────────────────────────────────────────
# species_scores (biplot)
# ─────────────────────────────────────────────────────────────────────────────

def test_species_scores_shape(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, _ = run_pcoa(D)
    taxa = ["T1", "T2", "T3"]
    scores = species_scores(mat_3taxa_3samples, coords, taxa, n_arrows=2)
    assert len(scores) <= 2
    for sc in scores:
        assert "label" in sc
        assert "row_idx" in sc
        assert "r1" in sc
        assert "r2" in sc
        assert "r2_total" in sc


def test_species_scores_too_few_samples():
    mat = np.array([[30], [5]], dtype=np.int64)
    coords = np.array([[0.1, 0.2]])
    scores = species_scores(mat, coords, ["T1", "T2"], n_arrows=2)
    assert scores == []


def test_species_scores_row_idx_disambiguates_duplicate_labels(mat_3taxa_3samples):
    # 2026-07 audit finding: community_panel.py's biplot arrow colouring used
    # to look up a taxon's row via `taxa_labels.index(label)` -- silently
    # wrong whenever two taxa share the same display name (a real
    # possibility with NCBI homonyms), since .index() always returns the
    # FIRST matching row regardless of which one a given score actually came
    # from. row_idx lets a caller identify the correct row directly.
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, _ = run_pcoa(D)
    duplicate_taxa = ["SameName", "SameName", "T3"]
    scores = species_scores(mat_3taxa_3samples, coords, duplicate_taxa, n_arrows=3)
    assert len(scores) == 3
    row_indices = sorted(sc["row_idx"] for sc in scores)
    assert row_indices == [0, 1, 2]
    for sc in scores:
        # Each score's own row_idx must correlate against ITS OWN matrix
        # row, not whichever "SameName" row .index() happens to find first.
        expected_row = mat_3taxa_3samples[sc["row_idx"]]
        totals = mat_3taxa_3samples.sum(axis=0).astype(float)
        totals[totals == 0] = 1
        expected_props = expected_row / totals
        import scipy.stats as scipy_stats
        expected_r1, _ = scipy_stats.pearsonr(expected_props, coords[:, 0])
        assert sc["r1"] == pytest.approx(expected_r1)


# ─────────────────────────────────────────────────────────────────────────────
# envfit
# ─────────────────────────────────────────────────────────────────────────────

def test_envfit_returns_keys(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, _ = run_pcoa(D)
    env = [100.0, 500.0, 2000.0]
    result = run_envfit(coords[:, :2], env, label="age_BP", n_perm=99)
    assert "r1" in result
    assert "r2" in result
    assert "r2_total" in result
    assert "p" in result
    assert "vec" in result
    assert result["label"] == "age_BP"


def test_envfit_p_in_range(mat_3taxa_3samples):
    D = compute_distance(mat_3taxa_3samples, "Bray-Curtis")
    coords, _ = run_pcoa(D)
    env = [1.0, 2.0, 3.0]
    result = run_envfit(coords[:, :2], env, n_perm=99)
    assert 0.0 <= result["p"] <= 1.0


def test_envfit_too_few_samples():
    coords = np.array([[0.1, 0.2], [0.3, 0.4]])
    result = run_envfit(coords, [1.0, 2.0], n_perm=99)
    assert result["r2_total"] == 0


# ─────────────────────────────────────────────────────────────────────────────
# alpha_significance
# ─────────────────────────────────────────────────────────────────────────────

def test_alpha_significance_two_groups():
    vals = {
        "Group A": [2.1, 2.3, 2.5, 2.2, 2.4],
        "Group B": [0.5, 0.6, 0.4, 0.7, 0.5],
    }
    result = alpha_significance(vals)
    assert "H" in result
    assert "p_kw" in result
    assert "letters" in result
    assert result["H"] >= 0


def test_alpha_significance_similar_groups():
    # Groups that are similar but not identical so KW doesn't produce NaN
    vals = {
        "Group A": [1.9, 2.0, 2.1],
        "Group B": [1.8, 2.0, 2.2],
    }
    result = alpha_significance(vals)
    # Should not raise; p value should be high (not significantly different)
    assert "H" in result
    assert "p_kw" in result


def test_alpha_significance_single_group():
    result = alpha_significance({"A": [1.0, 2.0]})
    assert result["H"] == 0.0
    assert result["p_kw"] == 1.0


def test_alpha_significance_letters_structure():
    vals = {
        "A": [1.0, 1.1, 0.9],
        "B": [5.0, 5.1, 4.9],
    }
    result = alpha_significance(vals)
    assert set(result["letters"].keys()) == {"A", "B"}
    # Expect different letters for well-separated groups
    # (may occasionally fail if KW fails to detect, but large effect here)


def test_alpha_significance_insufficient_samples():
    vals = {"A": [1.0], "B": [2.0]}
    result = alpha_significance(vals)
    assert result["H"] == 0.0


def test_alpha_significance_bh_correction_is_monotonic_and_correct():
    """2026-07 audit finding: the Benjamini-Hochberg correction was missing
    the required cumulative-minimum monotonicity step. Counter-example: raw
    p=[0.01, 0.04, 0.045] (n=3) previously gave adjusted p=[0.03, 0.06,
    0.045] (non-monotonic -- the middle value is LARGER than the one after
    it, which BH guarantees can never happen). Correct BH gives
    [0.03, 0.045, 0.045]. A raw p=0.04 pairwise comparison would have been
    reported "ns" at alpha=0.05 (adj=0.06) when it's actually significant
    (adj=0.045) -- a flipped significance conclusion shown directly in the
    Alpha Diversity chart's compact-letter display."""
    from unittest.mock import patch

    raw_ps = iter([0.01, 0.04, 0.045])

    def fake_mwu(v1, v2, alternative="two-sided"):
        return (0.0, next(raw_ps))

    with patch("scipy.stats.mannwhitneyu", side_effect=fake_mwu):
        vals = {"A": [1.0, 2.0], "B": [3.0, 4.0], "C": [5.0, 6.0]}
        result = alpha_significance(vals)

    pairwise = result["pairwise"]
    assert pairwise[("A", "B")] == pytest.approx(0.03)
    assert pairwise[("A", "C")] == pytest.approx(0.045)
    assert pairwise[("B", "C")] == pytest.approx(0.045)
    # Monotonicity: sorted-by-raw-rank adjusted p-values must be non-decreasing.
    adjusted_in_rank_order = [pairwise[("A", "B")], pairwise[("A", "C")], pairwise[("B", "C")]]
    assert adjusted_in_rank_order == sorted(adjusted_in_rank_order)


# ─────────────────────────────────────────────────────────────────────────────
# Integration: full pipeline
# ─────────────────────────────────────────────────────────────────────────────

def test_full_pipeline_bacteria_pcoa(simple_tree):
    """End-to-end: scope → matrix → distance → PCoA → PERMANOVA."""
    scope = CommunityScope(
        kingdom_filter="All organisms",
        rank_filter="species",
        auth_filter="All assigned",
        min_reads=1,
        sedadna_mode=True,
    )
    taxa, mat, nodes = build_scoped_matrix(simple_tree, ["S1", "S2", "S3"], scope)
    assert len(taxa) == 3
    assert mat.shape == (3, 3)

    D = compute_distance(mat, "Horn-Morisita (sedaDNA)")
    assert D.shape == (3, 3)

    coords, var_exp = run_pcoa(D)
    assert coords.shape[0] == 3

    # Groups: S1 + S2 = bacterial-heavy; S3 = animal-heavy
    groups = ["bac", "bac", "euk"]
    result = run_permanova(D, groups, n_perm=99)
    assert "R2" in result
    assert result["n_samples"] == 3


# ─── _passes_auth ───────────────────────────────────────────────────────────
# 2026-07 audit finding: authenticity_tier == 0 ("Rejected" -- assigned
# specifically to flagged contaminants / high-blank-fraction taxa per
# relic_lca.py) is not "better than tier 1" numerically -- but
# "Supported (Tier 1-3)"/"High confidence (Tier 1-2)" checked `tier <= 3`/
# `tier <= 2`, both of which evaluate True for tier 0. A contaminant taxon
# silently passed the panel's own DEFAULT scope preset and was plotted in
# every ordination/heatmap/diversity calculation.

def _node(tier):
    return {"metrics": {"authenticity_tier": tier}}


def test_tier_zero_excluded_from_supported_filter():
    assert _passes_auth(_node(0), "Supported (Tier 1–3)") is False


def test_tier_zero_excluded_from_high_confidence_filter():
    assert _passes_auth(_node(0), "High confidence (Tier 1–2)") is False


def test_tier_zero_excluded_from_strictest_filter():
    assert _passes_auth(_node(0), "Strictest (Tier 1 only)") is False


def test_tier_zero_excluded_even_under_all_assigned():
    # 1.1.1 (C3): T6 / tier 0 (flagged, blank-associated, or user-marked) is never admitted, whatever else is chosen
    assert _passes_auth(_node(0), "All assigned") is False
    assert _passes_auth(_node(6), "All assigned") is False


def test_tier_one_still_passes_supported_filter():
    assert _passes_auth(_node(1), "Supported (Tier 1–3)") is True


def test_tier_three_still_passes_supported_filter():
    assert _passes_auth(_node(3), "Supported (Tier 1–3)") is True


def test_tier_two_still_passes_high_confidence_filter():
    assert _passes_auth(_node(2), "High confidence (Tier 1–2)") is True
