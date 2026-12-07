"""Community-engine statistics against R/vegan golden values (1.1.1, tickets C5 / C7 / C8).

The reference numbers are stored in ``tests/fixtures/community/vegan_golden.json`` (generated once by
``gen_vegan_golden.R`` with vegan 2.7.5); R is NOT needed to run these tests.  Fixture: a 15-taxon x 12-sample count
matrix with three groups of four samples.
"""
from __future__ import annotations

import json
import math
import os
import time

import numpy as np
import pytest

from fillet.gui import community_engine as ce

FIX = os.path.join(os.path.dirname(__file__), "fixtures", "community")


def _load_tsv(name):
    with open(os.path.join(FIX, name), encoding="utf-8") as f:
        lines = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    return lines[0], lines[1:]


@pytest.fixture(scope="module")
def golden():
    with open(os.path.join(FIX, "vegan_golden.json"), encoding="utf-8") as f:
        return json.load(f)


@pytest.fixture(scope="module")
def mat():
    _, rows = _load_tsv("matrix_15x12.tsv")
    return np.array([[int(v) for v in r[1:]] for r in rows], dtype=np.int64)


@pytest.fixture(scope="module")
def groups():
    _, rows = _load_tsv("meta_15x12.tsv")
    return [r[1] for r in rows]


@pytest.fixture(scope="module")
def ages():
    _, rows = _load_tsv("meta_15x12.tsv")
    return [float(r[2]) for r in rows]


# ── distances, PCoA ────────────────────────────────────────────────────────────

@pytest.mark.parametrize("metric,key,scale", [
    ("Bray-Curtis", "bray", 1.0),
    ("Jaccard", "jaccard", 1.0),
    ("Horn-Morisita (sedaDNA)", "horn", 1.0),
    ("Aitchison (CLR)", "aitchison", 1.0),
    ("Pearson (sedaDNA)", "pearson", 1.0),
    ("Hellinger", "hellinger", 1.0 / math.sqrt(2)),     # the engine rescales vegan's hellinger by 1/sqrt(2)
])
def test_distance_matches_vegan(mat, golden, metric, key, scale):
    D = ce.compute_distance(mat, metric)
    np.testing.assert_allclose(D, np.array(golden["dist"][key]) * scale, atol=1e-9)


def test_pcoa_percent_matches_vegan(mat, golden):
    _, ve = ce.run_pcoa(ce.compute_distance(mat, "Bray-Curtis"))
    ref = np.array(golden["pcoa_bray"]["varexp_pos"])
    np.testing.assert_allclose(ve, ref, atol=1e-8)


# ── PERMANOVA / ANOSIM ──────────────────────────────────────────────────────────

def test_permanova_matches_adonis2(mat, golden, groups):
    r = ce.run_permanova(ce.compute_distance(mat, "Bray-Curtis"), groups, n_perm=999)
    assert r["F"] == pytest.approx(golden["adonis2_bray"]["F"], abs=1e-8)
    assert r["R2"] == pytest.approx(golden["adonis2_bray"]["R2"], abs=1e-10)
    assert abs(r["p"] - golden["adonis2_bray"]["p"]) < 0.01          # both at the permutation floor


def test_anosim_bray_matches_vegan(mat, golden, groups):
    r = ce.run_anosim(ce.compute_distance(mat, "Bray-Curtis"), groups, n_perm=999)
    assert r["R"] == pytest.approx(golden["anosim_bray"]["R"], abs=1e-10)


def test_anosim_with_tied_distances_uses_average_ranks(mat, golden, groups):
    """Jaccard on counts is full of tied distances; the old argsort(argsort) ranks gave R = 0.549 (vegan 0.6065)."""
    r = ce.run_anosim(ce.compute_distance(mat, "Jaccard"), groups, n_perm=999)
    assert r["R"] == pytest.approx(golden["anosim_jaccard"]["R"], abs=1e-10)
    assert r["R"] == pytest.approx(0.6064814814814815, abs=1e-9)


def test_permanova_perfect_separation_is_not_zero(golden):
    """Identical replicates in two distinct communities: the old code returned F = 0, R2 = 0, p = 1 ('ns')."""
    _, rows = _load_tsv("matrix_perfect_sep.tsv")
    m = np.array([[int(v) for v in r[1:]] for r in rows], dtype=np.int64)
    g = ["A", "A", "A", "B", "B", "B"]
    D = ce.compute_distance(m, "Bray-Curtis")
    r = ce.run_permanova(D, g, n_perm=999)
    assert math.isinf(r["F"])
    assert r["R2"] == pytest.approx(1.0)
    assert r["perfect_separation"] is True
    assert r["p"] < 1.0
    # same p as vegan's ANOSIM on the same data (the share of label permutations that separate just as perfectly)
    assert r["p"] == pytest.approx(golden["anosim_perfect"]["p"], abs=0.05)
    assert golden["adonis2_perfect"]["R2"] == pytest.approx(1.0)


# ── betadisper ───────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("metric,key", [("Bray-Curtis", "betadisper_bray"), ("Jaccard", "betadisper_jaccard")])
def test_betadisper_matches_vegan_anova(mat, golden, groups, metric, key):
    """vegan::betadisper + anova: ANOVA F on the distances to the centroids, negative eigenvalues subtracted."""
    r = ce.run_betadisper(ce.compute_distance(mat, metric), groups)
    ref = golden[key]
    assert r["F"] == pytest.approx(ref["F"], abs=1e-6)
    assert r["p"] == pytest.approx(ref["p"], abs=1e-6)
    for g, v in ref["group_means"].items():
        assert r["group_dispersions"][g] == pytest.approx(v, abs=1e-6)
    np.testing.assert_allclose(r["distances"], ref["distances"], atol=1e-6)


def test_betadisper_detects_five_fold_unequal_spread(golden):
    """Group B is 5x more spread. Levene on the distances said p = 0.069 ('homogeneous spread'); ANOVA: p ~ 4e-5."""
    _, rows = _load_tsv("points_betadisper.tsv")
    pts = np.array([[float(v) for v in r[2:5]] for r in rows])
    g = [r[1] for r in rows]
    D = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(-1))
    r = ce.run_betadisper(D, g)
    ref = golden["betadisper_unequal"]
    assert r["F"] == pytest.approx(ref["F"], abs=1e-6)
    assert r["p"] == pytest.approx(ref["p"], rel=1e-5)
    assert r["p"] < 0.001


# ── alpha diversity ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("metric,key,tol", [
    ("Shannon H′", "shannon", 1e-10),
    ("Simpson 1-D", "simpson", 1e-10),
    ("Pielou J′ (evenness)", "pielou", 1e-10),
    ("ACE", "ace", 1e-9),
    ("Fisher alpha", "fisher", 5e-5),
    ("Observed richness", "observed", 0),
])
def test_alpha_matches_vegan(mat, golden, metric, key, tol):
    np.testing.assert_allclose(ce.alpha_diversity(mat, metric), golden["alpha"][key], atol=max(tol, 1e-12))


def test_rarefaction_matches_vegan_rarefy(mat, golden):
    depth = golden["rarefy"]["depth"]
    got = [ce._expected_richness(int(mat[:, j].sum()), mat[:, j][mat[:, j] > 0], depth) for j in range(mat.shape[1])]
    np.testing.assert_allclose(got, golden["rarefy"]["values"], atol=1e-9)


def test_envfit_r2_matches_vegan_on_pcoa_axes(mat, golden, ages):
    coords, _ = ce.run_pcoa(ce.compute_distance(mat, "Bray-Curtis"))
    r = ce.run_envfit(coords[:, :2], ages, label="age", n_perm=99)
    assert r["r2_total"] == pytest.approx(golden["envfit_pcoa"]["r2"], abs=1e-9)


# ── NMDS (C7) ────────────────────────────────────────────────────────────────────

def test_kruskal_stress1_matches_independent_r_calculation(mat, golden):
    D = ce.compute_distance(mat, "Bray-Curtis")
    cfg = np.array(golden["stress1_config"]["coords"])
    assert ce.kruskal_stress1(D, cfg) == pytest.approx(golden["stress1_config"]["stress1"], abs=1e-9)


def test_nmds_runs_for_real_and_reports_stress1(mat, golden):
    pytest.importorskip("sklearn")
    D = ce.compute_distance(mat, "Bray-Curtis")
    r = ce.run_nmds_ex(D, n_init=8)
    assert r["method"] == "smacof"
    assert r["coords"].shape == (12, 2)
    assert r["message"] == ""
    # a Kruskal stress-1 (0..1), and as good as vegan's monoMDS (20 starts) on the same distances
    assert 0.0 < r["stress"] < 1.0
    assert r["stress"] <= golden["monomds_bray"]["stress"] * 1.10 + 0.005
    assert r["stress"] == pytest.approx(ce.kruskal_stress1(D, r["coords"]), abs=1e-12)


def test_nmds_is_deterministic_for_a_fixed_seed(mat):
    pytest.importorskip("sklearn")
    D = ce.compute_distance(mat, "Horn-Morisita (sedaDNA)")
    a = ce.run_nmds_ex(D, n_init=4)
    b = ce.run_nmds_ex(D, n_init=4)
    np.testing.assert_array_equal(a["coords"], b["coords"])
    assert a["stress"] == b["stress"]


def test_nmds_stress_scale_is_not_raw_stress(mat):
    """Raw sklearn stress (sum of squared residuals) scales with the distance scale; stress-1 does not."""
    pytest.importorskip("sklearn")
    D = ce.compute_distance(mat, "Bray-Curtis")
    s1 = ce.run_nmds_ex(D, n_init=3)["stress"]
    s2 = ce.run_nmds_ex(D * 100.0, n_init=3)["stress"]
    assert s1 == pytest.approx(s2, rel=1e-6)
    assert s1 < 1.0


def test_nmds_stress_bands():
    assert ce.nmds_stress_band(0.03) == "excellent"
    assert ce.nmds_stress_band(0.07) == "good"
    assert ce.nmds_stress_band(0.15) == "acceptable"
    assert ce.nmds_stress_band(0.31) == "poor"
    assert ce.nmds_stress_band(None) == ""


def test_nmds_fallback_message_when_sklearn_missing(mat, monkeypatch):
    import builtins
    real_import = builtins.__import__

    def _blocked(name, *a, **k):
        if name == "sklearn" or name.startswith("sklearn."):
            raise ImportError("blocked")
        return real_import(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", _blocked)
    r = ce.run_nmds_ex(ce.compute_distance(mat, "Bray-Curtis"))
    assert r["method"] == "pcoa-fallback"
    assert r["stress"] is None
    assert "scikit-learn" in r["message"]
    assert not ce.nmds_available()


def test_nmds_degenerate_inputs_report_no_stress():
    r = ce.run_nmds_ex(np.zeros((2, 2)))
    assert r["method"] == "degenerate" and r["stress"] is None and r["message"]
    r = ce.run_nmds_ex(np.zeros((5, 5)))
    assert r["method"] == "degenerate" and r["stress"] is None


# ── compact letter display (insert-absorb) ───────────────────────────────────────

def test_cld_chain_gives_a_ab_b():
    """A~B (p 0.24), A!=C (p 0.0065), B~C (p 0.198): the old display gave all three groups 'a'."""
    pw = {("A", "B"): 0.24, ("A", "C"): 0.0065, ("B", "C"): 0.198}
    assert ce.compact_letter_display(["A", "B", "C"], pw) == {"A": "a", "B": "ab", "C": "b"}


def test_cld_never_shares_a_letter_between_significantly_different_groups():
    rng = np.random.default_rng(5)
    names = list("ABCDEF")
    for _ in range(200):
        pw = {(a, b): float(rng.choice([0.001, 0.2, 0.9])) for i, a in enumerate(names) for b in names[i + 1:]}
        letters = ce.compact_letter_display(names, pw)
        for (a, b), p in pw.items():
            share = set(letters[a]) & set(letters[b])
            if p < 0.05:
                assert not share, (a, b, letters)
            else:
                assert share, (a, b, letters)           # and every non-different pair shares at least one letter


def test_cld_all_different_and_all_same():
    names = ["A", "B", "C"]
    diff = {("A", "B"): 0.001, ("A", "C"): 0.001, ("B", "C"): 0.001}
    assert ce.compact_letter_display(names, diff) == {"A": "a", "B": "b", "C": "c"}
    same = {k: 0.5 for k in diff}
    assert ce.compact_letter_display(names, same) == {"A": "a", "B": "a", "C": "a"}


def test_alpha_significance_letters_on_the_chain():
    vals = {"A": [1.0, 1.1, 1.2, 1.05, 1.15, 1.12], "B": [3.0, 3.1, 3.2, 3.05, 3.15, 3.12],
            "C": [1.1, 3.1, 2.0, 1.2, 3.0, 2.1]}
    res = ce.alpha_significance(vals)
    letters = res["letters"]
    for (a, b), p in res["pairwise"].items():
        shared = set(letters[a]) & set(letters[b])
        assert bool(shared) == (p >= 0.05), (a, b, p, letters)


# ── empty samples ────────────────────────────────────────────────────────────────

def test_empty_sample_has_no_defined_diversity_not_the_maximum():
    m = np.array([[5, 0], [3, 0]])
    simpson = ce.alpha_diversity(m, "Simpson 1-D")
    assert simpson[0] == pytest.approx(1 - (25 + 9) / 64)
    assert np.isnan(simpson[1])                      # the old code returned 1.0, the maximum possible diversity
    assert ce.alpha_diversity(m, "Observed richness").tolist() == [2.0, 0.0]
    assert ce.empty_sample_mask(m).tolist() == [False, True]


@pytest.mark.parametrize("metric", ce.DISTANCE_METRICS)
def test_distances_with_empty_samples_are_finite_and_consistent(metric):
    m = np.array([[5, 0, 0], [3, 0, 0], [1, 0, 0]])
    D = ce.compute_distance(m, metric)
    assert np.isfinite(D).all()
    assert D[1, 2] == pytest.approx(0.0, abs=1e-12) or metric.startswith("Aitchison")   # empty vs empty: identical
    if not metric.startswith("Aitchison"):
        assert D[0, 1] == pytest.approx(1.0, abs=1e-9) or metric.startswith("Hellinger")
    coords, ve = ce.run_pcoa(ce.compute_distance(np.array([[5, 0, 2, 1], [3, 0, 1, 4], [1, 0, 7, 2]]), metric))
    assert np.isfinite(coords).all()


def test_pearson_with_a_constant_profile_is_not_nan():
    m = np.array([[10, 20, 30, 40], [10, 20, 30, 40], [5, 1, 9, 2]])      # taxon rows; column 0..3 are samples
    D = ce.compute_distance(m, "Pearson (sedaDNA)")
    assert np.isfinite(D).all()
    m2 = np.array([[1, 1, 5], [1, 1, 2]])           # samples 0 and 1 have equal proportions of both taxa (zero variance)
    D2 = ce.compute_distance(m2, "Pearson (sedaDNA)")
    assert np.isfinite(D2).all()
    assert D2[0, 1] == pytest.approx(0.0)           # identical profiles


# ── performance (C8) ─────────────────────────────────────────────────────────────

def _reference_expected_richness(total, counts, d):
    """The pre-1.1.1 per-taxon loop (kept here as the reference for the vectorised version)."""
    if d <= 0:
        return 0.0
    d = min(d, total)
    if d == total:
        return float(len(counts))
    log_base = math.lgamma(total + 1) - math.lgamma(total - d + 1)
    absent = 0.0
    for n_i in counts:
        n_i = int(n_i)
        if total - n_i < d:
            continue
        absent += math.exp(math.lgamma(total - n_i + 1) - math.lgamma(total - n_i - d + 1) - log_base)
    return float(len(counts)) - absent


def test_vectorised_rarefaction_equals_the_reference_loop():
    rng = np.random.default_rng(1)
    col = rng.poisson(rng.gamma(0.5, 20, size=400)).astype(np.int64)
    nz = col[col > 0]
    total = int(col.sum())
    depths = sorted({int(x) for x in np.linspace(0, total, 26)})
    vec = ce._expected_richness_many(total, nz, depths)
    for d, v in zip(depths, vec):
        # the two differ only by float cancellation inside log-gamma at large N (~1e-9 here); far below any plot
        assert v == pytest.approx(_reference_expected_richness(total, nz, d), abs=1e-7)


def test_rarefaction_60_samples_x_10k_taxa_is_fast_and_cached():
    """The audit measured 4.6 s on the GUI thread per redraw for this size (a python loop over taxa x depths)."""
    rng = np.random.default_rng(0)
    big = rng.poisson(3, size=(10_000, 60)).astype(np.int64)
    ce.clear_cache()
    t0 = time.perf_counter()
    curves = ce.rarefaction_curves(big, steps=25)
    first = time.perf_counter() - t0
    t0 = time.perf_counter()
    again = ce.rarefaction_curves(big, steps=25)
    second = time.perf_counter() - t0
    assert len(curves) == 60 and again is curves
    assert first < 2.0, f"first computation took {first:.2f}s"        # generous: the host is shared
    assert second < 0.25, f"cached redraw took {second:.3f}s"


def test_distance_cache_returns_the_same_object_for_the_same_matrix(mat):
    ce.clear_cache()
    a = ce.compute_distance_cached(mat, "Bray-Curtis")
    b = ce.compute_distance_cached(mat.copy(), "Bray-Curtis")
    assert a is b
    c = ce.compute_distance_cached(mat, "Jaccard")
    assert c is not a
    mat2 = mat.copy()
    mat2[0, 0] += 1
    assert ce.compute_distance_cached(mat2, "Bray-Curtis") is not a
