"""Focused regression tests for RELIC-LCA correctness fixes.

Covers: the exact binomial damage p-value (with and without scipy), the NCBI
rank vocabulary used by rank-level comparisons (domain/realm/cellular root),
and EM re-classification of reads that share a read_id.
"""
import builtins
import math

import pytest

from fillet import relic_lca
from fillet.relic_lca import _binomial_upper_tail, _exact_damage_pvalue


# ---------------------------------------------------------------------------
# Exact binomial damage p-value
# ---------------------------------------------------------------------------

def _block_scipy_import(monkeypatch):
    real_import = builtins.__import__

    def _fake_import(name, *args, **kwargs):
        if name == "scipy" or name.startswith("scipy."):
            raise ImportError("scipy blocked for test")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _fake_import)


_PVALUE_GRID = [
    (count, denom, p0)
    for denom in (1, 2, 3, 5, 10, 37, 200, 5000, 250000)
    for p0 in (1e-9, 1e-4, 0.002, 0.02, 0.1, 0.35, 0.5, 0.9, 0.999)
    for count in sorted({
        -1, 0, 1, 2, 3, denom // 4, denom // 2, int(denom * p0),
        int(denom * p0) + 1, int(denom * p0) + 5, denom - 1, denom, denom + 1,
    })
]


class TestBinomialUpperTail:
    def test_matches_scipy_on_grid(self):
        binom = pytest.importorskip("scipy.stats").binom
        for count, denom, p0 in _PVALUE_GRID:
            expected = float(binom.sf(count - 1, denom, p0))
            got = _binomial_upper_tail(count, denom, p0)
            if expected < 1e-300:
                assert got < 1e-290, (count, denom, p0, got, expected)
            else:
                assert got == pytest.approx(expected, rel=1e-9, abs=0.0), (
                    count, denom, p0, got, expected,
                )

    @pytest.mark.parametrize("count,denom,p0,exact", [
        (1, 1, 0.02, 0.02),
        (2, 3, 0.02, 3 * 0.02 ** 2 * 0.98 + 0.02 ** 3),
        (5, 5, 0.02, 0.02 ** 5),
    ])
    def test_small_denominator_examples_are_exact(self, count, denom, p0, exact):
        assert _binomial_upper_tail(count, denom, p0) == pytest.approx(exact, rel=1e-12)

    def test_edge_cases_mirror_scipy_sf(self):
        assert _binomial_upper_tail(0, 5, 0.3) == 1.0
        assert _binomial_upper_tail(-3, 5, 0.3) == 1.0
        assert _binomial_upper_tail(6, 5, 0.3) == 0.0
        assert _binomial_upper_tail(1, 5, 0.0) == 0.0
        assert _binomial_upper_tail(0, 5, 0.0) == 1.0
        assert _binomial_upper_tail(5, 5, 1.0) == 1.0
        assert _binomial_upper_tail(6, 5, 1.0) == 0.0
        assert math.isnan(_binomial_upper_tail(1, 5, 1.5))
        assert math.isnan(_binomial_upper_tail(1, 5, -0.1))
        assert math.isnan(_binomial_upper_tail(1, 5, float("nan")))

    def test_large_denominator_tiny_p0_is_finite_and_monotone(self):
        prev = 1.0
        for count in range(0, 40):
            v = _binomial_upper_tail(count, 10_000_000, 1e-6)
            assert 0.0 <= v <= prev
            prev = v


class TestExactDamagePvalueFallback:
    def test_fallback_used_when_scipy_missing(self, monkeypatch):
        _block_scipy_import(monkeypatch)
        # A normal approximation gives ~3e-4 here; the exact tail is p0 itself.
        assert _exact_damage_pvalue(1, 1, 0.02) == pytest.approx(0.02, rel=1e-12)
        assert _exact_damage_pvalue(5, 5, 0.02) == pytest.approx(0.02 ** 5, rel=1e-12)
        assert _exact_damage_pvalue(3, 0, 0.02) == 1.0

    def test_fallback_matches_scipy_path(self, monkeypatch):
        binom = pytest.importorskip("scipy.stats").binom
        expected = [float(binom.sf(c - 1, d, p)) for c, d, p in _PVALUE_GRID if d > 0]
        _block_scipy_import(monkeypatch)
        got = [_exact_damage_pvalue(c, d, p) for c, d, p in _PVALUE_GRID if d > 0]
        for (c, d, p), e, g in zip([x for x in _PVALUE_GRID if x[1] > 0], expected, got):
            if e < 1e-300:
                assert g < 1e-290
            else:
                assert g == pytest.approx(e, rel=1e-9, abs=0.0), (c, d, p)

    def test_non_import_errors_are_not_swallowed(self, monkeypatch):
        pytest.importorskip("scipy.stats")
        import scipy.stats

        class _Boom:
            @staticmethod
            def sf(*_a, **_k):
                raise RuntimeError("real failure")

        monkeypatch.setattr(scipy.stats, "binom", _Boom)
        with pytest.raises(RuntimeError):
            _exact_damage_pvalue(1, 1, 0.02)

    def test_scipy_path_unchanged(self):
        binom = pytest.importorskip("scipy.stats").binom
        for count, denom, p0 in _PVALUE_GRID:
            if denom <= 0:
                continue
            assert _exact_damage_pvalue(count, denom, p0) == float(
                binom.sf(count - 1, denom, p0)
            )


# ---------------------------------------------------------------------------
# NCBI rank vocabulary (domain / realm / cellular root / acellular root)
# ---------------------------------------------------------------------------

# Real NCBI taxids and current-taxdump rank strings.
_REAL_STYLE_NODES = [
    ("1", "1", "no rank", "root"),
    ("131567", "1", "cellular root", "cellular organisms"),
    ("2", "131567", "domain", "Bacteria"),
    ("48479", "2", "no rank", "environmental samples"),
    ("77133", "48479", "species", "uncultured bacterium"),
    ("2759", "131567", "domain", "Eukaryota"),
    ("33154", "2759", "clade", "Opisthokonta"),
    ("4751", "33154", "kingdom", "Fungi"),
    ("4890", "4751", "phylum", "Ascomycota"),
    ("5052", "4890", "genus", "Aspergillus"),
    ("5062", "5052", "species", "Aspergillus oryzae"),
    ("33208", "33154", "kingdom", "Metazoa"),
    ("7711", "33208", "phylum", "Chordata"),
    ("89593", "7711", "subphylum", "Craniata"),
    ("7742", "89593", "clade", "Vertebrata"),
    ("7898", "7742", "class", "Actinopteri"),
    ("8028", "7898", "genus", "Salmo"),
    ("8030", "8028", "species", "Salmo salar"),
    ("40674", "7742", "class", "Mammalia"),
    ("32525", "40674", "clade", "Theria"),
    ("9347", "32525", "clade", "Eutheria"),
    ("1437010", "9347", "clade", "Boreoeutheria"),
    ("314146", "1437010", "superorder", "Euarchontoglires"),
    ("9443", "314146", "order", "Primates"),
    ("9604", "9443", "family", "Hominidae"),
    ("9605", "9604", "genus", "Homo"),
    ("9606", "9605", "species", "Homo sapiens"),
    ("314145", "1437010", "superorder", "Laurasiatheria"),
    ("33554", "314145", "order", "Carnivora"),
    ("9608", "33554", "family", "Canidae"),
    ("9611", "9608", "genus", "Canis"),
    ("9612", "9611", "species", "Canis lupus"),
    ("9681", "33554", "family", "Felidae"),
    ("9682", "9681", "genus", "Felis"),
    ("9685", "9682", "species", "Felis catus"),
    ("9632", "33554", "family", "Ursidae"),
    ("9639", "9632", "genus", "Ursus"),
    ("9644", "9639", "species", "Ursus arctos"),
    ("91561", "314145", "order", "Artiodactyla"),
    ("9895", "91561", "family", "Bovidae"),
    ("27592", "9895", "subfamily", "Bovinae"),
    ("35500", "27592", "tribe", "Bovini"),
    ("9903", "35500", "genus", "Bos"),
    ("9913", "9903", "species", "Bos taurus"),
    ("9902", "35500", "genus", "Bison"),
    ("9901", "9902", "species", "Bison bison"),
    ("10239", "1", "acellular root", "Viruses"),
    ("2559587", "10239", "realm", "Riboviria"),
    ("11308", "2559587", "species", "Some riboviria virus"),
    ("12908", "1", "no rank", "unclassified sequences"),
    ("28384", "1", "no rank", "other sequences"),
]

_BROAD_NODES = ["1", "131567", "2", "2759", "10239", "2559587", "12908", "28384"]


def _real_style_taxonomy():
    from fillet.taxonomy import Taxon, Taxonomy

    taxa = {t: Taxon(t, p, r, n) for t, p, r, n in _REAL_STYLE_NODES}
    return Taxonomy(taxa, root_taxid="1")


_REAL_TAXDUMP = "/path/to/data/Working/databases/ncbi-nt-aDNA/taxdb/2026-06-11/nodes.dmp"


@pytest.fixture(scope="module")
def real_taxdump_taxonomy():
    """Taxonomy restricted to the lineages of a few taxids, built from the real
    current-vintage nodes.dmp (skipped when that taxdump is not mounted)."""
    import os
    from fillet.taxonomy import Taxon, Taxonomy

    if not os.path.exists(_REAL_TAXDUMP):
        pytest.skip("real NCBI taxdump not available")
    rank, parent = {}, {}
    with open(_REAL_TAXDUMP, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split("\t|\t")
            rank[parts[0]] = parts[2]
            parent[parts[0]] = parts[1]
    wanted = ["9606", "9644", "9913", "9901", "8030", "77133", "12908", "28384",
              "10239", "2559587", "2", "2759", "131567"]
    taxa = {}
    for t in wanted:
        cur = t
        while cur not in taxa:
            taxa[cur] = Taxon(cur, parent[cur], rank[cur], cur)
            if parent[cur] == cur:
                break
            cur = parent[cur]
    return Taxonomy(taxa, root_taxid="1")


def _assignment(taxid, tax):
    from fillet.relic_lca import ReadAssignment

    return ReadAssignment(
        read_id="r1", sample_id="s1",
        assigned_taxid=taxid, assigned_name=tax.name(taxid), assigned_rank=tax.rank(taxid),
        posterior=1.0, entropy=0.0, status="assigned", reason="ok",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=tax.name(taxid),
        best_bitscore=100.0, best_pident=95.0, best_qcov=1.0,
    )


def _seg_hit(taxid, qstart, qend, bitscore=100.0):
    from fillet.io import Hit

    return Hit(read_id="r1", subject_id=f"ref_{taxid}", taxid=taxid,
               bitscore=bitscore, evalue=1e-20, pident=95.0, aln_len=qend - qstart + 1,
               qstart=qstart, qend=qend)


class TestRankVocabulary:
    def test_rank_table_has_current_ncbi_top_level_ranks(self):
        from fillet.builddb import _RANK_LEVEL as BUILDDB_LEVEL
        from fillet.relic_lca import _RANK_LEVEL

        for r in ("superkingdom", "domain", "realm", "subrealm", "cellular root", "acellular root"):
            assert _RANK_LEVEL[r] == BUILDDB_LEVEL[r]

    def test_cross_clade_factor_unchanged_for_new_top_levels(self):
        from fillet.relic_lca import RelicLCAClassifier, _RANK_LEVEL

        for graduated in (True, False):
            clf = RelicLCAClassifier(_real_style_taxonomy(), {"weights": {"cross_clade_graduated": graduated}})
            for r in ("domain", "realm", "subrealm", "cellular root", "acellular root"):
                assert clf._graduated_cross_clade_factor(_RANK_LEVEL[r]) == clf._graduated_cross_clade_factor(99)

    def test_genus_and_family_buckets_ignore_new_top_level_ranks(self):
        from fillet.relic_lca import RelicLCAClassifier

        clf = RelicLCAClassifier(_real_style_taxonomy(), {})
        # Domain-/realm-direct taxa keep their own bucket, as before these ranks were levelled.
        assert clf._genus_ancestor("77133") == "77133"
        assert clf._family_ancestor("77133") == "77133"
        assert clf._genus_ancestor("11308") == "11308"
        assert clf._genus_ancestor("9913") == "9903"
        assert clf._family_ancestor("9913") == "9895"

    def test_em_ceiling_walk_ignores_new_top_level_ranks(self):
        from fillet.config import load_config
        from fillet.relic_lca import RelicLCAClassifier

        clf = RelicLCAClassifier(_real_style_taxonomy(), load_config(None))
        assert clf._em_lineage_prior_ceiling_level is not None  # on in the shipped config
        assert clf._ceiling_bounded_ancestors("77133") == ["77133", "48479", "2", "131567", "1"]
        assert clf._ceiling_bounded_ancestors("9913") == ["9913", "9903"]


@pytest.mark.parametrize("taxonomy_kind", ["synthetic", "real"])
class TestRankCapTopLevels:
    def _tax(self, taxonomy_kind, request):
        if taxonomy_kind == "real":
            return request.getfixturevalue("real_taxdump_taxonomy")
        return _real_style_taxonomy()

    def test_broad_nodes_demoted_when_cap_enabled(self, taxonomy_kind, request):
        from fillet.relic_lca import RelicLCAClassifier, _RANK_LEVEL

        tax = self._tax(taxonomy_kind, request)
        clf = RelicLCAClassifier(tax, {"assignment": {"max_assignment_rank_level": _RANK_LEVEL["kingdom"]}})
        out = clf._apply_rank_cap([_assignment(t, tax) for t in _BROAD_NODES])
        for t, a in zip(_BROAD_NODES, out):
            assert a.assigned_taxid == "0", (t, tax.rank(t))
            assert "rank_cap" in a.status

    def test_species_and_clade_below_cap_kept(self, taxonomy_kind, request):
        from fillet.relic_lca import RelicLCAClassifier, _RANK_LEVEL

        tax = self._tax(taxonomy_kind, request)
        clf = RelicLCAClassifier(tax, {"assignment": {"max_assignment_rank_level": _RANK_LEVEL["kingdom"]}})
        kept = ["9606", "8030"]
        if taxonomy_kind == "synthetic":
            kept.append("1437010")  # clade -> resolves to Mammalia (class)
        out = clf._apply_rank_cap([_assignment(t, tax) for t in kept])
        assert [a.assigned_taxid for a in out] == kept

    def test_cap_disabled_is_noop(self, taxonomy_kind, request):
        from fillet.relic_lca import RelicLCAClassifier

        tax = self._tax(taxonomy_kind, request)
        clf = RelicLCAClassifier(tax, {})
        inp = [_assignment(t, tax) for t in _BROAD_NODES]
        assert clf._apply_rank_cap(inp) == inp


@pytest.mark.parametrize("taxonomy_kind", ["synthetic", "real"])
class TestChimeraDiscordance:
    def _clf(self, taxonomy_kind, request):
        from fillet.relic_lca import RelicLCAClassifier

        if taxonomy_kind == "real":
            tax = request.getfixturevalue("real_taxdump_taxonomy")
        else:
            tax = _real_style_taxonomy()
        return RelicLCAClassifier(tax, {})

    def test_human_bear_unranked_lca_is_detected(self, taxonomy_kind, request):
        clf = self._clf(taxonomy_kind, request)
        tag = clf._detect_chimeric_segments([_seg_hit("9606", 1, 30), _seg_hit("9644", 35, 65, 95.0)])
        assert tag is not None and tag.startswith("chimeric_segments:")
        assert tag.endswith("@class")  # Boreoeutheria (clade) resolves to Mammalia

    def test_human_fish_resolves_through_vertebrata(self, taxonomy_kind, request):
        clf = self._clf(taxonomy_kind, request)
        tag = clf._detect_chimeric_segments([_seg_hit("9606", 1, 30), _seg_hit("8030", 35, 65, 95.0)])
        assert tag is not None and tag.endswith("@subphylum")

    def test_cross_domain_and_root_lca_detected(self, taxonomy_kind, request):
        clf = self._clf(taxonomy_kind, request)
        tag_dom = clf._detect_chimeric_segments([_seg_hit("9606", 1, 30), _seg_hit("77133", 35, 65, 95.0)])
        assert tag_dom is not None and tag_dom.endswith("@cellular root")
        tag_root = clf._detect_chimeric_segments([_seg_hit("9606", 1, 30), _seg_hit("2559587", 35, 65, 95.0)])
        assert tag_root is not None and tag_root.endswith("@no rank")

    def test_tribe_lca_is_not_lifted_to_family(self, taxonomy_kind, request):
        clf = self._clf(taxonomy_kind, request)
        assert clf._detect_chimeric_segments([_seg_hit("9913", 1, 30), _seg_hit("9901", 35, 65, 95.0)]) is None


def _lift_classifier(tax, max_lca_level=20):
    from fillet.config import load_config
    from fillet.relic_lca import RelicLCAClassifier

    cfg = load_config(None)
    cfg.setdefault("assignment", {})["min_em_coherence_fraction"] = 0.05
    cfg["assignment"]["em_coherence_max_lca_level"] = max_lca_level
    return RelicLCAClassifier(tax, cfg)


def _single_hit_group(read_id, taxid, bitscore=200.0):
    from fillet.io import Hit

    return (read_id, [Hit(read_id=read_id, subject_id=f"acc_{taxid}", taxid=taxid,
                          bitscore=bitscore, evalue=1e-20, pident=99.0, aln_len=60,
                          qstart=1, qend=60, qlen=60, qcov=1.0)])


class TestCoherenceLiftTopLevels:
    @pytest.mark.parametrize("minor_taxid", ["5062", "11308"])
    def test_lift_never_assigns_root(self, minor_taxid):
        """Fungus vs human (LCA Opisthokonta -> Eukaryota) and virus vs human
        (LCA root) are both too broad: demoted, never lifted to taxid 1."""
        tax = _real_style_taxonomy()
        clf = _lift_classifier(tax)
        groups = [_single_hit_group(f"h{i}", "9606", 200.0 - i * 0.1) for i in range(60)]
        groups.append(_single_hit_group("minor", minor_taxid))
        out = clf.classify_groups_with_em(iter(groups), sample_id="s1", em_iterations=2)
        minor = next(a for a in out if a.read_id == "minor")
        assert minor.assigned_taxid == "0", (minor.assigned_taxid, minor.assigned_rank, minor.status)
        assert "lca_too_broad" in minor.status

    def test_lift_to_ranked_lca_still_works(self):
        tax = _real_style_taxonomy()
        clf = _lift_classifier(tax, max_lca_level=27)
        groups = [_single_hit_group(f"h{i}", "9606", 200.0 - i * 0.1) for i in range(60)]
        groups.append(_single_hit_group("minor", "9644"))
        out = clf.classify_groups_with_em(iter(groups), sample_id="s1", em_iterations=2)
        minor = next(a for a in out if a.read_id == "minor")
        assert minor.assigned_taxid == "40674"
        assert minor.assigned_rank == "class"

    @pytest.mark.parametrize("minor_taxid", ["5062", "11308"])
    def test_lifted_rank_label_matches_node_when_guard_disabled(self, minor_taxid):
        tax = _real_style_taxonomy()
        clf = _lift_classifier(tax, max_lca_level=0)
        groups = [_single_hit_group(f"h{i}", "9606", 200.0 - i * 0.1) for i in range(60)]
        groups.append(_single_hit_group("minor", minor_taxid))
        out = clf.classify_groups_with_em(iter(groups), sample_id="s1", em_iterations=2)
        minor = next(a for a in out if a.read_id == "minor")
        assert minor.assigned_rank == tax.rank(minor.assigned_taxid)


# ---------------------------------------------------------------------------
# EM re-classification with colliding read_ids
# ---------------------------------------------------------------------------

def _hit(read_id, taxid, bitscore, idx=0):
    from fillet.io import Hit

    return Hit(read_id=read_id, subject_id=f"acc_{taxid}_{idx}", taxid=taxid,
               bitscore=bitscore, evalue=1e-20, pident=99.0, aln_len=60,
               qstart=1, qend=60, qlen=60, qcov=1.0)


def _confident_bos(read_id):
    return (read_id, [_hit(read_id, "9913", 120.0, 0), _hit(read_id, "9913", 119.0, 1)])


def _conflicted_carnivore(read_id):
    return (read_id, [_hit(read_id, "9612", 110.0), _hit(read_id, "9685", 110.0)])


def _background(n=30):
    return [_confident_bos(f"bg{i}") for i in range(n)]


def _em_run(groups, em_iterations=2):
    from fillet.config import load_config
    from fillet.relic_lca import RelicLCAClassifier

    clf = RelicLCAClassifier(_real_style_taxonomy(), load_config(None))
    return clf.classify_groups_with_em(iter(groups), sample_id="s1", em_iterations=em_iterations)


def _key_fields(a):
    return (a.assigned_taxid, a.assigned_rank, a.posterior, a.best_hit_taxid, a.em_refined, a.status)


class TestEmReadIdCollision:
    def test_fixture_reads_are_confident_and_ambiguous(self):
        out = _em_run(_background() + [_confident_bos("solo_bos"), _conflicted_carnivore("solo_carn")], em_iterations=0)
        bos, carn = out[-2], out[-1]
        assert bos.assigned_taxid == "9913" and bos.posterior >= 0.9
        assert carn.assigned_taxid != "0"
        assert carn.posterior < 0.9 or "conflicted" in carn.status

    @pytest.mark.parametrize("confident_first", [True, False])
    def test_confident_read_unaffected_by_colliding_ambiguous_read(self, confident_first):
        alone = _em_run(_background() + [_confident_bos("dup")])[-1]
        pair = [_confident_bos("dup"), _conflicted_carnivore("dup")]
        if not confident_first:
            pair.reverse()
        out = _em_run(_background() + pair)
        confident = out[-2] if confident_first else out[-1]
        assert confident.assigned_taxid == "9913"
        assert _key_fields(confident) == _key_fields(alone)
        assert confident.best_hit_taxid == alone.best_hit_taxid
        assert confident.em_refined == alone.em_refined

    @pytest.mark.parametrize("confident_first", [True, False])
    def test_colliding_ids_match_unique_id_run(self, confident_first):
        def pair(a_id, b_id):
            p = [_confident_bos(a_id), _conflicted_carnivore(b_id)]
            return p if confident_first else p[::-1]

        collided = _em_run(_background() + pair("dup", "dup"))
        unique = _em_run(_background() + pair("dup_a", "dup_b"))
        assert [_key_fields(a) for a in collided] == [_key_fields(a) for a in unique]
