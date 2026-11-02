"""Focused regression tests for RELIC-LCA correctness fixes (second batch).

Covers: the no-orphan guard shared by every composite-authenticity filter mode.
"""
import pytest

from fillet.relic_lca import ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy


# ---------------------------------------------------------------------------
# No-orphan guard for the composite-authenticity filter (all modes)
# ---------------------------------------------------------------------------

def _root_chain_taxonomy():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "131567": Taxon("131567", "1", "cellular root", "cellular organisms"),
        "2": Taxon("2", "131567", "domain", "Bacteria"),
        "1224": Taxon("1224", "2", "phylum", "Pseudomonadota"),
        "10": Taxon("10", "1224", "genus", "GenusX"),
        "11": Taxon("11", "10", "species", "SpeciesX"),
        "12": Taxon("12", "10", "species", "SpeciesY"),
    }
    return Taxonomy(taxa)


def _stacked(taxid, name, rank, prefix, sample="s1", n=10):
    # Every read on one identical interval: minimal breadth -> low composite score.
    return [
        ReadAssignment(f"{prefix}{i}", sample, taxid, name, rank, 0.6, 0.0,
                       "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
                       best_subject_id=f"ACC_{prefix}", best_sstart=100, best_send=149,
                       best_slen=5000)
        for i in range(n)
    ]


def _spread(taxid, name, rank, prefix, sample="s1", n=10):
    # Reads tiled across the reference: broad coverage -> high composite score.
    return [
        ReadAssignment(f"{prefix}{i}", sample, taxid, name, rank, 0.9, 0.0,
                       "assigned", "", 1, 1, taxid, name, 100, 99, 1.0,
                       best_subject_id=f"ACC_{prefix}", best_sstart=i * 500,
                       best_send=i * 500 + 49, best_slen=5000)
        for i in range(n)
    ]


def _root_chain_reads(sample="s1"):
    return (
        _stacked("1", "root", "no rank", f"{sample}r", sample)
        + _stacked("131567", "cellular organisms", "cellular root", f"{sample}c", sample)
        + _stacked("2", "Bacteria", "domain", f"{sample}b", sample)
        + _stacked("12", "SpeciesY", "species", f"{sample}y", sample)
        + _spread("11", "SpeciesX", "species", f"{sample}x", sample)
    )


_MODES = {
    "default": {"min_composite_authenticity": 0.10},
    "hybrid": {"composite_version": "hybrid", "min_composite_authenticity": 0.10,
               "min_composite_authenticity_v2": 0.01},
    "hybrid_above_genus": {"composite_version": "hybrid_above_genus",
                           "min_composite_authenticity": 0.10,
                           "min_composite_authenticity_v2": 0.01},
}
_REASON = {
    "default": "min_composite_authenticity",
    "hybrid": "min_composite_authenticity_hybrid_v1",
    "hybrid_above_genus": "min_composite_authenticity_hybrid_v1",
}


def _run(tax, reads, mode):
    cfg = {"summary": dict(_MODES[mode], windows_rank_promote_threshold=0.0)}
    log: dict = {}
    rows = summarize_assignments(tax, reads, config=cfg, filter_removal_log=log)
    return rows, log


class TestCompositeFilterNoOrphanGuard:
    def test_fixture_scores_straddle_threshold(self):
        tax = _root_chain_taxonomy()
        cfg = {"summary": {"min_composite_authenticity": 0.0, "windows_rank_promote_threshold": 0.0}}
        rows = {r.taxid: r for r in summarize_assignments(tax, _root_chain_reads(), config=cfg)}
        for low in ("1", "131567", "2", "12"):
            assert rows[low].composite_authenticity < 0.10, low
        assert rows["11"].composite_authenticity >= 0.10

    @pytest.mark.parametrize("mode", sorted(_MODES))
    def test_root_restored_and_rest_of_chain_removed(self, mode):
        tax = _root_chain_taxonomy()
        rows, log = _run(tax, _root_chain_reads(), mode)
        taxids = {r.taxid for r in rows}
        # The root has no ancestor row to roll up to, so its removal is cancelled.
        assert "1" in taxids
        assert ("s1", "1") not in log
        # Everything below it still has the root as a surviving ancestor row: exactly one
        # node is restored, the others stay removed under the unchanged reason string.
        for removed in ("131567", "2", "12"):
            assert removed not in taxids, (mode, removed)
            assert log.get(("s1", removed)) == _REASON[mode], (mode, removed)
        assert "11" in taxids
        for r in rows:
            anc = tax.ancestors(r.taxid, include_self=False)
            assert not anc or any(a in taxids for a in anc), (mode, r.taxid)

    def test_default_mode_species_with_surviving_ancestor_still_removed(self):
        tax = _root_chain_taxonomy()
        reads = _stacked("12", "SpeciesY", "species", "y") + _spread("11", "SpeciesX", "species", "x")
        rows, log = _run(tax, reads, "default")
        assert "12" not in {r.taxid for r in rows}
        assert log.get(("s1", "12")) == "min_composite_authenticity"

    def test_default_mode_guard_is_per_sample(self):
        tax = _root_chain_taxonomy()
        # Sample s2's root row scores well (spread reads); sample s1's root is low.
        reads = _root_chain_reads("s1") + _spread("1", "root", "no rank", "s2r", "s2") \
            + _stacked("131567", "cellular organisms", "cellular root", "s2c", "s2")
        rows, log = _run(tax, reads, "default")
        kept = {(r.sample_id, r.taxid) for r in rows}
        assert ("s1", "1") in kept and ("s1", "1") not in log
        assert ("s2", "1") in kept
        assert ("s2", "131567") not in kept
        assert log.get(("s2", "131567")) == "min_composite_authenticity"

    def test_default_mode_no_low_rows_is_unchanged(self):
        tax = _root_chain_taxonomy()
        reads = _spread("11", "SpeciesX", "species", "x")
        rows, log = _run(tax, reads, "default")
        assert "11" in {r.taxid for r in rows}
        assert not any(v == "min_composite_authenticity" for v in log.values())


# ---------------------------------------------------------------------------
# Cross-clade suppression on exact plurality ties
# ---------------------------------------------------------------------------

# Real NCBI lineages (taxid, parent, rank, name) from the current-vintage taxdump.
_TIE_NODES = [
    ("1", "1", "no rank", "root"),
    ("131567", "1", "cellular root", "cellular organisms"),
    ("2759", "131567", "domain", "Eukaryota"),
    ("33154", "2759", "clade", "Opisthokonta"),
    ("33208", "33154", "kingdom", "Metazoa"),
    ("6072", "33208", "clade", "Eumetazoa"),
    ("33213", "6072", "clade", "Bilateria"),
    ("33511", "33213", "clade", "Deuterostomia"),
    ("7711", "33511", "phylum", "Chordata"),
    ("89593", "7711", "subphylum", "Craniata"),
    ("7742", "89593", "clade", "Vertebrata"),
    ("7776", "7742", "clade", "Gnathostomata"),
    ("117570", "7776", "clade", "Teleostomi"),
    ("117571", "117570", "clade", "Euteleostomi"),
    ("8287", "117571", "superclass", "Sarcopterygii"),
    ("1338369", "8287", "clade", "Dipnotetrapodomorpha"),
    ("32523", "1338369", "clade", "Tetrapoda"),
    ("32524", "32523", "clade", "Amniota"),
    ("40674", "32524", "class", "Mammalia"),
    ("32525", "40674", "clade", "Theria"),
    ("9347", "32525", "clade", "Eutheria"),
    ("1437010", "9347", "clade", "Boreoeutheria"),
    ("314145", "1437010", "superorder", "Laurasiatheria"),
    ("91561", "314145", "order", "Artiodactyla"),
    ("9845", "91561", "suborder", "Ruminantia"),
    ("35500", "9845", "infraorder", "Pecora"),
    ("9895", "35500", "family", "Bovidae"),
    ("27592", "9895", "subfamily", "Bovinae"),
    ("9903", "27592", "genus", "Bos"),
    ("9913", "9903", "species", "Bos taurus"),
    ("8457", "32524", "clade", "Sauropsida"),
    ("32561", "8457", "clade", "Sauria"),
    ("1329799", "32561", "clade", "Archelosauria"),
    ("8492", "1329799", "clade", "Archosauria"),
    ("436486", "8492", "clade", "Dinosauria"),
    ("436489", "436486", "clade", "Saurischia"),
    ("436491", "436489", "clade", "Theropoda"),
    ("436492", "436491", "clade", "Coelurosauria"),
    ("8782", "436492", "class", "Aves"),
    ("8825", "8782", "infraclass", "Neognathae"),
    ("1549675", "8825", "superorder", "Galloanserae"),
    ("8976", "1549675", "order", "Galliformes"),
    ("9005", "8976", "family", "Phasianidae"),
    ("9072", "9005", "subfamily", "Phasianinae"),
    ("9030", "9072", "genus", "Gallus"),
    ("9031", "9030", "species", "Gallus gallus"),
    ("314146", "1437010", "superorder", "Euarchontoglires"),
    ("314147", "314146", "clade", "Glires"),
    ("9989", "314147", "order", "Rodentia"),
    ("1963758", "9989", "suborder", "Myomorpha"),
    ("337687", "1963758", "clade", "Muroidea"),
    ("10066", "337687", "family", "Muridae"),
    ("39107", "10066", "subfamily", "Murinae"),
    ("10088", "39107", "genus", "Mus"),
    ("862507", "10088", "subgenus", "Mus"),
    ("10090", "862507", "species", "Mus musculus"),
    ("2", "131567", "domain", "Bacteria"),
    ("3379134", "2", "kingdom", "Pseudomonadati"),
    ("1224", "3379134", "phylum", "Pseudomonadota"),
    ("1236", "1224", "class", "Gammaproteobacteria"),
    ("91347", "1236", "order", "Enterobacterales"),
    ("543", "91347", "family", "Enterobacteriaceae"),
    ("561", "543", "genus", "Escherichia"),
    ("562", "561", "species", "Escherichia coli"),
    ("33554", "314145", "order", "Carnivora"),
    ("379584", "33554", "suborder", "Caniformia"),
    ("9608", "379584", "family", "Canidae"),
    ("9611", "9608", "genus", "Canis"),
    ("9612", "9611", "species", "Canis lupus"),
    # Gamma- vs Betaproteobacteria (conserved-locus all-way tie fixture)
    ("72274", "1236", "order", "Pseudomonadales"),
    ("135621", "72274", "family", "Pseudomonadaceae"),
    ("286", "135621", "genus", "Pseudomonas"),
    ("287", "286", "species", "Pseudomonas aeruginosa"),
    ("135614", "1236", "order", "Lysobacterales"),
    ("32033", "135614", "family", "Lysobacteraceae"),
    ("40323", "32033", "genus", "Stenotrophomonas"),
    ("40324", "40323", "species", "Stenotrophomonas maltophilia"),
    ("28216", "1224", "class", "Betaproteobacteria"),
    ("80840", "28216", "order", "Burkholderiales"),
    ("80864", "80840", "family", "Comamonadaceae"),
    ("80865", "80864", "genus", "Delftia"),
    ("180282", "80865", "species", "Delftia tsuruhatensis"),
    ("558537", "80865", "species", "Delftia lacustris"),
    ("34072", "80864", "genus", "Variovorax"),
    ("207745", "34072", "species", "Variovorax sp. WDL1"),
    ("506", "80840", "family", "Alcaligenaceae"),
    ("222", "506", "genus", "Achromobacter"),
    ("32002", "222", "species", "Achromobacter denitrificans"),
    ("517", "506", "genus", "Bordetella"),
    ("463040", "517", "species", "Bordetella genomosp. 13"),
    ("119060", "80840", "family", "Burkholderiaceae"),
    ("106589", "119060", "genus", "Cupriavidus"),
    ("119219", "106589", "species", "Cupriavidus metallidurans"),
]

_BETA = ["180282", "558537", "207745", "32002", "463040", "119219"]
_GAMMA = ["287", "40324"]


@pytest.fixture(scope="module")
def tie_taxonomy():
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in _TIE_NODES}, root_taxid="1")


def _tie_classifier(tax, symmetric=None, **weights):
    from fillet.config import load_config
    from fillet.relic_lca import RelicLCAClassifier

    cfg = load_config(None)
    if symmetric is not None:
        cfg["weights"]["cross_clade_tie_symmetric"] = symmetric
    cfg["weights"].update(weights)
    return RelicLCAClassifier(tax, cfg)


def _hit(taxid, bits, qlen=45, sstart=1000):
    from fillet.io import Hit

    return Hit(read_id="t", subject_id=f"ACC{taxid}|taxid:{taxid}", taxid=str(taxid),
               bitscore=float(bits), evalue=1e-10, pident=100.0, aln_len=qlen, qstart=1,
               qend=qlen, qlen=qlen, sstart=sstart, send=sstart + qlen - 1, slen=16000,
               sstrand="+")


def _call(clf, hits):
    a = clf.classify_read("t", hits, sample_id="s")
    return a.assigned_name, a.posterior


class TestCrossCladeTieSymmetric:
    @pytest.mark.parametrize("symmetric", [None, True])
    def test_bos_gallus_exact_tie_resolves_to_lca(self, tie_taxonomy, symmetric):
        clf = _tie_classifier(tie_taxonomy, symmetric)
        name, post = _call(clf, [_hit(9913, 100), _hit(9031, 100)])
        assert name == "Amniota"
        assert post == pytest.approx(1.0)

    def test_bos_gallus_exact_tie_legacy_is_confident_mammalia(self, tie_taxonomy):
        clf = _tie_classifier(tie_taxonomy, False)
        name, post = _call(clf, [_hit(9913, 100), _hit(9031, 100)])
        assert name == "Mammalia"
        assert post == pytest.approx(1 / 1.08, abs=1e-3)

    def test_side_no_longer_depends_on_taxid_string_order(self, tie_taxonomy):
        # "9031" > "10090" but "9913" > "9031": the legacy winner flips between these
        # two mammal-vs-bird ties purely on taxid digits.
        on = _tie_classifier(tie_taxonomy, True)
        off = _tie_classifier(tie_taxonomy, False)
        mus = [_hit(9031, 100), _hit(10090, 100)]
        bos = [_hit(9031, 100), _hit(9913, 100)]
        assert _call(on, mus)[0] == _call(on, bos)[0] == "Amniota"
        assert _call(off, mus)[0] != _call(off, bos)[0]

    @pytest.mark.parametrize("mode", ["sum", "max"])
    def test_hit_order_does_not_matter(self, tie_taxonomy, mode):
        clf = _tie_classifier(tie_taxonomy, True, ref_taxid_mode=mode)
        a = [_hit(9913, 100), _hit(9031, 100), _hit(562, 100)]
        b = list(reversed(a))
        assert _call(clf, a) == _call(clf, b)

    def test_tied_refs_keep_factor_one_and_third_taxon_gets_lenient_factor(self, tie_taxonomy):
        clf = _tie_classifier(tie_taxonomy, True)
        # Bos/Gallus tie; Canis (weaker) shares Laurasiatheria with Bos (0.25) but only
        # Amniota with Gallus (0.08): it must get the more lenient of the two.
        hits = [_hit(9913, 100), _hit(9031, 100), _hit(9612, 60)]
        scores, _ = clf._score_hits(hits)
        legacy = _tie_classifier(tie_taxonomy, False)
        legacy_scores, _ = legacy._score_hits(hits)
        # Legacy: Gallus (taxid "9031" < "9913") loses and is suppressed.
        assert scores[1] > legacy_scores[1] * 5
        assert scores[0] == pytest.approx(legacy_scores[0])
        assert scores[2] == pytest.approx(legacy_scores[2])

    @pytest.mark.parametrize("hits_spec", [
        [(9913, 100), (9031, 99)],
        [(9913, 100), (562, 90)],
        [(9913, 100), (9612, 95), (9031, 80)],
        [(9913, 100)],
        [(9913, 100), (9913, 100)],
        [(9031, 100), (9030, 70), (10090, 98)],
    ])
    @pytest.mark.parametrize("mode", ["sum", "max"])
    def test_tie_free_reads_are_byte_identical_to_legacy(self, tie_taxonomy, hits_spec, mode):
        from dataclasses import asdict

        hits = [_hit(t, b, sstart=1000 + 10 * i) for i, (t, b) in enumerate(hits_spec)]
        on = _tie_classifier(tie_taxonomy, True, ref_taxid_mode=mode)
        off = _tie_classifier(tie_taxonomy, False, ref_taxid_mode=mode)
        assert on._score_hits(hits) == off._score_hits(hits)
        assert asdict(on.classify_read("t", hits, sample_id="s")) == asdict(
            off.classify_read("t", hits, sample_id="s"))

    @pytest.mark.parametrize("order", ["beta_first", "gamma_first"])
    def test_all_way_tie_never_resolves_below_tied_lca(self, tie_taxonomy, order):
        # Conserved locus: 6 Beta- and 2 Gammaproteobacteria references with identical
        # hits. Nothing is suppressed, so reference count alone would favour
        # Betaproteobacteria; the call must stay at or above Pseudomonadota.
        taxids = _BETA + _GAMMA if order == "beta_first" else _GAMMA + _BETA
        hits = [_hit(t, 100) for t in taxids]
        clf = _tie_classifier(tie_taxonomy, True)
        a = clf.classify_read("t", hits, sample_id="s")
        assert a.assigned_taxid in tie_taxonomy.ancestors("1224", include_self=True)
        assert "cross-clade tie LCA" in a.reason

    def test_all_way_tie_without_floor_would_follow_reference_count(self, tie_taxonomy):
        # Documents why the floor exists: with the floor bypassed the denser clade wins.
        clf = _tie_classifier(tie_taxonomy, True)
        hits = [_hit(t, 100) for t in _BETA + _GAMMA]
        scores, anc_map = clf._score_hits(hits)
        node_support, total = clf._node_support(hits, scores, anc_map=anc_map)
        assigned, *_ = clf._walk_tree(node_support, total,
                                      diversity_boosts=clf._compute_diversity_boosts(anc_map))
        assert assigned == "28216"

    def test_floor_lets_walk_stop_above_tied_lca(self, tie_taxonomy):
        # Bos/Gallus tie plus a heavier off-lineage fish clade: the walk may stop above
        # Amniota but must never enter the fish branch.
        clf = _tie_classifier(tie_taxonomy, True)
        hits = [_hit(9913, 100), _hit(9031, 100)] + [_hit(8030, 99, sstart=2000 + i) for i in range(6)]
        a = clf.classify_read("t", hits, sample_id="s")
        assert a.assigned_taxid in tie_taxonomy.ancestors("32524", include_self=True)

    def test_one_sided_tie_floors_at_lca_of_all_candidates(self, tie_taxonomy):
        # Six Betaproteobacteria from different families tie just above a weaker
        # Stenotrophomonas hit. The tied set's own LCA (Burkholderiales) would still
        # allow a Betaproteobacteria call; the floor is the LCA of every candidate.
        clf = _tie_classifier(tie_taxonomy, True)
        hits = [_hit(t, 100) for t in _BETA] + [_hit(40324, 98, sstart=2000)]
        tie_out: list = []
        clf._score_hits(hits, tie_out=tie_out)
        assert sorted(tie_out) == sorted(_BETA)
        a = clf.classify_read("t", hits, sample_id="s")
        assert a.assigned_taxid in tie_taxonomy.ancestors("1224", include_self=True)

    def test_same_family_tie_has_no_floor(self, tie_taxonomy):
        # Delftia congeners tie but would never suppress each other: no floor, so the
        # result is byte-identical to the legacy path.
        from dataclasses import asdict

        hits = [_hit(180282, 100), _hit(558537, 100)]
        on = _tie_classifier(tie_taxonomy, True)
        off = _tie_classifier(tie_taxonomy, False)
        assert asdict(on.classify_read("t", hits, sample_id="s")) == asdict(
            off.classify_read("t", hits, sample_id="s"))

    def test_knob_off_all_way_tie_matches_legacy_string_winner(self, tie_taxonomy):
        clf = _tie_classifier(tie_taxonomy, False)
        tie_out: list = []
        clf._score_hits([_hit(t, 100) for t in _BETA + _GAMMA], tie_out=tie_out)
        assert tie_out == []
        a = clf.classify_read("t", [_hit(t, 100) for t in _BETA + _GAMMA], sample_id="s")
        assert "cross-clade tie" not in a.reason


# ---------------------------------------------------------------------------
# Regional prior: malformed weight cells are neutral, never a boost
# ---------------------------------------------------------------------------

def _regional_prior_for(row):
    from fillet.config import load_config
    from fillet.io import Hit
    from fillet.relic_lca import RelicLCAClassifier

    tax = Taxonomy({
        "1": Taxon("1", "1", "no rank", "root"),
        "5": Taxon("5", "1", "genus", "Bison"),
        "9": Taxon("9", "5", "species", "Bison bison"),
    })
    clf = RelicLCAClassifier(tax, load_config(None), regional_taxa={"9": row})
    h = Hit(read_id="r", subject_id="s", taxid="9", bitscore=100.0, evalue=1e-5,
            pident=95.0, aln_len=10)
    return clf._regional_prior(h)


_DECOY = "implausible_decoy_congener"


class TestRegionalPriorFailSafe:
    @pytest.mark.parametrize("row", [
        {"weight": ""},
        {"weight": "   "},
        {"name": "Bison bison"},
        {"weight": "1,25x"},
        {"weight": "inf"},
        {"weight": "-inf"},
        {"weight": "nan"},
        {"weight": None},
    ], ids=["blank", "whitespace", "missing_column", "typo", "inf", "neg_inf", "nan", "none"])
    def test_malformed_weight_is_neutral(self, row):
        assert _regional_prior_for(row) == 1.0

    @pytest.mark.parametrize("row", [
        {"weight": "", "plausibility_category": _DECOY},
        {"plausibility_category": _DECOY},
        {"weight": "junk", "plausibility_category": _DECOY},
        {"weight": "1.5", "plausibility_category": _DECOY},
        {"weight": "1.25", "category": "Implausible_range"},
    ], ids=["blank", "missing_column", "typo", "explicit_boost", "category_column"])
    def test_implausible_row_is_never_boosted(self, row):
        assert _regional_prior_for(row) <= 1.0

    def test_implausible_row_keeps_its_downweight(self):
        assert _regional_prior_for({"weight": "0.35", "plausibility_category": _DECOY}) == pytest.approx(0.35)

    @pytest.mark.parametrize("row,expected", [
        ({"weight": "1.25"}, 1.25),
        ({"weight": " 1.5 "}, 1.5),
        ({"weight": "0"}, 0.05),
        ({"weight": "", "prior": "0.8"}, 0.8),
        ({"regional_weight": "1.1"}, 1.1),
        ({"weight": "1.25", "plausibility_category": "confirmed_fossil"}, 1.25),
    ])
    def test_valid_weights_unchanged(self, row, expected):
        assert _regional_prior_for(row) == pytest.approx(expected)


# ---------------------------------------------------------------------------
# Cross-clade tie floor survives EM re-classification
# ---------------------------------------------------------------------------

def _tie_em_groups(tie_taxonomy, n_background=40, background_taxid="180282"):
    groups = []
    for i in range(n_background):
        h = _hit(background_taxid, 100, sstart=1000 + 50 * i)
        h.read_id = f"bg{i}"
        groups.append((f"bg{i}", [h]))
    tie = [_hit(t, 100) for t in _BETA + _GAMMA]
    for h in tie:
        h.read_id = "tie"
    groups.append(("tie", tie))
    return groups


class TestCrossCladeTieFloorUnderEm:
    @pytest.mark.parametrize("em_iterations", [0, 1, 2])
    @pytest.mark.parametrize("bayes", [False, True])
    def test_floor_not_broken_by_em_lineage_prior(self, tie_taxonomy, em_iterations, bayes):
        # 40 Delftia background reads give the Beta side strong EM lineage support;
        # the all-way tie read must stay floored at Pseudomonadota through EM.
        from fillet.config import load_config
        from fillet.relic_lca import RelicLCAClassifier
        from fillet.relic_lca_bayes import BayesianRelicLCAClassifier

        cfg = load_config(None)
        clf = (BayesianRelicLCAClassifier(tie_taxonomy, cfg, dirichlet_alpha=0.5) if bayes
               else RelicLCAClassifier(tie_taxonomy, cfg))
        out = clf.classify_groups_with_em(iter(_tie_em_groups(tie_taxonomy)), sample_id="s",
                                          em_iterations=em_iterations)
        assert out[-1].assigned_taxid in tie_taxonomy.ancestors("1224", include_self=True)

    def test_knob_off_em_matches_legacy(self, tie_taxonomy):
        from fillet.config import load_config
        from fillet.relic_lca import RelicLCAClassifier

        cfg = load_config(None)
        cfg["weights"]["cross_clade_tie_symmetric"] = False
        out = RelicLCAClassifier(tie_taxonomy, cfg).classify_groups_with_em(
            iter(_tie_em_groups(tie_taxonomy)), sample_id="s", em_iterations=1)
        assert out[-1].assigned_taxid == "28216"


# ---------------------------------------------------------------------------
# Bayesian EM variant: re-classification buffer keyed by stream ordinal
# ---------------------------------------------------------------------------

def _bayes_em_run(groups, em_iterations=2):
    from fillet.config import load_config
    from fillet.relic_lca_bayes import BayesianRelicLCAClassifier
    from test_relic_lca_correctness_fixes import _real_style_taxonomy

    clf = BayesianRelicLCAClassifier(_real_style_taxonomy(), load_config(None), dirichlet_alpha=0.5)
    return clf.classify_groups_with_em(iter(groups), sample_id="s1", em_iterations=em_iterations)


class TestBayesEmReadIdCollision:
    @pytest.mark.parametrize("confident_first", [True, False])
    def test_confident_read_unaffected_by_colliding_ambiguous_read(self, confident_first):
        from test_relic_lca_correctness_fixes import (
            _background, _confident_bos, _conflicted_carnivore, _key_fields,
        )
        alone = _bayes_em_run(_background() + [_confident_bos("dup")])[-1]
        pair = [_confident_bos("dup"), _conflicted_carnivore("dup")]
        if not confident_first:
            pair.reverse()
        out = _bayes_em_run(_background() + pair)
        confident = out[-2] if confident_first else out[-1]
        assert confident.assigned_taxid == "9913"
        assert _key_fields(confident) == _key_fields(alone)
        assert confident.best_hit_taxid == alone.best_hit_taxid

    @pytest.mark.parametrize("confident_first", [True, False])
    def test_colliding_ids_match_unique_id_run(self, confident_first):
        from test_relic_lca_correctness_fixes import (
            _background, _confident_bos, _conflicted_carnivore, _key_fields,
        )

        def pair(a_id, b_id):
            p = [_confident_bos(a_id), _conflicted_carnivore(b_id)]
            return p if confident_first else p[::-1]

        collided = _bayes_em_run(_background() + pair("dup", "dup"))
        unique = _bayes_em_run(_background() + pair("dup_a", "dup_b"))
        assert [_key_fields(a) for a in collided] == [_key_fields(a) for a in unique]


# ---------------------------------------------------------------------------
# Attributed damage peak: evidence floor + re-test at the inheriting node's alpha
# ---------------------------------------------------------------------------

def _peak_taxonomy():
    return Taxonomy({
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "family", "Famidae"),
        "3": Taxon("3", "2", "genus", "Damagus"),
        "4": Taxon("4", "3", "species", "Damagus antiquus"),
        "5": Taxon("5", "2", "genus", "Cleanus"),
        "6": Taxon("6", "5", "species", "Cleanus modernus"),
    })


def _dmg_read(rid, taxid, name, ct_count, ct_denom, sstart):
    return ReadAssignment(
        rid, "s1", taxid, name, "species", 0.9, 0.1, "assigned", "", 2, 2,
        taxid, name, 200.0, 99.0, 1.0,
        best_subject_id=f"ACC{taxid}", best_sstart=sstart, best_send=sstart + 49, best_slen=50000,
        damage_ct_5p=ct_count / ct_denom if ct_denom else 0.0, damage_ga_3p=0.0,
        damage_score=0.0, damage_computable=True,
        damage_ct_denom=ct_denom, damage_ga_denom=0,
        damage_ct_count=ct_count, damage_ga_count=0,
    )


def _peak_rows(reads):
    from fillet.config import load_config

    cfg = load_config(None)
    cfg["summary"]["min_direct_reads_for_output"] = 1
    return {r.taxid: r for r in summarize_assignments(_peak_taxonomy(), reads, config=cfg)}


class TestDamagePeakEvidenceFloorAndRetest:
    def test_thin_terminus_is_not_a_saturated_peak(self):
        # 2/2 C->T clears alpha (p=0.0004 vs background 0.02) but is only two
        # observations: below the evidence floor, so no 1.0 peak anywhere.
        rows = _peak_rows([_dmg_read("t1", "4", "Damagus antiquus", 1, 1, 100),
                           _dmg_read("t2", "4", "Damagus antiquus", 1, 1, 900)])
        for taxid in ("4", "3", "2"):
            assert rows[taxid].max_terminus_ct_5p == 0.0, taxid
            assert rows[taxid].damage_peak_source_taxid == "", taxid

    def _marginal_plus_sibling(self, damaged_count):
        # Species 4: 4 reads, 20 C->T observations, `damaged_count` damaged.
        # Species 6 (sibling genus): 4 undamaged reads, so family 2 has two
        # equal children (d2 ~ 2, Sidak alpha ~ 0.005) while genus 3 has one.
        reads = []
        for i in range(4):
            reads.append(_dmg_read(f"d{i}", "4", "Damagus antiquus",
                                   (damaged_count // 4) + (1 if i < damaged_count % 4 else 0),
                                   5, 100 + 600 * i))
            reads.append(_dmg_read(f"c{i}", "6", "Cleanus modernus", 0, 0, 100 + 600 * i))
        return _peak_rows(reads)

    def test_child_peak_not_inherited_where_it_fails_parent_alpha(self):
        # 3/20 vs background 0.02: p ~ 0.0071 -- passes alpha 0.01 at the species
        # and its single-child genus, fails the family's ~0.005.
        rows = self._marginal_plus_sibling(3)
        assert rows["2"].damage_breadth_d2 > 1.5
        assert rows["4"].max_terminus_ct_5p == pytest.approx(0.15)
        assert rows["3"].max_terminus_ct_5p == pytest.approx(0.15)
        assert rows["2"].max_terminus_ct_5p == 0.0
        assert rows["2"].damage_peak_source_taxid == ""

    def test_strong_peak_still_propagates(self):
        rows = self._marginal_plus_sibling(16)
        for taxid in ("4", "3", "2"):
            assert rows[taxid].max_terminus_ct_5p == pytest.approx(0.8), taxid
            assert rows[taxid].damage_peak_source_taxid != "", taxid
