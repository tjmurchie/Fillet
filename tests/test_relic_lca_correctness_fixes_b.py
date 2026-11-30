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
    # The v1-only gate (composite_version "1"), the default before hybrid_above_genus.
    "default": {"composite_version": "1", "min_composite_authenticity": 0.10},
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
        cfg = {"summary": {"composite_version": "1", "min_composite_authenticity": 0.0,
                           "windows_rank_promote_threshold": 0.0}}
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
    if symmetric is False:
        # legacy-behaviour tests: also switch off the above-genus outside-best-hit lift (default 0.0),
        # which would otherwise raise the legacy confident Mammalia call to Amniota
        cfg["assignment"]["outside_best_hit_floor_above_genus_min_score_margin"] = -1.0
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

    def test_bos_ecoli_tie_without_class_diversity_boost(self, tie_taxonomy):
        on = _tie_classifier(tie_taxonomy, True, hit_diversity_alpha=0.0)
        off = _tie_classifier(tie_taxonomy, False, hit_diversity_alpha=0.0)
        hits = [_hit(9913, 100), _hit(562, 100)]
        assert _call(off, hits) == ("Bos taurus", pytest.approx(1 / 1.02, abs=1e-3))
        # A cross-domain tie floors at cellular organisms, which is then reported
        # as unclassified (lca_too_broad) by default ...
        a = on.classify_read("t", hits, sample_id="s")
        assert a.assigned_taxid == "0"
        assert "lca_too_broad" in a.status
        # ... or kept as the floor node when that demotion is switched off.
        keep = _tie_classifier(tie_taxonomy, True, hit_diversity_alpha=0.0)
        keep._cross_clade_tie_broad_unclassified = False
        name, post = _call(keep, hits)
        assert name == "cellular organisms"
        assert post == pytest.approx(1.0)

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
        cfg["assignment"]["outside_best_hit_floor_above_genus_min_score_margin"] = -1.0  # legacy behaviour (shared margin)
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


# ---------------------------------------------------------------------------
# Package B assignment knobs (default off) + walk tolerance + broad tie demotion
# ---------------------------------------------------------------------------

def _sedge_taxonomy():
    nodes = [
        ("1", "1", "no rank", "root"),
        ("131567", "1", "cellular root", "cellular organisms"),
        ("2759", "131567", "domain", "Eukaryota"),
        ("33090", "2759", "kingdom", "Viridiplantae"),
        ("4447", "33090", "order", "Poales"),
        ("4609", "4447", "family", "Cyperaceae"),
        ("421234", "4609", "subfamily", "Cyperoideae"),
        ("1489447", "421234", "tribe", "Cariceae"),
        ("13394", "1489447", "genus", "Carex"),
        ("1765984", "13394", "subgenus", "Vignea"),
        ("1765983", "13394", "subgenus", "Carex subgen. Carex"),
        ("1489448", "421234", "tribe", "Scirpeae"),
        ("13399", "1489448", "genus", "Scirpus"),
        ("13400", "13399", "species", "Scirpus sylvaticus"),
    ]
    for i in range(7):
        nodes.append((f"9000{i}", "1765984", "species", f"Carex vignea sp{i}"))
    for i in range(3):
        nodes.append((f"9100{i}", "1765983", "species", f"Carex carex sp{i}"))
    for i in range(6):
        nodes.append((f"9200{i}", "13399", "species", f"Scirpus sp{i}"))
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in nodes}, root_taxid="1")


def _sedge_classifier(_shipped_defaults=False, **assignment):
    from fillet.config import load_config
    from fillet.relic_lca import RelicLCAClassifier

    cfg = load_config(None)
    if not _shipped_defaults:
        # Legacy behaviour made explicit: the package switch is on in the shipped config.
        cfg["assignment"]["assignment_package_b"] = False
    cfg["assignment"].update(assignment)
    return RelicLCAClassifier(_sedge_taxonomy(), cfg)


_VIGNEA_HITS = [(f"9000{i}", 100) for i in range(7)] + [(f"9100{i}", 100) for i in range(3)]


class TestPackageBKnobs:
    def test_shipped_defaults_enable_a_and_c_only(self):
        clf = _sedge_classifier(_shipped_defaults=True)
        assert clf._rank_threshold_ladder
        assert clf._pullup_skip_single_genus
        assert clf._skip_single_genus_named_only
        assert not clf._rank_entropy_ceiling_ladder
        assert not clf._ladder_ceiling_cap_at_order
        assert not clf._pullup_cap_at_lca

    def test_package_off_disables_everything(self):
        clf = _sedge_classifier()
        assert not clf._rank_threshold_ladder
        assert not clf._rank_entropy_ceiling_ladder
        assert not clf._pullup_skip_single_genus
        assert not clf._skip_single_genus_named_only
        assert not clf._pullup_cap_at_lca

    def test_unset_switch_in_bare_config_defaults_on(self):
        from fillet.relic_lca import RelicLCAClassifier

        from fillet.config import load_config
        full = load_config(None)
        full["assignment"].pop("assignment_package_b")
        clf = RelicLCAClassifier(_sedge_taxonomy(), full)
        assert clf._rank_threshold_ladder and clf._pullup_skip_single_genus

    def test_package_switch_enables_ac_but_not_b_or_the_lca_cap(self):
        clf = _sedge_classifier(assignment_package_b=True)
        assert clf._rank_threshold_ladder and clf._pullup_skip_single_genus
        assert clf._skip_single_genus_named_only
        assert not clf._rank_entropy_ceiling_ladder  # region-dependent; explicit opt-in only
        assert not clf._pullup_cap_at_lca  # FP-adding; explicit opt-in only
        capped = _sedge_classifier(assignment_package_b=True, entropy_pullup_cap_at_lca=True)
        assert capped._pullup_cap_at_lca

    def test_individual_key_overrides_package_switch(self):
        clf = _sedge_classifier(assignment_package_b=True, entropy_pullup_skip_single_genus=False)
        assert not clf._pullup_skip_single_genus
        assert clf._rank_threshold_ladder

    def test_threshold_ladder_values(self):
        off = _sedge_classifier()
        on = _sedge_classifier(unconfigured_rank_threshold_ladder=True)
        sp, ge, fa = on._rank_thresholds["species"], on._rank_thresholds["genus"], on._rank_thresholds["family"]
        for rank, expected in (("subgenus", sp), ("section", sp), ("species group", sp),
                               ("subtribe", ge), ("tribe", ge), ("subfamily", ge),
                               ("superfamily", fa), ("infraorder", fa), ("suborder", fa)):
            assert off._threshold_for_rank(rank) == off._min_node_posterior, rank
            assert on._threshold_for_rank(rank) == expected, rank
        for rank in ("subspecies", "strain", "class", "phylum", "kingdom", "infraclass"):
            assert on._threshold_for_rank(rank) == on._min_node_posterior, rank
        # Configured ranks are untouched.
        assert on._threshold_for_rank("order") == off._threshold_for_rank("order")

    def test_threshold_ladder_follows_configured_values(self):
        on = _sedge_classifier(unconfigured_rank_threshold_ladder=True, min_posterior_genus=0.81)
        assert on._threshold_for_rank("tribe") == 0.81

    @pytest.mark.parametrize("ladder", [False, True])
    def test_unguarded_subgenus_vignea(self, ladder):
        # 70% of support sits in subgenus Vignea: enough for the flat 0.65 floor,
        # not for the species floor (0.78) the ladder gives a subgenus.
        clf = _sedge_classifier(unconfigured_rank_threshold_ladder=ladder, entropy_pullup_enabled=False)
        a = clf.classify_read("r", [_hit(t, b, sstart=1000 + 10 * i) for i, (t, b) in enumerate(_VIGNEA_HITS)],
                              sample_id="s")
        assert a.assigned_name == ("Carex" if ladder else "Vignea")

    def test_entropy_ceiling_ladder_values(self):
        off = _sedge_classifier()
        on = _sedge_classifier(unconfigured_rank_entropy_ceiling=True)
        for rank in ("tribe", "subfamily", "subgenus", "suborder", "subspecies"):
            assert off._entropy_threshold_for_rank(rank) is None, rank
        assert on._entropy_threshold_for_rank("subspecies") == on._max_entropy_species
        assert on._entropy_threshold_for_rank("subgenus") == on._max_entropy_genus
        assert on._entropy_threshold_for_rank("tribe") == on._max_entropy_family
        assert on._entropy_threshold_for_rank("subfamily") == on._max_entropy_family
        assert on._entropy_threshold_for_rank("suborder") == on._max_entropy_order
        for rank in ("superorder", "class", "no rank", "clade"):
            assert on._entropy_threshold_for_rank(rank) is None, rank

    @pytest.mark.parametrize("cap", [False, True])
    def test_pullup_cap_at_candidate_lca(self, cap):
        clf = _sedge_classifier(entropy_pullup_cap_at_lca=cap)
        # Genus call with entropy far above its ceiling; candidates' LCA = Carex.
        assigned, _rank, _pulled = clf._apply_entropy_pullup(
            "13394", "genus", 99.0, candidate_lca="13394")
        assert assigned == ("13394" if cap else "1489447")

    @pytest.mark.parametrize("skip", [False, True])
    def test_skip_pullup_when_all_candidates_share_one_genus(self, skip):
        # Six Scirpus species, equal support: unanimous at genus, but the species-
        # pooled entropy (log2 6 = 2.6 bits) exceeds the genus ceiling (2.2).
        clf = _sedge_classifier(entropy_pullup_skip_single_genus=skip)
        a = clf.classify_read("r", [_hit(f"9200{i}", 100, sstart=1000 + 10 * i) for i in range(6)],
                              sample_id="s")
        if skip:
            assert a.assigned_name == "Scirpus"
            assert "entropy_pullup" not in a.status
        else:
            assert a.assigned_name == "Scirpeae"
            assert "entropy_pullup" in a.status

    def test_skip_does_not_apply_across_genera(self):
        clf = _sedge_classifier(entropy_pullup_skip_single_genus=True)
        hits = [_hit(t, 100, sstart=1000 + 10 * i) for i, (t, _b) in enumerate(_VIGNEA_HITS)] + [_hit("13400", 100)]
        off = _sedge_classifier()
        assert clf.classify_read("r", hits, sample_id="s").assigned_taxid == \
            off.classify_read("r", hits, sample_id="s").assigned_taxid

    @pytest.mark.parametrize("hits_spec", [
        _VIGNEA_HITS,
        [("90000", 100)],
        [("90000", 100), ("13400", 95)],
        [("90000", 100), ("91000", 99), ("13400", 60)],
    ])
    def test_all_knobs_off_is_byte_identical_to_explicit_off(self, hits_spec):
        from dataclasses import asdict

        hits = [_hit(t, b, sstart=1000 + 10 * i) for i, (t, b) in enumerate(hits_spec)]
        default = _sedge_classifier()
        explicit = _sedge_classifier(assignment_package_b=False, unconfigured_rank_threshold_ladder=False,
                                     unconfigured_rank_entropy_ceiling=False,
                                     entropy_pullup_skip_single_genus=False, entropy_pullup_cap_at_lca=False)
        assert asdict(default.classify_read("r", hits, sample_id="s")) == asdict(
            explicit.classify_read("r", hits, sample_id="s"))


class TestWalkPosteriorTolerance:
    def _walk(self, tolerance, post):
        clf = _sedge_classifier(walk_posterior_tolerance=tolerance)
        # Child posterior a hair under 1.0 against a threshold boosted to exactly 1.0.
        clf._threshold_for_rank = lambda *a, **k: 1.0
        ns = {"1": 1.0, "131567": 1.0, "2759": post}
        return clf._walk_tree(ns, 1.0)[0]

    def test_default_is_exact_comparison(self):
        assert _sedge_classifier()._walk_posterior_tolerance == 0.0

    def test_rounding_noise_no_longer_blocks_unanimous_descent(self):
        assert self._walk(1e-12, 0.9999999999999998) == "2759"

    def test_zero_tolerance_is_legacy(self):
        assert self._walk(0.0, 0.9999999999999998) == "131567"

    def test_tolerance_is_only_float_slack(self):
        assert self._walk(1e-12, 0.9999) == "131567"


class TestCrossCladeTieBroadDemotion:
    def test_cross_domain_tie_is_unclassified_lca_broad(self, tie_taxonomy):
        from fillet.read_fate import _status_to_fate
        from fillet.viewer import _build_virtual_branch_from_assignments

        clf = _tie_classifier(tie_taxonomy, True)
        a = clf.classify_read("t", [_hit(9913, 100), _hit(562, 100)], sample_id="s")
        assert a.assigned_taxid == "0"
        assert a.assigned_name == "unclassified"
        assert a.assigned_rank == "no rank"
        assert "lca_too_broad" in a.status
        assert _status_to_fate(a.status) == "unclassified_lca_broad"
        branch = _build_virtual_branch_from_assignments([a])
        assert branch is not None and "LCA too broad" in str(branch)

    def test_domain_level_floor_is_demoted(self, tie_taxonomy):
        # Animal (Bos) vs a bacterium-free eukaryote-wide tie is not in this fixture,
        # so emulate a domain floor directly: Bos vs Gallus vs E. coli all tie.
        clf = _tie_classifier(tie_taxonomy, True)
        a = clf.classify_read("t", [_hit(9913, 100), _hit(9031, 100), _hit(562, 100)], sample_id="s")
        assert a.assigned_taxid == "0"

    def test_sub_domain_floor_is_kept(self, tie_taxonomy):
        clf = _tie_classifier(tie_taxonomy, True)
        a = clf.classify_read("t", [_hit(9913, 100), _hit(9031, 100)], sample_id="s")
        assert a.assigned_name == "Amniota"

    def test_knob_off_keeps_node(self, tie_taxonomy):
        clf = _tie_classifier(tie_taxonomy, True)
        clf._cross_clade_tie_broad_unclassified = False
        a = clf.classify_read("t", [_hit(9913, 100), _hit(562, 100)], sample_id="s")
        assert a.assigned_taxid != "0"

    def test_non_tie_root_level_call_untouched(self, tie_taxonomy):
        # A cross-domain read WITHOUT an exact tie is not affected by this rule.
        on = _tie_classifier(tie_taxonomy, True)
        off = _tie_classifier(tie_taxonomy, True)
        off._cross_clade_tie_broad_unclassified = False
        hits = [_hit(9913, 100), _hit(562, 99)]
        assert on.classify_read("t", hits, sample_id="s").assigned_taxid == \
            off.classify_read("t", hits, sample_id="s").assigned_taxid


# ---------------------------------------------------------------------------
# Windows-capped rows and the composite gate (default off)
# ---------------------------------------------------------------------------

def _gate_taxonomy():
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in [
        ("1", "1", "no rank", "root"),
        ("131567", "1", "cellular root", "cellular organisms"),
        ("2759", "131567", "domain", "Eukaryota"),
        ("100", "2759", "clade", "Cladeia"),
        ("200", "100", "family", "Famidae"),
        ("300", "200", "genus", "Genusa"),
        ("400", "300", "species", "Genusa specia"),
    ]}, root_taxid="1")


def _gate_read(rid, sample, taxid, name, rank, acc, sstart):
    return ReadAssignment(
        rid, sample, taxid, name, rank, 0.95, 0.1, "assigned", "", 2, 2,
        taxid, name, 200.0, 99.0, 1.0,
        best_subject_id=acc, best_sstart=sstart, best_send=sstart + 49, best_slen=5000,
    )


def _gate_reads(sample="s1", n_species=50, capped_taxid="100", n_capped=10):
    names = {"100": ("Cladeia", "clade"), "200": ("Famidae", "family"), "1": ("root", "no rank")}
    reads = [_gate_read(f"{sample}sp{i}", sample, "400", "Genusa specia", "species",
                        f"ACC{sample}sp{i % 5}", 50 * (i // 5) * 2)
             for i in range(n_species)]
    name, rank = names[capped_taxid]
    # One read per accession: mean_windows_per_ref = 1.0 < 1.2, so the row is
    # windows-capped (direct reads zeroed) -- the "incidental" cap on a broad node.
    reads += [_gate_read(f"{sample}c{capped_taxid}_{i}", sample, capped_taxid, name, rank,
                         f"ACC{sample}c{capped_taxid}_{i}", 100) for i in range(n_capped)]
    return reads


def _gate_run(reads, _shipped_defaults=False, **summary):
    from fillet.config import load_config

    cfg = load_config(None)
    if not _shipped_defaults:
        # Legacy behaviour made explicit: the gate is on in the shipped config.
        cfg["summary"]["windows_capped_composite_gate"] = False
    # 0.12: above the capped rows' v1 (~0.09), below the spread species' (~0.19). The
    # v1-only gate is the baseline these tests compare against; modes are passed explicitly.
    cfg["summary"].update({"composite_version": "1", "min_composite_authenticity": 0.12,
                           "min_direct_reads_for_output": 1})
    cfg["summary"].update(summary)
    log: dict = {}
    rows = summarize_assignments(_gate_taxonomy(), reads, config=cfg, filter_removal_log=log)
    return {(r.sample_id, r.taxid): r for r in rows}, log


class TestWindowsCappedCompositeGate:
    def test_fixture_rows_are_capped_and_low_composite(self):
        rows, _ = _gate_run(_gate_reads())
        clade = rows[("s1", "100")]
        assert clade.windows_capped and clade.direct_hard_reads == 0
        assert clade.composite_authenticity < 0.12
        assert rows[("s1", "400")].composite_authenticity >= 0.12

    def test_gate_off_keeps_capped_rows(self):
        rows, log = _gate_run(_gate_reads())
        assert ("s1", "100") in rows
        assert ("s1", "100") not in log

    def test_gate_is_on_by_default(self):
        from fillet.config import load_config

        summary = load_config(None)["summary"]
        assert summary["windows_capped_composite_gate"] is True
        assert summary["windows_capped_composite_unranked"] is True
        assert summary["windows_capped_composite_min_support_fraction"] == 0.001
        rows, _ = _gate_run(_gate_reads(), _shipped_defaults=True)
        assert ("s1", "100") not in rows

    def test_gate_off_explicit_is_byte_identical(self):
        from dataclasses import asdict

        a, la = _gate_run(_gate_reads())
        b, lb = _gate_run(_gate_reads(), windows_capped_composite_gate=False,
                          windows_capped_composite_unranked=True,
                          windows_capped_composite_min_support_fraction=0.5)
        assert la == lb
        assert {k: asdict(v) for k, v in a.items()} == {k: asdict(v) for k, v in b.items()}

    def test_capped_unranked_clade_is_judged(self):
        rows, log = _gate_run(_gate_reads(), windows_capped_composite_gate=True)
        assert ("s1", "100") not in rows
        assert log[("s1", "100")] == "min_composite_authenticity"
        assert ("s1", "400") in rows  # its live descendant is untouched

    @pytest.mark.parametrize("mode,reason", [
        ("hybrid", "min_composite_authenticity_hybrid_v1"),
        ("hybrid_above_genus", "min_composite_authenticity_hybrid_v1"),
    ])
    def test_gate_applies_in_hybrid_modes(self, mode, reason):
        off, log_off = _gate_run(_gate_reads(), composite_version=mode,
                                 min_composite_authenticity_v2=0.01)
        on, log_on = _gate_run(_gate_reads(), composite_version=mode,
                               min_composite_authenticity_v2=0.01,
                               windows_capped_composite_gate=True)
        assert ("s1", "100") in off
        assert log_on.get(("s1", "100")) == reason

    def test_unranked_sub_knob_off(self):
        rows, log = _gate_run(_gate_reads(), windows_capped_composite_gate=True,
                              windows_capped_composite_unranked=False)
        assert ("s1", "100") in rows

    def test_capped_named_rank_with_large_support_is_kept(self):
        rows, log = _gate_run(_gate_reads(capped_taxid="200"), windows_capped_composite_gate=True)
        fam = rows[("s1", "200")]
        assert fam.windows_capped and fam.direct_hard_reads == 0
        assert ("s1", "200") not in log

    def test_capped_named_rank_with_tiny_support_is_judged(self):
        # A capped family with 10 reads in a sample of 210 classified reads: below
        # a 0.1 support fraction, so it is judged (and its v1 is low).
        rows, log = _gate_run(_gate_reads(capped_taxid="200", n_species=0, n_capped=10)
                              + _gate_reads(sample="s1", n_species=0, capped_taxid="100", n_capped=0)
                              + [_gate_read(f"bulk{i}", "s1", "2759", "Eukaryota", "domain",
                                            f"ACCbulk{i % 40}", 60 * (i // 40)) for i in range(200)],
                              windows_capped_composite_gate=True,
                              windows_capped_composite_min_support_fraction=0.1)
        # family cum 10 < 0.1 x 210 classified reads -> judged and removed.
        assert ("s1", "200") not in rows
        assert log[("s1", "200")] == "min_composite_authenticity"

    def test_capped_root_is_never_judged(self):
        rows, log = _gate_run(_gate_reads(capped_taxid="1"), windows_capped_composite_gate=True)
        assert ("s1", "1") not in log

    def test_support_fraction_is_per_sample(self):
        # Same capped family (cumulative 60 incl. its species) in two samples; s1
        # has 800 extra classified reads, s2 none. With fraction 0.1: s1 threshold
        # 86 -> family judged and removed; s2 threshold 6 -> kept as passthrough.
        bulk = [_gate_read(f"bulk{i}", "s1", "2759", "Eukaryota", "domain",
                           f"ACCbulk{i % 40}", 60 * (i // 40)) for i in range(800)]
        reads = (_gate_reads("s1", capped_taxid="200") + bulk
                 + _gate_reads("s2", capped_taxid="200"))
        rows, log = _gate_run(reads, windows_capped_composite_gate=True,
                              windows_capped_composite_min_support_fraction=0.1)
        assert log.get(("s1", "200")) == "min_composite_authenticity"
        assert ("s2", "200") not in log
        assert ("s2", "200") in rows

