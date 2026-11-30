"""[assignment] containment_guard (off | above_genus | all) and short_read_rank_ceiling_bp /
short_read_max_resolution_rank (2026-11 Yukon garg_varlen FP_moderate engagement; both default off).

containment_guard: a final call that is not an ancestor-or-equal of ANY taxon in the read's tied
top-hit set (candidates within containment_guard_score_margin of the best bitscore) is raised to the
nearest ancestor containing one. Short-read ceiling: reads shorter than N bp may not be assigned
finer than a given rank."""
import pytest

from fillet.config import load_config
from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier
from fillet.taxonomy import Taxon, Taxonomy

_NODES = [
    ("1", "1", "no rank", "root"),
    ("131567", "1", "cellular root", "cellular organisms"),
    ("2759", "131567", "domain", "Eukaryota"),
    ("2", "131567", "domain", "Bacteria"),
    ("3001", "2", "species", "Bact x"),
    ("40674", "2759", "class", "Mammalia"),
    ("5555", "40674", "clade", "TestClade"),
    ("33554", "40674", "order", "Carnivora"),
    ("9608", "33554", "family", "Canidae"),
    ("1100", "9608", "subfamily", "Caninae"),
    ("9625", "1100", "genus", "Vulpes"),
    ("1001", "9625", "species", "Vulpes a"),
    ("1002", "9625", "species", "Vulpes b"),
    ("1003", "9625", "species", "Vulpes c"),
    ("1004", "9625", "species", "Vulpes sp. X"),
    ("9795", "40674", "order", "Perissodactyla"),
    ("9796", "9795", "family", "Equidae"),
    ("9789", "9796", "genus", "Equus"),
    ("2001", "9789", "species", "Equus a"),
]


@pytest.fixture(scope="module")
def tax():
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in _NODES}, root_taxid="1")


def _hit(taxid, bits, sstart=1000, qlen=45):
    return Hit(read_id="t", subject_id=f"ACC{taxid}_{sstart}|taxid:{taxid}", taxid=str(taxid),
               bitscore=float(bits), evalue=1e-10, pident=100.0, aln_len=qlen, qstart=1,
               qend=qlen, qlen=qlen, sstart=sstart, send=sstart + qlen - 1, slen=16000,
               sstrand="+")


def _clf(tax, **assignment):
    cfg = load_config(None)
    cfg["weights"].update({"ref_taxid_mode": "sum", "genus_evidence_alpha": 1.0,
                           "isolated_penalty_mode": "volume"})
    cfg["assignment"]["outside_best_hit_floor"] = False  # isolate the guard from the floor
    cfg["assignment"].update(assignment)
    return RelicLCAClassifier(tax, cfg)


def _family_call_outside_best(equus_bits=99, fam_bits=90):
    """Six family-level (Canidae) references at fam_bits plus one Equus hit at equus_bits."""
    return [_hit("2001", equus_bits)] + [_hit("9608", fam_bits, 2000 + 100 * i) for i in range(6)]


def _genus_call_outside_best():
    return [_hit("2001", 99)] + [_hit(("1001", "1002", "1003")[i % 3], 90, 2000 + 100 * i) for i in range(6)]


def _assign(clf, hits, **kw):
    return clf.classify_read("t", hits, sample_id="s", **kw)


# ---------------- defaults / validation ----------------

def test_shipped_defaults_are_off(tax):
    a = load_config(None)["assignment"]
    assert a["containment_guard"] == "off"
    assert a["short_read_rank_ceiling_bp"] == 0
    assert a["short_read_max_resolution_rank"] == ""
    c = RelicLCAClassifier(tax, load_config(None))
    assert c._containment_guard == "off" and c._short_read_ceiling_bp == 0
    # bare-dict construction (no default_config merge) also defaults to off
    assert RelicLCAClassifier(tax, {"assignment": {}})._containment_guard == "off"


def test_off_changes_nothing(tax):
    r = _assign(_clf(tax), _family_call_outside_best())
    assert r.assigned_taxid == "9608"
    assert "containment_guard" not in r.status and "short_read_ceiling" not in r.status


@pytest.mark.parametrize("kw", [
    {"containment_guard": "bogus"},
    {"short_read_rank_ceiling_bp": -1},
    {"short_read_rank_ceiling_bp": 40},                                    # bp without a rank
    {"short_read_rank_ceiling_bp": 40, "short_read_max_resolution_rank": "notarank"},
    {"short_read_max_resolution_rank": "notarank"},
])
def test_invalid_config_rejected(tax, kw):
    with pytest.raises(ValueError):
        RelicLCAClassifier(tax, {"assignment": kw})


# ---------------- containment guard ----------------

@pytest.mark.parametrize("mode", ["above_genus", "all"])
def test_uncontained_above_genus_call_is_raised(tax, mode):
    base = _assign(_clf(tax), _family_call_outside_best())
    r = _assign(_clf(tax, containment_guard=mode), _family_call_outside_best())
    assert base.assigned_taxid == "9608"
    # nearest ancestor of Canidae that contains the Equus top hit = Mammalia (Carnivora does not)
    assert r.assigned_taxid == "40674" and r.assigned_rank == "class"
    assert "containment_guard:Canidae->Mammalia" in r.status
    # posterior / entropy / evidence stay as classified (raise-only relabel)
    assert r.entropy == base.entropy and r.best_hit_taxid == base.best_hit_taxid


def test_contained_call_untouched_when_margin_admits_the_call_hits(tax):
    # Canidae hits at 90 are within margin 20 of the Equus 99 -> the call is contained
    r = _assign(_clf(tax, containment_guard="all", containment_guard_score_margin=20.0),
                _family_call_outside_best())
    assert r.assigned_taxid == "9608" and "containment_guard" not in r.status


def test_exact_tie_counts_as_contained(tax):
    r = _assign(_clf(tax, containment_guard="all", containment_guard_score_margin=0.0),
                _family_call_outside_best(equus_bits=99, fam_bits=99))
    assert r.assigned_taxid == "9608" and "containment_guard" not in r.status


def test_margin_boundary_is_inclusive(tax):
    # Canidae at exactly best - margin is inside the top-hit set
    r = _assign(_clf(tax, containment_guard="all", containment_guard_score_margin=9.0),
                _family_call_outside_best(equus_bits=99, fam_bits=90))
    assert r.assigned_taxid == "9608" and "containment_guard" not in r.status


def test_above_genus_mode_leaves_genus_calls_but_all_mode_raises_them(tax):
    base = _assign(_clf(tax), _genus_call_outside_best())
    assert base.assigned_taxid == "9625"
    ab = _assign(_clf(tax, containment_guard="above_genus"), _genus_call_outside_best())
    assert (ab.assigned_taxid, ab.posterior, ab.status) == (base.assigned_taxid, base.posterior, base.status)
    al = _assign(_clf(tax, containment_guard="all"), _genus_call_outside_best())
    assert al.assigned_taxid == "40674" and "containment_guard:Vulpes->Mammalia" in al.status


def test_cross_domain_top_hit_gives_unclassified_too_broad(tax):
    hits = [_hit("3001", 99)] + [_hit("9608", 90, 2000 + 100 * i) for i in range(6)]
    r = _assign(_clf(tax, containment_guard="all"), hits)
    assert r.assigned_taxid == "0" and r.assigned_name == "unclassified"
    assert "containment_guard:unclassified(lca_too_broad:cellular organisms)" in r.status


def test_no_hit_read_is_untouched_and_target_is_none(tax):
    clf = _clf(tax, containment_guard="all", short_read_rank_ceiling_bp=100,
               short_read_max_resolution_rank="class")
    r = _assign(clf, [])
    assert r.assigned_taxid == "0"
    assert clf._containment_guard_target("9608", [], {}) is None


def test_target_helper_unit(tax):
    clf = _clf(tax, containment_guard="all")
    am = {t: tax.ancestors(t, include_self=True) for t in ("2001", "1001", "9608")}
    hits = [_hit("2001", 99), _hit("1001", 90)]
    # call contains neither top hit -> raised to Mammalia
    assert clf._containment_guard_target("9625", hits, am) == "40674"
    clf2 = _clf(tax, containment_guard="all", containment_guard_score_margin=5.0)
    assert clf2._containment_guard_target("9625", [_hit("1001", 90), _hit("2001", 99)], am) == "40674"
    assert clf2._containment_guard_target("9625", [_hit("1001", 97), _hit("2001", 97.5)], am) is None
    # equal-or-ancestor containment: the called node IS the top-hit taxon
    assert clf2._containment_guard_target("1001", [_hit("1001", 99)], am) is None


def test_interaction_with_outside_floor_floor_fires_first_guard_is_noop(tax):
    clf = _clf(tax, containment_guard="all", outside_best_hit_floor=True)
    r = _assign(clf, _family_call_outside_best())
    assert r.assigned_taxid == "40674"
    assert "outside_best_hit_floor:Mammalia" in r.status and "containment_guard" not in r.status


def test_guard_covers_what_floor_with_large_margin_misses(tax):
    # floor margin 50 (never fires here) leaves Canidae; the guard still raises it
    clf = _clf(tax, containment_guard="above_genus", outside_best_hit_floor=True,
               outside_best_hit_floor_min_score_margin=50.0,
               outside_best_hit_floor_above_genus_min_score_margin=-1.0)  # the default above-genus margin (0.0) would fire
    r = _assign(clf, _family_call_outside_best())
    assert r.assigned_taxid == "40674"
    assert "outside_best_hit_floor" not in r.status and "containment_guard:Canidae->Mammalia" in r.status


def test_interaction_with_placeholder_lift(tax):
    hits = [_hit("2001", 99)] + [_hit("1004", 90, 2000 + 100 * i) for i in range(12)]
    # placeholder lift alone: Vulpes sp. X -> Vulpes
    only_pl = _assign(_clf(tax, placeholder_lift="all"), hits)
    assert only_pl.assigned_taxid == "1004"  # classify_read itself never runs the (post-pass) lift
    out = _clf(tax, placeholder_lift="all").classify_groups_with_em(
        iter([("t", hits)]), sample_id="s", em_iterations=0)
    assert out[-1].assigned_taxid == "9625" and "placeholder_lift" in out[-1].status
    # guard + lift: the guard raises first to Mammalia (not a placeholder) -> lift is a no-op
    out2 = _clf(tax, placeholder_lift="all", containment_guard="all").classify_groups_with_em(
        iter([("t", hits)]), sample_id="s", em_iterations=0)
    assert out2[-1].assigned_taxid == "40674"
    assert "containment_guard:Vulpes sp. X->Mammalia" in out2[-1].status
    assert "placeholder_lift" not in out2[-1].status


@pytest.mark.parametrize("em_iterations", [0, 1, 2])
def test_both_classify_groups_with_em_paths_apply_the_guard(tax, em_iterations):
    out = _clf(tax, containment_guard="all").classify_groups_with_em(
        iter([("t", _family_call_outside_best())]), sample_id="s", em_iterations=em_iterations)
    assert out[-1].assigned_taxid == "40674"
    assert "containment_guard:Canidae->Mammalia" in out[-1].status


# ---------------- short-read rank ceiling ----------------

def _species_call_hits(qlen=45):
    return [_hit(("1001", "1002", "1003")[i % 3], 99, 2000 + 100 * i, qlen=qlen) for i in range(6)]


def test_short_read_below_threshold_is_raised_to_ceiling(tax):
    base = _assign(_clf(tax), _species_call_hits())
    assert base.assigned_taxid == "9625"  # genus Vulpes (three sister species)
    r = _assign(_clf(tax, short_read_rank_ceiling_bp=50, short_read_max_resolution_rank="family"),
                _species_call_hits())
    assert r.assigned_taxid == "9608" and "short_read_ceiling:Vulpes->Canidae" in r.status
    assert r.entropy == base.entropy


def test_read_at_or_above_threshold_untouched(tax):
    r = _assign(_clf(tax, short_read_rank_ceiling_bp=45, short_read_max_resolution_rank="family"),
                _species_call_hits(qlen=45))  # 45 is not < 45
    assert r.assigned_taxid == "9625" and "short_read_ceiling" not in r.status


def test_call_already_at_or_above_ceiling_untouched(tax):
    r = _assign(_clf(tax, short_read_rank_ceiling_bp=50, short_read_max_resolution_rank="genus"),
                _species_call_hits())
    assert r.assigned_taxid == "9625" and "short_read_ceiling" not in r.status


def test_read_length_prefers_the_sequence_when_given(tax):
    clf = _clf(tax, short_read_rank_ceiling_bp=50, short_read_max_resolution_rank="family")
    long_seq = "A" * 80   # sequence length 80 >= 50 although hits say qlen 45
    r = clf.classify_read("t", _species_call_hits(), sample_id="s", sequence=long_seq)
    assert r.assigned_taxid == "9625" and "short_read_ceiling" not in r.status


def test_ceiling_level_helpers(tax):
    clf = _clf(tax, short_read_rank_ceiling_bp=40, short_read_max_resolution_rank="family")
    assert clf._ceiling_level_of("1001") == 3 and clf._ceiling_level_of("9625") == 7
    assert clf._ceiling_level_of("1100") == 10      # subfamily is finer than family
    assert clf._ceiling_level_of("5555") == 20      # unranked clade -> nearest ranked ancestor (class)
    assert clf._short_read_ceiling_target("1100") == "9608"   # subfamily raised to family
    assert clf._short_read_ceiling_target("5555") is None     # clade under class allowed
    assert clf._short_read_ceiling_target("9608") is None
    clf_p = _clf(tax, short_read_rank_ceiling_bp=40, short_read_max_resolution_rank="phylum")
    assert clf_p._short_read_ceiling_target("5555") == "2759"  # climbs to the domain


def test_ceiling_to_domain_or_root_becomes_unclassified(tax):
    r = _assign(_clf(tax, short_read_rank_ceiling_bp=50, short_read_max_resolution_rank="phylum"),
                _species_call_hits())
    assert r.assigned_taxid == "0"
    assert "short_read_ceiling:unclassified(lca_too_broad:Eukaryota)" in r.status


@pytest.mark.parametrize("em_iterations", [0, 2])
def test_ceiling_applies_in_both_em_paths(tax, em_iterations):
    out = _clf(tax, short_read_rank_ceiling_bp=50, short_read_max_resolution_rank="family") \
        .classify_groups_with_em(iter([("t", _species_call_hits())]), sample_id="s", em_iterations=em_iterations)
    assert out[-1].assigned_taxid == "9608"


def test_guard_and_ceiling_compose(tax):
    # guard raises Canidae -> Mammalia; the ceiling (family) then sees a class-level call and is a no-op
    r = _assign(_clf(tax, containment_guard="all", short_read_rank_ceiling_bp=50,
                     short_read_max_resolution_rank="family"), _family_call_outside_best())
    assert r.assigned_taxid == "40674"
    assert "containment_guard:Canidae->Mammalia" in r.status and "short_read_ceiling" not in r.status
    # genus call on a short read: ceiling lifts genus->family, guard (all) then lifts to Mammalia
    r2 = _assign(_clf(tax, containment_guard="all", short_read_rank_ceiling_bp=50,
                      short_read_max_resolution_rank="family"), _genus_call_outside_best())
    assert r2.assigned_taxid == "40674"
