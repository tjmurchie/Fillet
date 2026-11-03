"""outside_best_hit_floor: raise a call to the LCA with the best raw hit's taxon when that
hit lies outside the called lineage and scores at least as well as the best inside hit."""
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
    ("40674", "2759", "class", "Mammalia"),
    ("33554", "40674", "order", "Carnivora"),
    ("9608", "33554", "family", "Canidae"),
    ("9625", "9608", "genus", "Vulpes"),
    ("1001", "9625", "species", "Vulpes a"),
    ("1002", "9625", "species", "Vulpes b"),
    ("1003", "9625", "species", "Vulpes c"),
    ("9795", "40674", "order", "Perissodactyla"),
    ("9796", "9795", "family", "Equidae"),
    ("9789", "9796", "genus", "Equus"),
    ("2001", "9789", "species", "Equus a"),
    ("561", "2", "genus", "Escherichia"),
    ("562", "561", "species", "Escherichia coli"),
]


@pytest.fixture(scope="module")
def tax():
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in _NODES}, root_taxid="1")


def _hit(taxid, bits, sstart=1000, qlen=45):
    return Hit(read_id="t", subject_id=f"ACC{taxid}|taxid:{taxid}", taxid=str(taxid),
               bitscore=float(bits), evalue=1e-10, pident=100.0, aln_len=qlen, qstart=1,
               qend=qlen, qlen=qlen, sstart=sstart, send=sstart + qlen - 1, slen=16000,
               sstrand="+")


def _clf(tax, **assignment):
    cfg = load_config(None)
    # The fixtures need the walk itself to call the summed-weaker side, which the
    # default ref_taxid_mode "max" (reference = strongest single hit) already prevents
    # for these reads; the summed-score scoring isolates the floor's own logic.
    cfg["weights"].update({"ref_taxid_mode": "sum", "genus_evidence_alpha": 1.0,
                           "isolated_penalty_mode": "volume"})
    cfg["assignment"].update(assignment)
    return RelicLCAClassifier(tax, cfg)


def _inside_hits(bits, n=6):
    return [_hit(("1001", "1002", "1003")[i % 3], bits, 2000 + 100 * i) for i in range(n)]


# One strong Equus hit against six slightly weaker Vulpes hits: the summed Vulpes
# evidence out-weighs the single best raw hit and the walk calls Vulpes.
def _mylodon_like():
    return [_hit("2001", 100)] + _inside_hits(99)


def _assign(clf, hits):
    return clf.classify_read("t", hits, sample_id="s")


# Margin 0 isolates the floor's own logic from the default 5.0 bitscore margin.
def _clf0(tax, **assignment):
    return _clf(tax, outside_best_hit_floor=True,
                outside_best_hit_floor_min_score_margin=0.0, **assignment)


def _clf_off(tax, **assignment):
    return _clf(tax, outside_best_hit_floor=False, **assignment)


class TestOutsideBestHitFloor:
    def test_default_is_on_with_margin_5(self, tax):
        c = _clf(tax)
        assert c._outside_best_hit_floor is True
        assert c._outside_best_hit_floor_margin == 5.0

    def test_shipped_config_values(self):
        a = load_config(None)["assignment"]
        assert a["outside_best_hit_floor"] is True
        assert a["outside_best_hit_floor_min_score_margin"] == 5.0

    def test_bare_dict_fallback_is_on_with_margin_5(self, tax):
        c = RelicLCAClassifier(tax, {"assignment": {}})
        assert c._outside_best_hit_floor is True
        assert c._outside_best_hit_floor_margin == 5.0

    def test_default_floors_when_outside_hit_clears_margin(self, tax):
        hits = [_hit("2001", 110)] + _inside_hits(99)
        on = _assign(_clf(tax), hits)
        assert on.assigned_taxid == "40674"
        assert "outside_best_hit_floor:Mammalia" in on.status

    def test_default_margin_keeps_call_when_outside_hit_barely_wins(self, tax):
        # outside 100 vs inside 99: a margin of 1 is below the default 5.0
        on = _assign(_clf(tax), _mylodon_like())
        assert on.assigned_taxid == "9625"
        assert "outside_best_hit_floor" not in on.status

    def test_explicit_off_disables_the_floor(self, tax):
        hits = [_hit("2001", 110)] + _inside_hits(99)
        off = _assign(_clf_off(tax), hits)
        assert off.assigned_taxid == "9625"
        assert "outside_best_hit_floor" not in off.status

    def test_explicit_off_ignores_margin(self, tax):
        a = _assign(_clf_off(tax), _mylodon_like())
        b = _assign(_clf_off(tax, outside_best_hit_floor_min_score_margin=0.0), _mylodon_like())
        assert (a.assigned_taxid, a.posterior, a.status) == (b.assigned_taxid, b.posterior, b.status)

    def test_floors_call_whose_best_hit_is_outside(self, tax):
        off = _assign(_clf_off(tax), _mylodon_like())
        assert off.assigned_taxid == "9625"
        on = _assign(_clf0(tax), _mylodon_like())
        assert on.assigned_taxid == "40674"
        assert "outside_best_hit_floor:Mammalia" in on.status

    def test_exact_tie_with_outside_hit_floors(self, tax):
        hits = [_hit("2001", 99)] + _inside_hits(99)
        on = _assign(_clf0(tax), hits)
        assert on.assigned_taxid == "40674"

    def test_no_effect_when_best_hit_inside(self, tax):
        hits = [_hit("1001", 100)] + _inside_hits(99, 3) + [_hit("2001", 90, 5000)]
        off = _assign(_clf_off(tax), hits)
        on = _assign(_clf0(tax), hits)
        assert (on.assigned_taxid, on.posterior, on.status) == (off.assigned_taxid, off.posterior, off.status)

    def test_margin_knob(self, tax):
        hits = [_hit("2001", 100)] + _inside_hits(97)
        loose = _assign(_clf(tax, outside_best_hit_floor=True,
                             outside_best_hit_floor_min_score_margin=2.0), hits)
        strict = _assign(_clf(tax, outside_best_hit_floor=True,
                              outside_best_hit_floor_min_score_margin=5.0), hits)
        assert "outside_best_hit_floor" in loose.status
        assert "outside_best_hit_floor" not in strict.status

    def test_root_level_lca_is_unclassified(self, tax):
        hits = [_hit("562", 100)] + _inside_hits(99, 12)
        assert _assign(_clf_off(tax), hits).assigned_taxid == "9625"
        on = _assign(_clf0(tax), hits)
        assert on.assigned_taxid == "0"
        assert "outside_best_hit_floor:unclassified(lca_too_broad" in on.status

    def test_tied_outside_hits_are_order_independent(self, tax):
        h1 = [_hit("2001", 100), _hit("562", 100, 7000)] + _inside_hits(99)
        h2 = [_hit("562", 100, 7000), _hit("2001", 100)] + _inside_hits(99)
        c = _clf0(tax)
        a, b = _assign(c, h1), _assign(c, h2)
        assert (a.assigned_taxid, a.status) == (b.assigned_taxid, b.status)
        # the LCA spans both tied outside taxa, so it is too broad to report
        assert a.assigned_taxid == "0"

    def test_root_level_fallback_emits_one_floor_tag(self, tax):
        hits = [_hit("562", 100)] + _inside_hits(99, 12)
        on = _assign(_clf0(tax), hits)
        assert on.status.count("outside_best_hit_floor") == 1

    def test_em_path_applies_floor(self, tax):
        out_on = _clf0(tax).classify_groups_with_em(
            iter([("t", _mylodon_like())]), sample_id="s", em_iterations=1)
        assert out_on[-1].assigned_taxid == "40674"
        out_off = _clf_off(tax).classify_groups_with_em(
            iter([("t", _mylodon_like())]), sample_id="s", em_iterations=1)
        assert out_off[-1].assigned_taxid != "40674"
