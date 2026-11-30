"""outside_best_hit_floor_above_genus_min_score_margin: a separate outside-best-hit floor
margin for calls ABOVE genus (2026-11 whole-read FP engagement). -1 (default) = use the
general margin; 0.0 = a high-level call that excludes an equally good alignment is raised
to the LCA, while species/genus calls keep the general 5.0 margin."""
import pytest

from fillet.config import load_config
from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier
from fillet.taxonomy import Taxon, Taxonomy

_NODES = [
    ("1", "1", "no rank", "root"),
    ("131567", "1", "cellular root", "cellular organisms"),
    ("2759", "131567", "domain", "Eukaryota"),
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
    # same scoring isolation as tests/test_outside_best_hit_floor.py
    cfg["weights"].update({"ref_taxid_mode": "sum", "genus_evidence_alpha": 1.0,
                           "isolated_penalty_mode": "volume"})
    cfg["assignment"].update(assignment)
    return RelicLCAClassifier(tax, cfg)


def _family_call_with_tie():
    """Six hits on family-level references (call = Canidae, above genus) and one equally
    good hit on an Equus species (exact tie, outside the call)."""
    return [_hit("2001", 99)] + [_hit("9608", 99, 2000 + 100 * i) for i in range(6)]


def _genus_call_with_tie():
    return [_hit("2001", 99)] + [_hit(("1001", "1002", "1003")[i % 3], 99, 2000 + 100 * i) for i in range(6)]


def _assign(clf, hits):
    return clf.classify_read("t", hits, sample_id="s")


def test_shipped_default_is_zero(tax):
    """The shipped default above-genus margin is 0.0; -1 uses the shared margin for every rank."""
    a = load_config(None)["assignment"]
    assert a["outside_best_hit_floor_above_genus_min_score_margin"] == 0.0
    c = _clf(tax)
    assert c._outside_best_hit_floor_margin_above_genus == 0.0
    assert c._outside_best_hit_floor_margin == 5.0
    off = _clf(tax, outside_best_hit_floor_above_genus_min_score_margin=-1.0)
    assert off._outside_best_hit_floor_margin_above_genus == off._outside_best_hit_floor_margin == 5.0
    # a bare classifier config without the key keeps the code fallback (shared margin)
    assert RelicLCAClassifier(tax, {"assignment": {}})._outside_best_hit_floor_margin_above_genus == 5.0


def test_default_keeps_above_genus_call_on_exact_tie(tax):
    """With the margin off (-1, shared margin for every rank) an exact tie does not lift an above-genus call."""
    r = _assign(_clf(tax, outside_best_hit_floor_above_genus_min_score_margin=-1.0), _family_call_with_tie())
    assert r.assigned_taxid == "9608"
    assert "outside_best_hit_floor" not in r.status


def test_zero_margin_lifts_above_genus_call_on_exact_tie(tax):
    r = _assign(_clf(tax, outside_best_hit_floor_above_genus_min_score_margin=0.0), _family_call_with_tie())
    assert r.assigned_taxid == "40674"
    assert "outside_best_hit_floor:Mammalia" in r.status


def test_species_and_genus_calls_keep_the_general_margin(tax):
    off = _assign(_clf(tax), _genus_call_with_tie())
    on = _assign(_clf(tax, outside_best_hit_floor_above_genus_min_score_margin=0.0), _genus_call_with_tie())
    assert off.assigned_taxid == "9625"
    assert (on.assigned_taxid, on.posterior, on.status) == (off.assigned_taxid, off.posterior, off.status)
    # ... while a global margin of 0 does lift the genus call (the costly behaviour the knob avoids)
    g = _assign(_clf(tax, outside_best_hit_floor_min_score_margin=0.0), _genus_call_with_tie())
    assert g.assigned_taxid == "40674"


def test_floor_switch_off_disables_the_above_genus_margin_too(tax):
    r = _assign(_clf(tax, outside_best_hit_floor=False, outside_best_hit_floor_above_genus_min_score_margin=0.0),
                _family_call_with_tie())
    assert r.assigned_taxid == "9608"


def test_em_path_applies_the_above_genus_margin(tax):
    out = _clf(tax, outside_best_hit_floor_above_genus_min_score_margin=0.0).classify_groups_with_em(
        iter([("t", _family_call_with_tie())]), sample_id="s", em_iterations=1)
    assert out[-1].assigned_taxid == "40674"
