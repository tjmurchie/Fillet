"""[assignment] placeholder_lift (off | unplaced | all): calls on NCBI placeholder nodes are lifted
to the nearest non-placeholder ancestor at the end of classification. Default off."""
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
    ("9835", "40674", "family", "Camelidae"),
    ("9843", "9835", "species", "Vicugna vicugna"),
    ("1579310", "9835", "no rank", "unclassified Camelidae"),
    ("2865737", "1579310", "species", "Camelidae sp. PDM-2021"),
    ("9836", "9835", "genus", "Lama"),
    ("5001", "9836", "species", "Lama sp. X1"),
    ("5002", "9836", "species", "Lama glama"),
    ("2", "131567", "domain", "Bacteria"),
    ("8001", "2", "species", "orphan sp. Q"),
]


@pytest.fixture(scope="module")
def tax():
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in _NODES}, root_taxid="1")


def _hit(taxid, bits=99, sstart=1000, qlen=45):
    return Hit(read_id="t", subject_id=f"ACC{taxid}_{sstart}|taxid:{taxid}", taxid=str(taxid),
               bitscore=float(bits), evalue=1e-10, pident=100.0, aln_len=qlen, qstart=1,
               qend=qlen, qlen=qlen, sstart=sstart, send=sstart + qlen - 1, slen=16000,
               sstrand="+")


def _call(tax, taxid, **assignment):
    cfg = load_config(None)
    cfg["assignment"].update(assignment)
    clf = RelicLCAClassifier(tax, cfg)
    out = clf.classify_groups_with_em(iter([("t", [_hit(taxid)])]), sample_id="s", em_iterations=0)
    return out[-1]


def test_shipped_default_is_off(tax):
    assert load_config(None)["assignment"]["placeholder_lift"] == "off"
    r = _call(tax, "2865737")
    assert r.assigned_taxid == "2865737" and "placeholder_lift" not in r.status


def test_is_placeholder_and_ancestor(tax):
    assert tax.is_placeholder("2865737") and tax.is_placeholder("5001") and tax.is_placeholder("8001")
    assert not tax.is_placeholder("9843") and not tax.is_placeholder("5002")
    assert not tax.is_placeholder("1579310")  # no-rank container itself is not species-or-below
    assert tax.nearest_non_placeholder_ancestor("2865737") == "9835"
    assert tax.nearest_non_placeholder_ancestor("5001") == "9836"
    assert tax.nearest_non_placeholder_ancestor("8001") == "2"
    assert tax.nearest_non_placeholder_ancestor("9843") == "9835"


@pytest.mark.parametrize("mode", ["unplaced", "all"])
def test_unplaced_placeholder_lifted_to_family(tax, mode):
    r = _call(tax, "2865737", placeholder_lift=mode)
    assert r.assigned_taxid == "9835"
    assert "placeholder_lift:Camelidae sp. PDM-2021->Camelidae" in r.status


def test_genus_placed_placeholder_only_lifted_in_all_mode(tax):
    assert _call(tax, "5001", placeholder_lift="unplaced").assigned_taxid == "5001"
    assert _call(tax, "5001", placeholder_lift="all").assigned_taxid == "9836"


def test_non_placeholder_call_untouched(tax):
    r = _call(tax, "9843", placeholder_lift="all")
    assert r.assigned_taxid == "9843" and "placeholder_lift" not in r.status


def test_streaming_path_also_lifts(tax):
    cfg = load_config(None)
    cfg["assignment"]["placeholder_lift"] = "all"
    clf = RelicLCAClassifier(tax, cfg)
    out = clf.classify_groups_with_em(iter([("t", [_hit("2865737")])]), sample_id="s", em_iterations=2)
    assert out[-1].assigned_taxid == "9835"


def test_invalid_mode_rejected(tax):
    with pytest.raises(ValueError):
        RelicLCAClassifier(tax, {"assignment": {"placeholder_lift": "bogus"}})
