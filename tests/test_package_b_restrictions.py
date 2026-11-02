"""Default-off restrictions on two Package B assignment rules:
entropy_ceiling_ladder_cap_at_order (restricts unconfigured_rank_entropy_ceiling) and
entropy_pullup_skip_single_genus_named_only (restricts entropy_pullup_skip_single_genus)."""
from dataclasses import asdict

import pytest

from fillet.config import load_config
from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier
from fillet.taxonomy import Taxon, Taxonomy


def _taxonomy():
    nodes = [
        ("1", "1", "no rank", "root"),
        ("131567", "1", "cellular root", "cellular organisms"),
        ("2759", "131567", "domain", "Eukaryota"),
        ("33090", "2759", "kingdom", "Viridiplantae"),
        ("4447", "33090", "order", "Poales"),
        ("4609", "4447", "family", "Cyperaceae"),
        ("421234", "4609", "subfamily", "Cyperoideae"),
        ("1489448", "421234", "tribe", "Scirpeae"),
        ("13399", "1489448", "genus", "Scirpus"),
        ("500", "13399", "no rank", "Scirpus clade"),
        ("13398", "1489448", "genus", "Named genus"),
    ]
    for i in range(6):
        nodes.append((f"9200{i}", "500", "species", f"Scirpus sp{i}"))
    for i in range(6):
        nodes.append((f"9300{i}", "13398", "species", f"Named sp{i}"))
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in nodes}, root_taxid="1")


def _clf(**assignment):
    cfg = load_config(None)
    # Legacy behaviour made explicit: the package switch is on in the shipped config.
    cfg["assignment"]["assignment_package_b"] = False
    cfg["assignment"].update(assignment)
    return RelicLCAClassifier(_taxonomy(), cfg)


def _hit(taxid, bits, sstart):
    return Hit(read_id="t", subject_id=f"ACC{taxid}|taxid:{taxid}", taxid=str(taxid), bitscore=float(bits),
               evalue=1e-10, pident=100.0, aln_len=45, qstart=1, qend=45, qlen=45, sstart=sstart,
               send=sstart + 44, slen=16000, sstrand="+")


def _spy(clf):
    calls = []
    orig = clf._apply_entropy_pullup

    def wrapped(*a, **k):
        calls.append(a[0])
        return orig(*a, **k)

    clf._apply_entropy_pullup = wrapped
    return calls


class TestLadderCapAtOrder:
    def test_default_off(self):
        assert not _clf()._ladder_ceiling_cap_at_order

    def test_cap_stops_ladder_walk_at_order(self):
        uncapped = _clf(unconfigured_rank_entropy_ceiling=True)
        capped = _clf(unconfigured_rank_entropy_ceiling=True, entropy_ceiling_ladder_cap_at_order=True)
        # A tribe call with very high entropy: the ladder lets the pullup run; without
        # the cap it climbs past order, with it it stops there.
        assert uncapped._apply_entropy_pullup("1489448", "tribe", 99.0)[0] == "33090"
        assert capped._apply_entropy_pullup("1489448", "tribe", 99.0)[0] == "4447"

    def test_cap_leaves_configured_rank_walks_alone(self):
        uncapped = _clf(unconfigured_rank_entropy_ceiling=True)
        capped = _clf(unconfigured_rank_entropy_ceiling=True, entropy_ceiling_ladder_cap_at_order=True)
        assert capped._apply_entropy_pullup("13399", "genus", 99.0) == \
            uncapped._apply_entropy_pullup("13399", "genus", 99.0)

    def test_cap_is_inert_without_the_ladder(self):
        plain = _clf()
        capped = _clf(entropy_ceiling_ladder_cap_at_order=True)
        assert capped._apply_entropy_pullup("1489448", "tribe", 99.0) == \
            plain._apply_entropy_pullup("1489448", "tribe", 99.0)


class TestSkipSingleGenusNamedOnly:
    def test_default_off(self):
        assert not _clf()._skip_single_genus_named_only

    @staticmethod
    def _hits(prefix):
        return [_hit(f"{prefix}{i}", 100, 1000 + 10 * i) for i in range(6)]

    def test_unranked_stop_is_not_skipped_when_restricted(self):
        base = _clf(entropy_pullup_skip_single_genus=True)
        restricted = _clf(entropy_pullup_skip_single_genus=True, entropy_pullup_skip_single_genus_named_only=True)
        c_base, c_res = _spy(base), _spy(restricted)
        a_base = base.classify_read("t", self._hits("9200"), sample_id="s")
        a_res = restricted.classify_read("t", self._hits("9200"), sample_id="s")
        assert a_base.assigned_rank == "no rank" and not c_base
        assert len(c_res) == 1
        assert a_res.assigned_taxid in {a_base.assigned_taxid, "13399", "1489448"}

    def test_named_stop_is_still_skipped_when_restricted(self):
        restricted = _clf(entropy_pullup_skip_single_genus=True, entropy_pullup_skip_single_genus_named_only=True)
        calls = _spy(restricted)
        a = restricted.classify_read("t", self._hits("9300"), sample_id="s")
        assert a.assigned_name == "Named genus"
        assert not calls

    def test_restriction_inert_without_skip(self):
        plain = _clf()
        restricted = _clf(entropy_pullup_skip_single_genus_named_only=True)
        for prefix in ("9200", "9300"):
            assert asdict(plain.classify_read("t", self._hits(prefix), sample_id="s")) == \
                asdict(restricted.classify_read("t", self._hits(prefix), sample_id="s"))


@pytest.mark.parametrize("prefix", ["9200", "9300"])
def test_new_knobs_off_is_byte_identical(prefix):
    hits = [_hit(f"{prefix}{i}", 100, 1000 + 10 * i) for i in range(6)]
    default = _clf()
    explicit = _clf(entropy_ceiling_ladder_cap_at_order=False, entropy_pullup_skip_single_genus_named_only=False)
    assert asdict(default.classify_read("t", hits, sample_id="s")) == asdict(
        explicit.classify_read("t", hits, sample_id="s"))
