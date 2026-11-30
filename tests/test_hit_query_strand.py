"""The serialised per-hit payload carries the read's own alignment strand (query_strand)."""
import json
from types import SimpleNamespace

from fillet.io import Hit
from fillet.relic_lca import RelicLCAClassifier


def _stub():
    tax = SimpleNamespace(name=lambda t: f"taxon{t}", rank=lambda t: "species")
    return SimpleNamespace(taxonomy=tax, _flank_recoverer=None)


def _hit(strand):
    return Hit(read_id="r1", subject_id="s1", taxid="9", bitscore=50.0, evalue=1e-5,
               pident=99.0, aln_len=8, qstart=1, qend=8, qlen=8, sstart=10, send=17, slen=100,
               qseq="ACGTACGT", sseq="ACGTACGT", sstrand="plus", query_strand=strand)


def _rows(hits):
    out = RelicLCAClassifier._hit_details(_stub(), hits, [1.0] * len(hits), 10)
    return json.loads(out)


def test_query_strand_plus_and_minus_serialised():
    rows = _rows([_hit("+"), _hit("-")])
    assert rows[0]["query_strand"] == "+"
    assert rows[1]["query_strand"] == "-"
    assert rows[0]["sstrand"] == "plus"


def test_query_strand_missing_is_empty_string():
    assert _rows([_hit(None)])[0]["query_strand"] == ""
