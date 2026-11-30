import pytest

from alnview_helpers import make_hit, random_genome
from fillet.alnview.alignment import (MM_CT, MM_DEL, MM_GA, MM_INS, MM_OTHER, decode_hit, hit_strand,
                                      pack_events, resolve_strand, revcomp, unpack_events)

G = random_genome(500, seed=3)


def comp(b):
    return {"A": "T", "C": "G", "G": "C", "T": "A"}[b]


def test_plus_strand_substitution_placement():
    ref_b = G[100 + 10 - 1]          # start1=100 -> index 10 is genome[109]
    sub = "A" if ref_b != "A" else "C"
    h = make_hit(G, 100, 40, 1, subs={10: sub})
    ar = decode_hit(h, 1)
    assert (ar.start, ar.end, ar.strand) == (100, 139, 1)
    assert ar.ref == G[99:139]
    ev = [e for e in ar.events if e.code in (MM_OTHER, MM_CT, MM_GA)]
    assert len(ev) == 1 and ev[0].pos == 110 and ev[0].ref_base == ref_b and ev[0].read_base == sub
    assert ar.ref_letters()[110] == ref_b and ar.read_letter_at(110) == sub


def test_minus_strand_is_flipped_to_forward_reference():
    h = make_hit(G, 100, 40, -1)
    assert h["sseq"] == revcomp(G[99:139])      # stored sseq is read-sense (RC of forward ref)
    ar = decode_hit(h, -1)
    assert ar.ref == G[99:139] and ar.read == G[99:139]   # forward display
    assert ar.events == []


def test_minus_strand_mismatch_position_mirrors():
    # read-sense index i corresponds to forward position end - i
    rs = revcomp(G[99:139])
    i = 3
    sub = "A" if rs[i] != "A" else "C"
    h = make_hit(G, 100, 40, -1, subs={i: sub})
    ar = decode_hit(h, -1)
    (e,) = ar.events
    assert e.pos == 139 - i
    assert e.ref_base == rs[i] and e.read_base == sub and e.read_idx == i
    assert G[e.pos - 1] == comp(rs[i])           # forward reference base at that position
    assert ar.read_letter_at(e.pos) == comp(sub)  # forward-orientation read letter


def test_minus_strand_indels():
    h = make_hit(G, 200, 30, -1, ins={5: "AC"}, dels={12})
    ar = decode_hit(h, -1)
    kinds = {e.code: e for e in ar.events}
    assert MM_INS in kinds and MM_DEL in kinds
    # coordinate span unchanged by the insertion; deletion consumes a ref base
    assert (ar.start, ar.end) == (200, 229)
    # deletion at read-sense index 12 -> forward position end - 12
    assert kinds[MM_DEL].pos == 229 - 12
    # insertion after read-sense ref index 5 -> sits after forward position end - 6
    assert kinds[MM_INS].pos == 229 - 6
    assert ar.ref.replace("-", "") == G[199:229]
    assert len(ar.ref) == len(ar.read)
    assert ar.n_gap == 3 and ar.n_mismatch == 0     # 2 inserted bases + 1 deleted ref base


def test_plus_strand_indels():
    h = make_hit(G, 200, 30, 1, ins={5: "AC"}, dels={12})
    ar = decode_hit(h, 1)
    kinds = {e.code: e for e in ar.events}
    assert kinds[MM_DEL].pos == 212
    assert kinds[MM_INS].pos == 205
    assert ar.ref.replace("-", "") == G[199:229]


def test_damage_coding_is_strand_independent():
    seg = G[299:339]
    for strand in (1, -1):
        rs = seg if strand > 0 else revcomp(seg)
        # force read-sense ref C at idx 0 and G at idx -1 by editing the reference used for the hit
        g = list(G)
        rs_list = list(rs)
        rs_list[0], rs_list[-1] = "C", "G"
        new_rs = "".join(rs_list)
        new_seg = new_rs if strand > 0 else revcomp(new_rs)
        g[299:339] = list(new_seg)
        g = "".join(g)
        h = make_hit(g, 300, 40, strand, subs={0: "T", 39: "A"})
        ar = decode_hit(h, strand)
        codes = sorted(e.code for e in ar.events)
        assert codes == [MM_CT, MM_GA]
        ct = next(e for e in ar.events if e.code == MM_CT)
        assert ct.near_end == "5p" and ct.read_idx == 0
        ga = next(e for e in ar.events if e.code == MM_GA)
        assert ga.near_end == "3p" and ga.read_idx == 39
        # on the forward axis, 5' end sits left for + and right for -
        assert (ct.pos < ga.pos) == (strand > 0)


def test_mid_read_ct_is_not_damage():
    g = list(G)
    g[319] = "C"
    g = "".join(g)
    h = make_hit(g, 300, 40, 1, subs={19: "T"})
    (e,) = decode_hit(h, 1).events
    assert e.code == MM_OTHER


def test_hit_strand_conventions():
    h = make_hit(G, 100, 40, 1)
    assert hit_strand(h) == 0                      # LAST: sstrand '+' carries no info
    assert hit_strand({**h, "query_strand": "-"}) == -1
    assert hit_strand({**h, "query_strand": "+"}) == 1
    assert hit_strand({**h, "sstart": 139, "send": 100, "sstrand": "minus"}) == -1   # BLAST style
    assert hit_strand({**h, "sstrand": "plus"}) == 1


def test_blast_style_reversed_coords_normalised():
    h = make_hit(G, 100, 40, -1)
    h["sstart"], h["send"] = h["send"], h["sstart"]
    ar = decode_hit(h)
    assert (ar.start, ar.end, ar.strand) == (100, 139, -1)


def test_resolve_strand_against_reference():
    for strand in (1, -1):
        h = make_hit(G, 100, 40, strand, subs={5: "A" if G[104] != "A" else "C"})
        assert resolve_strand(h, G[99:139]) == strand
    assert resolve_strand(make_hit(G, 100, 40, 1), G[99:130]) == 0   # wrong length


def test_event_blob_roundtrip():
    h = make_hit(G, 100, 40, -1, ins={5: "A"}, dels={12}, subs={20: "A" if revcomp(G[99:139])[20] != "A" else "C"})
    ar = decode_hit(h, -1)
    blob = pack_events(ar.events, ar.start)
    assert [(e.pos, e.code) for e in ar.events] == unpack_events(blob, ar.start)


def test_no_alignment_strings_returns_none():
    assert decode_hit({"sstart": 1, "send": 10}) is None


def test_real_extract_strands_match_blast_reference():
    """Reference letters verified once with blastdbcmd on NC_059785.1 (see P0 spec)."""
    import json
    import sqlite3
    from pathlib import Path
    p = Path(__file__).parent / "data" / "alnview_real_extract.fillet"
    if not p.exists():
        pytest.skip("real extract fixture missing")
    con = sqlite3.connect(str(p))
    found = {}
    for rid, pj in con.execute("select read_id, payload_json from read_assignment"):
        for h in json.loads(pj)["hits"]:
            if h["subject_id"].startswith("NC_059785.1"):
                found[(rid, h["sstart"], h["send"])] = h
    minus = found[("NC_059785.1:-:15573:15624:51e-2/1", 15574, 15624)]
    assert decode_hit(minus, -1).ref == "CATTATATGTTTAATCAACATTAATATTTTACTCACCATGCATATTAAGCA"
    plus = found[("NC_059785.1:+:15017:15068:51e-2/1", 15018, 15068)]
    assert decode_hit(plus, 1).ref == "CCCCAACAAACTAGGAGGTGTATTAGCCTTAGTACTCTCAATTCTCATCCT"
    # and the wrong orientation would NOT reproduce the real reference
    assert decode_hit(minus, 1).ref != "CATTATATGTTTAATCAACATTAATATTTTACTCACCATGCATATTAAGCA"
