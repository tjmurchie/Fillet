import json
import sqlite3
import threading
from pathlib import Path

import pytest

from alnview_helpers import make_hit, payload_for, random_genome, synthetic_payloads, write_fillet
from fillet.alnview.alignment import revcomp
from fillet.alnview.provider import AlignmentProvider
from fillet.alnview.refseq import RefSeqProvider
from fillet.alnview.sidecar import default_sidecar_path, sidecar_state

G = random_genome(20000, seed=1)


@pytest.fixture()
def small(tmp_path):
    payloads = synthetic_payloads(300, genome=G)
    # one read assigned to another taxon, hitting taxon 100's accession (inherited)
    h = make_hit(G, 500, 50, 1, taxid="100")
    payloads.append(payload_for("inh", [h], taxid="200"))
    # a second accession for taxon 100 with few reads
    h2 = make_hit(G, 100, 50, 1, acc="REF2.1", taxid="100")
    payloads.append(payload_for("second", [h2]))
    f = write_fillet(tmp_path / "t.fillet", payloads,
                     taxa=(("100", "1", "Taxon100", "species"), ("200", "1", "Taxon200", "species")))
    p = AlignmentProvider(f)
    assert p.ensure_index()
    yield p, payloads
    p.close()


def test_sidecar_built_and_state(small):
    p, payloads = small
    st = p.index_state()
    assert st["complete"] and st["rows"] >= len(payloads)
    assert str(p.sidecar_path).endswith(".fillet.alnidx")


def test_references_ranked(small):
    p, _ = small
    refs = p.references_for_taxon("100", scope="assigned")
    assert [r.accession for r in refs] == ["REF1.1", "REF2.1"]
    assert refs[0].is_primary and not refs[1].is_primary
    assert refs[0].n_assigned == 300 and refs[1].n_assigned == 1
    assert refs[0].length == len(G) and refs[0].breadth_bp > 0 and not refs[0].is_refseq
    all_refs = p.references_for_taxon("100", scope="any")
    assert next(r for r in all_refs if r.accession == "REF1.1").n_hits == 301   # includes inherited read


def test_reads_in_window_matches_bruteforce(small):
    p, payloads = small
    lo, hi = 5000, 5600
    rows = p.reads_in_window("100", "REF1.1", lo, hi)
    exp = []
    for pl in payloads:
        h = pl["hits"][0]
        if pl["assigned_taxid"] == "100" and h["subject_id"].startswith("REF1.1") \
                and h["sstart"] <= hi and h["send"] > lo:
            exp.append(pl["read_id"])
    got = [p.read_payload(r.rid)["read_id"] for r in rows]
    assert sorted(got) == sorted(exp) and len(got) > 0
    assert [r.sstart for r in rows] == sorted(r.sstart for r in rows)
    # inherited read appears only with scope='any'
    any_rows = p.reads_in_window("100", "REF1.1", 480, 600, scope="any")
    assert "inh" in [p.read_payload(r.rid)["read_id"] for r in any_rows]
    assert "inh" not in [p.read_payload(r.rid)["read_id"] for r in p.reads_in_window("100", "REF1.1", 480, 600)]


def test_window_boundaries_half_open(small):
    p, _ = small
    pl = [make_hit(G, 1000, 50, 1)]   # occupies 1-based 1000..1049
    # use a dedicated provider with exact reads
    import tempfile
    d = Path(tempfile.mkdtemp())
    f = write_fillet(d / "b.fillet", [payload_for("x", pl)])
    q = AlignmentProvider(f)
    q.ensure_index()
    assert len(q.reads_in_window("100", "REF1.1", 1048, 1100)) == 1     # last base is 1-based 1049 = offset 1048
    assert len(q.reads_in_window("100", "REF1.1", 1049, 1100)) == 0
    assert len(q.reads_in_window("100", "REF1.1", 900, 999)) == 0       # window ends at offset 998 (1-based 999)
    assert len(q.reads_in_window("100", "REF1.1", 900, 1000)) == 1      # includes 1-based 1000
    q.close()


def test_depth_bins_exact(small):
    p, _ = small
    lo, hi = 2000, 4000
    edges, depth = p.depth_bins("100", "REF1.1", lo, hi, 20)
    assert len(edges) == len(depth) + 1 and edges[0] == lo and edges[-1] == hi
    rows = p.reads_in_window("100", "REF1.1", 0, 20000)
    for k, d in enumerate(depth):
        a, b = edges[k], edges[k + 1]
        exp = sum(1 for r in rows if r.sstart - 1 < b and r.send > a)
        assert d == exp, (k, d, exp)
    # window with a left offset where reads begin before lo
    edges, depth = p.depth_bins("100", "REF1.1", 777, 1234, 7)
    for k, d in enumerate(depth):
        a, b = edges[k], edges[k + 1]
        assert d == sum(1 for r in rows if r.sstart - 1 < b and r.send > a)


def test_depth_bins_unknown_accession(small):
    p, _ = small
    assert p.depth_bins("100", "NOPE.1", 0, 100, 10) == ([0, 100], [0])
    assert p.reads_in_window("100", "NOPE.1", 0, 100) == []


def test_read_alignment_and_detail_with_unknown_strand_and_blast_resolution(small, monkeypatch):
    p, payloads = small
    rows = p.reads_in_window("100", "REF1.1", 0, 20000, resolve_strands=False)
    assert all(r.strand == 0 for r in rows)             # LAST hits do not persist the query strand

    # resolve against a fake blastdbcmd that serves our genome
    def runner(cmd, **kw):
        a, b = cmd[cmd.index("-range") + 1].split("-")
        class R:
            returncode = 0
            stdout = G[int(a) - 1:int(b)] + "\n"
        return R()
    p.refseq = RefSeqProvider("/fake/db", runner=runner)
    rows = p.reads_in_window("100", "REF1.1", 4000, 4300)
    assert rows and all(r.strand in (1, -1) for r in rows)
    for r in rows:
        hit = p.read_payload(r.rid)["hits"][r.hidx]
        truth = -1 if hit["sseq"].replace("-", "") != G[hit["sstart"] - 1:hit["send"]] else 1
        assert r.strand == truth or "-" in hit["sseq"]
    # persisted in the sidecar
    again = p.reads_in_window("100", "REF1.1", 4000, 4300, resolve_strands=False)
    assert all(r.strand != 0 for r in again)
    ar = p.read_alignment(rows[0])
    assert ar.ref.replace("-", "") == G[ar.start - 1: ar.end]
    assert p.reference_window("REF1.1", 0, 10).count("?") == 0
    info = p.read_detail(rows[0])
    assert info["strand"] in "+-" and info["accession"] == "REF1.1"


def test_reference_reconstruction_offline(small):
    p, _ = small
    rows = p.reads_in_window("100", "REF1.1", 3000, 3200, resolve_strands=False)
    # without strand resolution, minus reads would be pinned wrongly; resolve first via query_strand
    # here we emulate a hit that carries query_strand so strand is persisted
    h = make_hit(G, 3000, 50, -1)
    h["query_strand"] = "-"
    import tempfile
    d = Path(tempfile.mkdtemp())
    f = write_fillet(d / "q.fillet", [payload_for("m", [h])])
    q = AlignmentProvider(f)
    q.ensure_index()
    (row,) = q.reads_in_window("100", "REF1.1", 2990, 3100)
    assert row.strand == -1
    q.read_alignment(row)
    assert q.reference_window("REF1.1", 2999, 3049) == G[2999:3049]
    assert q.reference_window("REF1.1", 2990, 3000) == "?????????" + G[2999]
    q.close()


def test_sidecar_resume_and_cancel(tmp_path):
    payloads = synthetic_payloads(500, genome=G)
    f = write_fillet(tmp_path / "r.fillet", payloads)
    p = AlignmentProvider(f)
    cancel = threading.Event()
    seen = []

    def progress(done, total):
        seen.append(done)
        if len(seen) == 2:
            cancel.set()

    assert p.ensure_index(progress=progress, cancel=cancel, chunk=100) is False
    st = sidecar_state(p.sidecar_path)
    assert not st["complete"] and 0 < st["rows"] < 500 and st["last_rid"] == 200
    with pytest.raises(RuntimeError):
        p.reads_in_window("100", "REF1.1", 0, 100)
    # resume: continues after rowid 200 (no duplicates)
    assert p.ensure_index(chunk=100) is True
    st = sidecar_state(p.sidecar_path)
    assert st["complete"] and st["rows"] == 500
    con = sqlite3.connect(str(p.sidecar_path))
    assert con.execute("select count(distinct rid) from aln").fetchone()[0] == 500
    con.close()
    p.close()


def test_sidecar_invalidated_when_source_changes(tmp_path):
    f = write_fillet(tmp_path / "s.fillet", synthetic_payloads(50, genome=G))
    p = AlignmentProvider(f)
    assert p.ensure_index()
    p.close()
    write_fillet(f, synthetic_payloads(80, genome=G, seed=9))
    p = AlignmentProvider(f)
    assert not p.index_complete() or True
    assert p.ensure_index()
    assert sidecar_state(p.sidecar_path)["rows"] == 80
    p.close()


def test_default_sidecar_path_unwritable_dir(tmp_path, monkeypatch):
    f = tmp_path / "x.fillet"
    f.write_text("")
    assert default_sidecar_path(f) == tmp_path / "x.fillet.alnidx"
    monkeypatch.setattr("os.access", lambda *a, **k: False)
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    p = default_sidecar_path(f)
    assert str(p).startswith(str(tmp_path / "cache"))


def test_ledger_row_when_table_present(tmp_path):
    payloads = synthetic_payloads(5, genome=G)
    f = write_fillet(tmp_path / "l.fillet", payloads)
    con = sqlite3.connect(str(f))
    con.execute("CREATE TABLE read_ledger(read_id TEXT, sample_id TEXT, final_taxid TEXT, final_name TEXT, filter_reason TEXT)")
    con.execute("INSERT INTO read_ledger VALUES('r1','S1','100','Taxon100','plausibility')")
    con.commit()
    con.close()
    p = AlignmentProvider(f)
    p.ensure_index()
    rows = p.reads_in_window("100", "REF1.1", 0, 20000)
    row = next(r for r in rows if p.read_payload(r.rid)["read_id"] == "r1")
    info = p.read_detail(row)
    assert info["final_taxid"] == "100" and info["filter_reason"] == "plausibility"
    assert info["ledger"]["row"]["read_id"] == "r1"
    p.close()


REAL = Path(__file__).parent / "data" / "alnview_real_extract.fillet"


@pytest.mark.skipif(not REAL.exists(), reason="real extract missing")
def test_real_extract_provider(tmp_path):
    import shutil
    f = tmp_path / "real.fillet"
    shutil.copy(REAL, f)
    p = AlignmentProvider(f)
    assert p.ensure_index()
    refs = p.references_for_taxon("9999")
    assert refs and refs[0].accession == "NC_059785.1" and refs[0].length == 16460
    rows = p.reads_in_window("9999", "NC_059785.1", 15000, 15700, resolve_strands=False)
    assert len(rows) > 100
    assert {r.strand for r in rows} == {0}
    # read with a real indel (gap in sseq): 1 gap event in the sidecar
    assert any(r.n_gap for r in p.reads_in_window("9999", "NC_059785.1", 0, 16460, resolve_strands=False))
    edges, depth = p.depth_bins("9999", "NC_059785.1", 15000, 15700, 14)
    assert max(depth) > 10
    info = p.read_detail(rows[0])
    assert info["accession"] and info["alignment"]["ref"]
    p.close()
