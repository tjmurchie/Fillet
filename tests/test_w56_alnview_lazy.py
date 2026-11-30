"""W56: lazy per-taxon (partial) alignment index -- equivalence with the full index, incremental merge, cancel/resume."""
import sqlite3
import threading

import pytest

from alnview_helpers import make_hit, payload_for, random_genome, write_fillet
from fillet.alnview.provider import AlignmentProvider, IndexNotReady
from fillet.alnview.refseq import RefSeqProvider
from fillet.alnview.sidecar import SidecarBuilder, covered_taxa, sidecar_state

G = random_genome(5000, 3)
TAXA = (("1", "1", "root", "no rank"), ("100", "1", "Parent", "genus"), ("101", "100", "A", "species"),
        ("102", "100", "B", "species"), ("200", "1", "C", "species"))


def _payloads(n_per=40):
    out = []
    k = 0
    for tx, acc in (("101", "REF1.1"), ("102", "REF1.1"), ("200", "REF2.1"), ("100", "REF1.1")):
        for i in range(n_per):
            start = 1 + (i * 37) % 4000
            h = make_hit(G, start, 60, 1 if i % 2 else -1, acc=acc, taxid=tx)
            p = payload_for(f"{tx}_{i}", [h], taxid=tx)
            p["sample_id"] = "S1" if i % 3 else "S2"
            out.append(p)
            k += 1
    # interleave so rowid order mixes taxa
    out.sort(key=lambda p: p["read_id"].split("_")[1])
    return out


def _mk(tmp_path, name="a.fillet", with_summary=False):
    f = write_fillet(tmp_path / name, _payloads(), taxa=TAXA)
    if with_summary:
        con = sqlite3.connect(str(f))
        con.execute("CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL, flags TEXT DEFAULT '')")
        for t in ("100", "101", "102", "200"):
            con.execute("INSERT INTO summary VALUES(?,?,?,?)", (t, "S1", "{}", ""))
        con.commit()
        con.close()
    return f


def _prov(f, tmp_path, sc="x.alnidx"):
    return AlignmentProvider(f, sidecar_path=tmp_path / sc, refseq=RefSeqProvider())


def _norm_rows(path, taxids):
    """Canonical rows (ids replaced by names) for aln rows whose assigned taxid is in taxids."""
    con = sqlite3.connect(str(path))
    ph = ",".join("?" for _ in taxids)
    rows = con.execute(
        f"SELECT a.rid,a.hidx,a.htaxid,a.ataxid,c.name,a.sstart,a.send,a.strand,a.rlen,a.qs,a.qe,a.nmm,a.ngap,a.pident,"
        f"a.bits,a.post,a.best,s.name,a.mm FROM aln a JOIN acc c ON c.id=a.acc LEFT JOIN samp s ON s.id=a.samp "
        f"WHERE a.ataxid IN ({ph}) ORDER BY a.rid,a.hidx", list(taxids)).fetchall()
    con.close()
    return rows


@pytest.mark.parametrize("with_summary", [False, True])
def test_partial_equals_full_for_the_taxon(tmp_path, with_summary):
    f = _mk(tmp_path, with_summary=with_summary)
    part = _prov(f, tmp_path, "p.alnidx")
    assert part.ensure_taxon("100") is True
    assert part.taxon_ready("100") and not part.taxon_ready("200")
    assert not part.index_complete()
    full = _prov(f, tmp_path, "f.alnidx")
    assert full.ensure_index() is True
    want = _norm_rows(tmp_path / "f.alnidx", [100, 101, 102])
    got = _norm_rows(tmp_path / "p.alnidx", [100, 101, 102])
    assert got and got == want
    # the partial index holds ONLY this node's reads
    assert not _norm_rows(tmp_path / "p.alnidx", [200])
    # provider answers agree
    a = part.references_for_taxon("100", scope="assigned")
    b = full.references_for_taxon("100", scope="assigned")
    assert [(r.accession, r.n_assigned, r.breadth_bp) for r in a] == [(r.accession, r.n_assigned, r.breadth_bp) for r in b]
    ra = part.reads_in_window("100", "REF1.1", 0, 5000)
    rb = full.reads_in_window("100", "REF1.1", 0, 5000)
    key = lambda rows: sorted((r.rid, r.hidx, r.sstart, r.send, r.strand, tuple(r.events)) for r in rows)  # noqa: E731
    assert key(ra) == key(rb)
    assert part.depth_bins("100", "REF1.1", 0, 5000, 50) == full.depth_bins("100", "REF1.1", 0, 5000, 50)
    part.close()
    full.close()


def test_partial_refuses_uncovered_taxa_and_all_hits_scope(tmp_path):
    f = _mk(tmp_path)
    p = _prov(f, tmp_path)
    p.ensure_taxon("101", descendants=False)
    p._reset_sidecar_handle()
    with pytest.raises(IndexNotReady):
        p.reads_in_window("200", "REF2.1", 0, 5000)
    with pytest.raises(IndexNotReady):
        p.reads_in_window("101", "REF1.1", 0, 5000, scope="any")
    assert p.reads_in_window("101", "REF1.1", 0, 5000, descendants=False)
    p.close()


def test_incremental_merge_into_full_index_has_no_duplicates(tmp_path):
    f = _mk(tmp_path)
    p = _prov(f, tmp_path, "m.alnidx")
    p.ensure_taxon("101")
    p.ensure_taxon("200")
    assert covered_taxa(tmp_path / "m.alnidx")["done"] >= {101, 200}
    assert p.ensure_index() is True          # full build merges, skipping what the partial index already holds
    q = _prov(f, tmp_path, "f.alnidx")
    q.ensure_index()
    allx = [100, 101, 102, 200]
    assert _norm_rows(tmp_path / "m.alnidx", allx) == _norm_rows(tmp_path / "f.alnidx", allx)
    con = sqlite3.connect(str(tmp_path / "m.alnidx"))
    n, nd = con.execute("SELECT count(*), count(DISTINCT rid||'-'||hidx) FROM aln").fetchone()
    con.close()
    assert n == nd
    assert p.taxon_ready("200") and p.index_complete()
    p.close()
    q.close()


def test_cancel_and_resume_partial(tmp_path):
    f = _mk(tmp_path)
    p = _prov(f, tmp_path, "c.alnidx")
    ev = threading.Event()
    calls = []

    def prog(a, b):
        calls.append((a, b))
        if len(calls) == 3:
            ev.set()

    assert p.ensure_taxon("100", progress=prog, cancel=ev, chunk=5) is False
    assert not p.taxon_ready("100")
    assert p.ensure_taxon("100", chunk=5) is True      # resumes, no duplicates
    full = _prov(f, tmp_path, "f.alnidx")
    full.ensure_index()
    assert _norm_rows(tmp_path / "c.alnidx", [100, 101, 102]) == _norm_rows(tmp_path / "f.alnidx", [100, 101, 102])
    p.close()
    full.close()


def test_fallback_scan_when_no_taxid_index(tmp_path):
    f = _mk(tmp_path)
    con = sqlite3.connect(str(f))
    con.execute("DROP INDEX idx_read_taxid")
    con.commit()
    con.close()
    p = _prov(f, tmp_path, "s.alnidx")
    assert not p._builder().has_taxid_index()
    seen = []
    assert p.ensure_taxon("101", progress=lambda a, b: seen.append((a, b)), chunk=3) is True
    assert seen and seen[-1][0] <= seen[-1][1]
    full = _prov(f, tmp_path, "f.alnidx")
    full.ensure_index()
    assert _norm_rows(tmp_path / "s.alnidx", [101]) == _norm_rows(tmp_path / "f.alnidx", [101])
    assert not _norm_rows(tmp_path / "s.alnidx", [102, 200])
    p.close()
    full.close()


def test_stale_signature_resets_manifest(tmp_path):
    f = _mk(tmp_path)
    p = _prov(f, tmp_path, "z.alnidx")
    p.ensure_taxon("101")
    assert covered_taxa(tmp_path / "z.alnidx")["done"]
    con = sqlite3.connect(str(f))
    con.execute("UPDATE read_assignment SET posterior=0.5 WHERE rowid=1")
    con.execute("INSERT INTO read_assignment SELECT 'kx', read_id, sample_id, assigned_taxid, assigned_name, assigned_rank,"
                "posterior, entropy, status, reason, read_len, read_sequence, payload_json, best_subject_id "
                "FROM read_assignment LIMIT 1")
    con.commit()
    con.close()
    p.close()
    p2 = _prov(f, tmp_path, "z.alnidx")
    p2.ensure_taxon("200")
    done = covered_taxa(tmp_path / "z.alnidx")["done"]
    assert 200 in done and 101 not in done
    p2.close()


def test_count_node_reads_index_only(tmp_path):
    f = _mk(tmp_path)
    p = _prov(f, tmp_path)
    assert p.count_node_reads("100") == 120
    assert p.count_node_reads("200") == 40
    p.close()


def test_window_lazy_path_renders_without_prompt_and_offers_full_index(tmp_path, monkeypatch):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from fillet.gui import alignment_window as aw
    f = _mk(tmp_path)
    monkeypatch.setattr(aw, "INDEX_AUTOSTART_MAX_BYTES", 1)          # treat the tiny file as "large"
    asked = []
    monkeypatch.setattr(aw.AlignmentWindow, "_ask_build_index", lambda self, s: asked.append(s) or False)
    p = _prov(f, tmp_path, "w.alnidx")
    w = aw.AlignmentWindow(p, "100", autostart=False)
    w.start()
    for _ in range(400):
        app.processEvents()
        if w.refs:
            break
        threading.Event().wait(0.02)
    assert w.refs, "lazy path should render the taxon without the whole-file prompt"
    assert asked == []
    assert not w.index_btn.isHidden()
    assert "whole file" in w.index_btn.text().lower()
    w._taxon_worker.wait(2000)
    w.close()
    p.close()
