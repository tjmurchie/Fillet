"""W65: annotation prefetch (annotations_fetch), the 'annotations' GUI cache, gene track provider, per-gene coverage,
the run hook and `fillet fetch-annotations`.  Everything runs against a FAKE efetch opener and synthetic GenBank
text: no test touches the network."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sqlite3
import tempfile
import threading
import time
import urllib.error
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet import annotations_fetch as af
from fillet import gui_cache as gc
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite

# ── fixtures ─────────────────────────────────────────────────────────────────────────

GENES = [  # (type, start, end, strand, gene, product)
    ("gene", 1, 70, 1, "", ""), ("tRNA", 1, 70, 1, "", "tRNA-Phe"),
    ("gene", 71, 1038, 1, "", ""), ("rRNA", 71, 1038, 1, "", "12S ribosomal RNA"),
    ("gene", 1100, 2100, 1, "ND1", ""), ("CDS", 1100, 2100, 1, "ND1", "NADH dehydrogenase subunit 1"),
    ("gene", 2200, 3000, -1, "ND2", ""), ("CDS", 2200, 3000, -1, "ND2", "NADH dehydrogenase subunit 2"),
    ("D-loop", 3500, 3900, 1, "", ""),
]


def make_gb(acc: str, version: int = 1, length: int = 4000, topology: str = "circular", genes=GENES,
            organism: str = "Canis aaa", extra: str = "") -> str:
    lines = [f"LOCUS       {acc:<16}{length:>11} bp    DNA     {topology:<8} MAM 12-APR-2023",
             f"DEFINITION  {organism} mitochondrion, complete genome.",
             f"ACCESSION   {acc}", f"VERSION     {acc}.{version}", "SOURCE      mitochondrion",
             f"  ORGANISM  {organism}", "FEATURES             Location/Qualifiers",
             f"     source          1..{length}", f'                     /organism="{organism}"']
    for ft, a, b, strand, gene, product in genes:
        loc = f"{a}..{b}" if strand == 1 else f"complement({a}..{b})"
        lines.append(f"     {ft:<16}{loc}")
        if gene:
            lines.append(f'                     /gene="{gene}"')
        lines.append(f'                     /locus_tag="LT_{a}"')
        if product:
            lines.append(f'                     /product="{product}"')
        if ft == "CDS":
            lines.append('                     /note="long free text that wraps over'
                         ' two lines to exercise the joiner"')
    lines.append(extra.rstrip("\n")) if extra else None
    lines += ["ORIGIN", "        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt", "//"]
    return "\n".join(l for l in lines if l is not None) + "\n"


JOIN_EXTRA = ("     CDS             join(3100..3200,3300..3400)\n"
              '                     /gene="SPL"\n'
              '                     /product="spliced"')


class FakeNCBI:
    """Fake efetch opener: serves records from a dict, records the calls, can inject failures."""

    def __init__(self, records: dict, failures=()):
        self.records = records            # "NC_000101.1" -> text
        self.calls = []                   # list of (list of ids, time)
        self.failures = list(failures)    # exceptions raised by the first calls
        self.t = time.monotonic

    def __call__(self, url: str, timeout: float) -> bytes:
        if url.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"):      # the reachability probe
            return b'{"result":{}}'
        assert url.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"), url
        ids = url.split("id=")[1].split("&")[0].split(",")
        self.calls.append((ids, self.t()))
        if self.failures:
            raise self.failures.pop(0)
        out = []
        for i in ids:
            if i in self.records:
                out.append(self.records[i])
            else:
                base = i.rsplit(".", 1)[0]
                for k, v in self.records.items():
                    if k.rsplit(".", 1)[0] == base:
                        out.append(v)
        return "".join(out).encode()


class FakeClock:
    def __init__(self):
        self.t = 100.0
        self.sleeps = []

    def now(self):
        return self.t

    def sleep(self, s):
        self.sleeps.append(s)
        self.t += s


ACCS = {"1001": "NC_000101.1", "1002": "NC_000102.1", "3000": "NC_000103.1"}


def _tax() -> Taxonomy:
    nodes = ("1\t|\t1\t|\tno rank\t|\n33208\t|\t1\t|\tkingdom\t|\n100\t|\t33208\t|\tgenus\t|\n"
             "1001\t|\t100\t|\tspecies\t|\n1002\t|\t100\t|\tspecies\t|\n1003\t|\t33208\t|\tspecies\t|\n"
             "2\t|\t1\t|\tsuperkingdom\t|\n3000\t|\t2\t|\tspecies\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n33208\t|\tMetazoa\t|\t\t|\tscientific name\t|\n"
             "100\t|\tCanis\t|\t\t|\tscientific name\t|\n1001\t|\tCanis aaa\t|\t\t|\tscientific name\t|\n"
             "1002\t|\tCanis bbb\t|\t\t|\tscientific name\t|\n1003\t|\tFelis ccc\t|\t\t|\tscientific name\t|\n"
             "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n3000\t|\tBactus dddd\t|\t\t|\tscientific name\t|\n")
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(nodes)
        (Path(d) / "names.dmp").write_text(names)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _read(taxid, acc, s0, s1, slen, rid, sample="S1"):
    return ReadAssignment(
        read_id=rid, sample_id=sample, assigned_taxid=taxid, assigned_name="", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="Ref", best_bitscore=100.0, best_pident=95.0, best_qcov=0.9,
        read_len=60, read_sequence="ACGT" * 15, best_subject_id=acc, best_sstart=s0, best_send=s1, best_slen=slen,
        lca_taxid=taxid, lca_name="", alignment_evidence_json=json.dumps([]))


def _dataset():
    reads = []
    for i in range(30):                           # taxon 1001: 30 reads on its primary reference, covering 1..4000
        reads.append(_read("1001", ACCS["1001"], 1 + i * 120, 60 + i * 120, 4000, f"a{i}"))
    for i in range(4):
        reads.append(_read("1001", "NC_000111.1", 1 + i, 50 + i, 800, f"am{i}"))   # secondary reference
    for i in range(12):
        reads.append(_read("1002", ACCS["1002"], 1000 + i * 40, 1059 + i * 40, 4000, f"b{i}"))
    for i in range(4):                            # below the 10-read gate: not shown by the viewer
        reads.append(_read("1003", "NC_000109.1", 1 + i, 60 + i, 500, f"c{i}"))
    for i in range(15):                           # a "nuclear chromosome": too large to fetch
        reads.append(_read("3000", ACCS["3000"], 1 + i * 100, 100 + i * 100, 5_000_000, f"d{i}"))
    summaries = []
    for t, nm in (("1001", "Canis aaa"), ("1002", "Canis bbb"), ("1003", "Felis ccc"), ("3000", "Bactus dddd")):
        n = sum(1 for r in reads if r.assigned_taxid == t)
        summaries.append(TaxonSummary(taxid=t, name=nm, rank="species", sample_id="S1", direct_hard_reads=n,
                                      direct_weighted_reads=float(n), cumulative_hard_reads=n,
                                      cumulative_weighted_reads=float(n)))
    return reads, summaries


def _write(path, **kw):
    reads, summaries = _dataset()
    write_viewer_sqlite(path, _tax(), reads, summaries, **kw)
    return path


@pytest.fixture()
def fillet(tmp_path):
    return _write(tmp_path / "t.fillet")


@pytest.fixture()
def records():
    return {"NC_000101.1": make_gb("NC_000101", extra=JOIN_EXTRA), "NC_000102.1": make_gb("NC_000102", organism="Canis bbb"),
            "NC_000111.1": make_gb("NC_000111", length=800, genes=GENES[:2])}


@pytest.fixture()
def cache_dir(tmp_path, monkeypatch):
    d = tmp_path / "annot_cache"
    monkeypatch.setenv("FILLET_ANNOT_CACHE", str(d))
    return d


def _settings(cache, **kw):
    st = af.AnnotSettings(cache_dir=str(cache), **kw)
    return st


# ── (1) parsing ──────────────────────────────────────────────────────────────────────

def test_parse_features_and_header():
    h, rows = af.parse_record(make_gb("NC_000101", extra=JOIN_EXTRA))
    assert h == {"accession": "NC_000101", "version": 1, "organism": "Canis aaa", "length_bp": 4000,
                 "topology": "circular", "status": "OK"}
    types = {r["feature_type"] for r in rows}
    assert types == {"gene", "tRNA", "rRNA", "CDS", "D-loop"}              # 'source' dropped
    nd2 = [r for r in rows if r["feature_type"] == "CDS" and r["gene"] == "ND2"][0]
    assert (nd2["start"], nd2["end"], nd2["strand"]) == (2200, 3000, -1)
    assert nd2["product"] == "NADH dehydrogenase subunit 2" and nd2["locus_tag"] == "LT_2200"
    assert nd2["note"].startswith("long free text") and "joiner" in nd2["note"]
    spl = [r for r in rows if r["gene"] == "SPL"][0]
    assert (spl["start"], spl["end"], spl["segments"]) == (3100, 3400, "3100..3200;3300..3400")
    trna = [r for r in rows if r["feature_type"] == "tRNA"][0]
    assert trna["name"] == "tRNA-Phe" and trna["gene"] == ""


def test_parse_drops_unlisted_feature_types_and_flags_no_features():
    txt = make_gb("NC_000105", genes=[("repeat_region", 1, 50, 1, "", ""), ("exon", 60, 90, 1, "x", "")])
    h, rows = af.parse_record(txt)
    assert rows == [] and h["status"] == "NO_FEATURES"
    assert af.parse_record("LOCUS x\nnothing")[0]["status"] == "PARSE_FAILED"


def test_biopython_parser_matches_builtin_when_installed():
    pytest.importorskip("Bio")
    txt = make_gb("NC_000101")
    key = lambda r: (r["feature_type"], r["start"], r["end"], r["strand"], r["name"], r["product"], r["gene"],
                     r["locus_tag"])
    h1, r1 = af.parse_record(txt, "builtin")
    h2, r2 = af.parse_record(txt, "biopython")
    assert h1["length_bp"] == h2["length_bp"] and h1["accession"] == h2["accession"] and h1["version"] == h2["version"]
    assert sorted(map(key, r1)) == sorted(map(key, r2))


def test_split_records_and_integrity():
    a, b = make_gb("NC_000101"), make_gb("NC_000102")
    recs = af.split_records(a + b)
    assert len(recs) == 2 and all(af.record_is_valid(r) for r in recs)
    assert af.record_version(recs[1]) == "NC_000102.1"
    truncated = a.rsplit("//", 1)[0]
    assert not af.record_is_valid(truncated)
    assert not af.record_is_valid("Error: nothing here")


# ── (2) which accessions does the file show? ─────────────────────────────────────────

def test_derive_references_gate_order_and_primary(fillet):
    refs, src = af.derive_references(str(fillet))
    assert src == "assembly cache"
    accs = [r.accession for r in refs]
    assert "NC_000109.1" not in accs                      # taxon 1003 has only 4 direct reads (< 10)
    assert accs[0] == "NC_000101.1"                        # busiest taxon, primary first
    assert set(accs) == {"NC_000101.1", "NC_000111.1", "NC_000102.1", "NC_000103.1"}
    big = [r for r in refs if r.accession == "NC_000103.1"][0]
    assert big.ref_len == 5_000_000


def test_derive_references_per_taxon_top_and_file(fillet, tmp_path):
    refs, _ = af.derive_references(str(fillet), per_taxon=1)
    assert [r.accession for r in refs if r.taxid == "1001"] == ["NC_000101.1"]
    refs, _ = af.derive_references(str(fillet), mode="top", taxa_arg=1)
    assert {r.taxid for r in refs} == {"1001"}                  # the busiest taxon only
    f = tmp_path / "list.txt"
    f.write_text("# comment\n1002\nNC_000555.1\n")
    mode, arg = af.parse_taxa_arg(str(f))
    refs, _ = af.derive_references(str(fillet), mode=mode, taxa_arg=arg)
    assert [r.accession for r in refs][:1] == ["NC_000555.1"] and "NC_000102.1" in [r.accession for r in refs]
    with pytest.raises(ValueError):
        af.parse_taxa_arg("nonsense-not-a-file")


def test_derive_references_without_any_cache_uses_bounded_queries(tmp_path):
    bare = _write(tmp_path / "b.fillet", gui_cache_assembly=False, gui_cache_topn=False, gui_cache_damage=False,
                  gui_cache_coverage=False)
    refs, src = af.derive_references(str(bare))
    assert src == "bounded queries"
    assert {r.accession for r in refs} == {"NC_000101.1", "NC_000111.1", "NC_000102.1", "NC_000103.1"}
    assert refs[0].accession == "NC_000101.1" and refs[0].is_primary
    assert {r.accession: r.ref_len for r in refs}["NC_000103.1"] == 5_000_000     # lengths come along (the too-large guard works without a cache)


# ── (3) prefetch: cache keys, batches, resume, local sources ─────────────────────────

def _fetch(refs, cache, opener, clock=None, **kw):
    clock = clock or FakeClock()
    return af.prefetch_annotations(refs, cache, opener=opener, clock=clock.now, sleep=clock.sleep, **kw), clock


def test_fetch_stores_versioned_files_batches_and_resumes(tmp_path, records):
    cache = tmp_path / "c"
    net = FakeNCBI(records)
    s, _ = _fetch(["NC_000101.1", "NC_000102.1", "NC_000111.1"], cache, net, batch_size=2)
    assert (s.requested, s.fetched, s.failed, s.cached) == (3, 3, 0, 0)
    assert [len(c[0]) for c in net.calls] == [2, 1] and s.requests == 2
    assert sorted(p.name for p in cache.glob("*.gb")) == ["NC_000101.1.gb", "NC_000102.1.gb", "NC_000111.1.gb"]
    assert not list(cache.glob(".*part"))
    assert s.bytes == sum(len(v.encode()) for v in records.values())
    n_calls = len(net.calls)
    s2, _ = _fetch(["NC_000101.1", "NC_000102.1", "NC_000111.1"], cache, net)
    assert (s2.cached, s2.fetched, s2.requests) == (3, 0, 0) and len(net.calls) == n_calls      # resumable: nothing re-fetched
    # unversioned request is satisfied by the versioned file
    s3, _ = _fetch(["NC_000101"], cache, net)
    assert s3.cached == 1 and len(net.calls) == n_calls


def test_unversioned_request_is_stored_under_record_version(tmp_path, records):
    cache = tmp_path / "c"
    s, _ = _fetch(["NC_000101"], cache, FakeNCBI(records))
    assert s.fetched == 1 and (cache / "NC_000101.1.gb").is_file()
    assert annotations_provider_finds(cache, "NC_000101")


def annotations_provider_finds(cache, acc):
    from fillet.alnview.annot import GenBankCacheProvider
    assert GenBankCacheProvider(cache).is_cached(acc + ".1")          # the viewer's own provider, versioned request
    return af._Finder(cache).is_cached(acc)                           # unversioned request: newest version wins


def test_interrupted_run_resumes_from_cache(tmp_path, records):
    cache = tmp_path / "c"
    net = FakeNCBI(records, failures=[])
    refs = ["NC_000101.1", "NC_000102.1", "NC_000111.1"]
    s1, _ = _fetch(refs[:1], cache, net)                # "first run" got one record, then was killed
    assert s1.fetched == 1
    s2, _ = _fetch(refs, cache, net, batch_size=5)
    assert (s2.cached, s2.fetched) == (1, 2)
    assert net.calls[-1][0] == ["NC_000102.1", "NC_000111.1"]


def test_local_directory_gz_and_multirecord_before_network(tmp_path, records):
    cache = tmp_path / "c"
    local = tmp_path / "local"
    local.mkdir()
    (local / "NC_000101.1.gbk").write_text(records["NC_000101.1"])
    with gzip.open(local / "NC_000102.gb.gz", "wt") as fh:
        fh.write(records["NC_000102.1"])
    multi = tmp_path / "all.gbff"
    multi.write_text(make_gb("NC_000777") + records["NC_000111.1"] + make_gb("NC_000778"))
    net = FakeNCBI({})
    s, _ = _fetch(["NC_000101.1", "NC_000102.1", "NC_000111.1"], cache, net, local_dirs=[str(local), str(multi)])
    assert (s.local, s.fetched, s.requests) == (3, 0, 0) and not net.calls
    assert sorted(p.name for p in cache.glob("*.gb")) == ["NC_000101.1.gb", "NC_000102.1.gb", "NC_000111.1.gb"]
    assert af.record_is_valid((cache / "NC_000111.1.gb").read_text())
    assert not (cache / "NC_000777.1.gb").exists()            # unrequested records of a multi-record file are not imported


def test_dry_run_writes_and_requests_nothing(tmp_path, records):
    cache = tmp_path / "c"
    net = FakeNCBI(records)
    refs = [af.AccRef("NC_000101.1", ref_len=16000), af.AccRef("NC_000102.1", ref_len=16000)]
    s, _ = _fetch(refs, cache, net, dry_run=True)
    assert s.to_fetch == 2 and s.est_bytes > 0 and s.fetched == 0 and not net.calls and not cache.exists()
    assert "would be fetched" in s.line()


def test_max_records_and_too_large_are_skipped(tmp_path, records):
    cache = tmp_path / "c"
    net = FakeNCBI(records)
    refs = [af.AccRef("NC_000101.1"), af.AccRef("NC_000103.1", ref_len=5_000_000), af.AccRef("NC_000102.1")]
    s, _ = _fetch(refs, cache, net, max_records=2)
    assert (s.requested, s.skipped_budget, s.skipped_large, s.fetched) == (3, 1, 1, 1)
    assert [c[0] for c in net.calls] == [["NC_000101.1"]]


# ── (4) soft failure, retry, rate limiting ───────────────────────────────────────────

def test_offline_flag_never_touches_the_network(tmp_path, records):
    net = FakeNCBI(records)
    s, _ = _fetch(["NC_000101.1"], tmp_path / "c", net, offline=True)
    assert not net.calls and s.fetched == 0 and s.to_fetch == 1 and s.offline and "offline" in s.line()


@pytest.mark.parametrize("exc", [urllib.error.URLError("no route to host"), TimeoutError("timed out"),
                                 ConnectionResetError("reset"), OSError("boom"), ValueError("weird")])
def test_network_errors_soft_fail_and_stop_after_three_failed_requests(tmp_path, records, exc):
    cache = tmp_path / "c"
    net = FakeNCBI(records, failures=[exc] * 100)
    refs = [f"NC_0002{i:02d}.1" for i in range(12)]
    s, _ = _fetch(refs, cache, net, batch_size=2, retries=1)
    assert s.fetched == 0 and s.failed >= 3 and "consecutive" in s.aborted and not s.error
    assert len(net.calls) <= 3 * 2 + 2                       # stopped early, did not hammer 6 batches x retries
    assert not list(cache.glob("*.gb"))


def test_opener_exceptions_never_escape(tmp_path):
    def broken(url, timeout):
        raise RuntimeError("unexpected")
    s, _ = _fetch(["NC_000101.1"], tmp_path / "c", broken, retries=0)
    assert s.fetched == 0 and s.failed == 1
    s2 = af.prefetch_annotations(None, tmp_path / "c")     # even a nonsense argument is reported, not raised
    assert isinstance(s2, af.FetchSummary) and s2.error


def test_retry_with_backoff_and_retry_after(tmp_path, records):
    http429 = urllib.error.HTTPError("u", 429, "Too Many", {"Retry-After": "7"}, None)
    http503 = urllib.error.HTTPError("u", 503, "Unavailable", {}, None)
    net = FakeNCBI(records, failures=[http429, http503])
    s, clk = _fetch(["NC_000101.1"], tmp_path / "c", net, retries=3)
    assert s.fetched == 1 and s.failed == 0 and len(net.calls) == 3
    assert clk.sleeps[0] >= 7 or 7.0 in clk.sleeps                    # Retry-After honoured
    assert any(x >= 4.0 for x in clk.sleeps)                          # exponential backoff (2 * 2**1)


def test_http_404_is_not_retried(tmp_path):
    net = FakeNCBI({}, failures=[urllib.error.HTTPError("u", 404, "nf", {}, None)])
    s, _ = _fetch(["NC_000101.1"], tmp_path / "c", net, retries=3)
    assert len(net.calls) == 1 and s.failed == 1


def test_rate_limit_uses_injected_clock(tmp_path, records):
    net = FakeNCBI(records)
    clk = FakeClock()
    net.t = clk.now
    refs = [f"NC_0003{i:02d}.1" for i in range(6)]
    recs = {r: make_gb(r.split(".")[0]) for r in refs}
    net.records = recs
    s, _ = _fetch(refs, tmp_path / "c", net, clock=clk, batch_size=1)
    ts = [t for _ids, t in net.calls]
    gaps = [b - a for a, b in zip(ts, ts[1:])]
    assert s.fetched == 6 and all(g >= af.RATE_NO_KEY - 1e-9 for g in gaps)
    # with an API key the interval is shorter, but never zero (<= 10 requests/s)
    net2 = FakeNCBI({r: make_gb(r.split(".")[0]) for r in refs})
    clk2 = FakeClock()
    net2.t = clk2.now
    s2, _ = _fetch(refs, tmp_path / "c2", net2, clock=clk2, batch_size=1, api_key="SECRETKEY")
    gaps2 = [b - a for a, b in zip([t for _i, t in net2.calls], [t for _i, t in net2.calls][1:])]
    assert all(af.RATE_WITH_KEY - 1e-9 <= g < af.RATE_NO_KEY for g in gaps2)
    assert "SECRETKEY" not in json.dumps(s2.to_dict()) and "SECRETKEY" not in s2.line()


def test_url_redacts_api_key():
    f = af.Fetcher(opener=lambda u, t: b"", api_key="K123")
    assert "api_key=K123" in f.url(["A"]) and "K123" not in af.redact(f.url(["A"]))


def test_truncated_and_html_responses_are_discarded(tmp_path, records):
    cache = tmp_path / "c"
    bad = records["NC_000101.1"].rsplit("//", 1)[0]               # cut off before the terminator
    net = FakeNCBI({"NC_000101.1": bad})
    s, _ = _fetch(["NC_000101.1"], cache, net)
    assert s.fetched == 0 and s.failed == 1 and s.notfound == 0 and not list(cache.glob("*.gb"))
    html = FakeNCBI({"NC_000101.1": "<!DOCTYPE html><html>Service unavailable</html>"})
    s, _ = _fetch(["NC_000101.1"], tmp_path / "c2", html, retries=0)
    assert s.fetched == 0 and s.failed == 1 and not list((tmp_path / "c2").glob("*.gb"))
    # a damaged reply is retried next run (not negatively cached) and then succeeds
    s, _ = _fetch(["NC_000101.1"], cache, FakeNCBI({"NC_000101.1": records["NC_000101.1"]}))
    assert s.fetched == 1


def test_unknown_accession_is_negative_cached(tmp_path, records):
    cache = tmp_path / "c"
    net = FakeNCBI(records)
    s, _ = _fetch(["NC_000101.1", "NC_999999.1"], cache, net, batch_size=5)
    assert s.fetched == 1 and s.notfound == 1
    n = len(net.calls)
    s2, _ = _fetch(["NC_000101.1", "NC_999999.1"], cache, net)
    assert s2.notfound == 1 and len(net.calls) == n                  # not asked again
    s3, _ = _fetch(["NC_999999.1"], cache, net, retry_missing=True)
    assert len(net.calls) == n + 1


def test_bad_id_in_a_batch_falls_back_to_single_requests(tmp_path, records):
    class OneBad(FakeNCBI):
        def __call__(self, url, timeout):
            ids = url.split("id=")[1].split("&")[0].split(",")
            if len(ids) > 1 and "NC_000666.1" in ids:
                self.calls.append((ids, self.t()))
                raise urllib.error.HTTPError(url, 400, "Bad Request", {}, None)
            return super().__call__(url, timeout)
    net = OneBad(records)
    s, _ = _fetch(["NC_000101.1", "NC_000666.1", "NC_000102.1"], tmp_path / "c", net, batch_size=3)
    assert s.fetched == 2 and s.notfound == 1 and s.failed == 0


def test_two_workers_fetch_everything(tmp_path):
    refs = [f"NC_0004{i:02d}.1" for i in range(8)]
    net = FakeNCBI({r: make_gb(r.split(".")[0]) for r in refs})
    s, _ = _fetch(refs, tmp_path / "c", net, batch_size=2, workers=2, clock=type("C", (), {"now": time.monotonic,
                                                                                         "sleep": lambda self, x: None})())
    assert s.fetched == 8 and len(list((tmp_path / "c").glob("*.gb"))) == 8


# ── (5) probe ────────────────────────────────────────────────────────────────────────

def test_probe_ok_fail_and_never_blocks_longer_than_timeout():
    assert af.probe_network(2.0, opener=lambda u, t: b'{"result":{}}')[0] is True
    ok, why = af.probe_network(2.0, opener=lambda u, t: (_ for _ in ()).throw(urllib.error.URLError("down")))
    assert not ok and "down" in why
    ev = threading.Event()
    t0 = time.monotonic()
    ok, why = af.probe_network(0.4, opener=lambda u, t: ev.wait(30))
    assert not ok and time.monotonic() - t0 < 2.0 and "no reply" in why
    ev.set()


# ── (6) the annotations GUI cache ────────────────────────────────────────────────────

def _fill_cache(cache, records):
    for k, v in records.items():
        cache.mkdir(parents=True, exist_ok=True)
        (cache / f"{k}.gb").write_text(v)


def test_table_equals_parse_and_is_registered(fillet, tmp_path, records):
    cache = tmp_path / "gb"
    _fill_cache(cache, records)
    rep = af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(cache))
    assert rep.status == "built", rep.message
    refs, _ = af.derive_references(str(fillet))
    recs, feats = af.collect_annotation_rows([r.accession for r in refs], cache)
    con = gc._open_ro(str(fillet))
    try:
        st = gc.cache_state(con, str(fillet), "annotations")
        assert st["state"] == "present" and st["where"] == "sidecar" and st["rows"] == len(feats)
        have = con.execute(f"SELECT {','.join(af._ANN_COLS)} FROM gc.gui_annotations ORDER BY rowid").fetchall()
        assert have == [tuple(r[c] for c in af._ANN_COLS) for r in feats]
        rrows = con.execute("SELECT accession, version, length_bp, topology, status, n_features "
                            "FROM gc.gui_annotation_records ORDER BY accession").fetchall()
        assert [r[:2] for r in rrows] == [("NC_000101", 1), ("NC_000102", 1), ("NC_000111", 1)]
        info = json.loads(con.execute("SELECT value FROM gc.gui_cache_meta WHERE key='cache:annotations'").fetchone()[0])
        assert info["complete"] == 1 and info["format"] == 1 and info["params"]["n_records"] == 3
        assert info["source"]["max_rowid"] is not None
    finally:
        con.close()
    assert gc.REGISTRY["annotations"].tables == ("gui_annotations", "gui_annotation_records")
    assert gc.REGISTRY["annotations"].check(str(fillet))["ok"]


def test_build_skips_when_no_cached_records_and_writes_no_sidecar(fillet, tmp_path):
    rep = af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(tmp_path / "empty"))
    assert rep.status == "skipped" and "fetch-annotations" in rep.message
    assert not gc.sidecar_path(fillet).exists()


def test_check_detects_corruption_and_stale_file_is_ignored(fillet, tmp_path, records):
    cache = tmp_path / "gb"
    _fill_cache(cache, records)
    af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(cache))
    side = gc.sidecar_path(fillet)
    c = sqlite3.connect(str(side))
    c.execute("UPDATE gui_annotations SET end = end + 5 WHERE rowid = 3")
    c.commit()
    c.close()
    res = gc.REGISTRY["annotations"].check(str(fillet))
    assert not res["ok"] and res["mismatches"]
    # extend the file -> the sidecar no longer matches its source and the viewer ignores it
    con = sqlite3.connect(str(fillet))
    con.execute("INSERT INTO meta(key,value) VALUES('w65_touch','1')")
    con.execute("INSERT INTO read_assignment(read_key, read_id, sample_id, assigned_taxid, payload_json) "
                "VALUES('zz','zz','S1','1001','{}')")
    con.commit()
    con.close()
    db = ViewerDB(str(fillet))
    try:
        assert not db.annotation_provider().table.available()
    finally:
        db.con.close()


def test_in_memory_registry_and_add_gui_cache_cli_builds_it(fillet, tmp_path, records, monkeypatch, capsys):
    from fillet import cli
    cache = tmp_path / "gb"
    _fill_cache(cache, records)
    monkeypatch.setenv("FILLET_ANNOT_CACHE", str(cache))
    rc = cli.main(["add-gui-cache", str(fillet), "--only", "annotations"])
    out = capsys.readouterr().out
    assert rc == 0 and "annotations: built" in out


# ── (7) providers: gene track uses the table ─────────────────────────────────────────

def test_alignment_provider_gene_track_comes_from_the_table(fillet, tmp_path, records, cache_dir):
    from fillet.alnview.provider import AlignmentProvider
    cache = tmp_path / "gb"
    _fill_cache(cache, records)
    af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(cache))
    # the GenBank cache dir the viewer would otherwise read is EMPTY (FILLET_ANNOT_CACHE -> cache_dir): table only
    assert not cache_dir.exists() or not list(cache_dir.glob("*.gb"))
    prov = AlignmentProvider(str(fillet))
    try:
        assert prov.annotations.table.available() and prov.annotations.is_cached("NC_000101.1")
        feats = prov.features("NC_000101.1", 1000, 2200)
        names = {(f.feature_type, f.gene_name) for f in feats}
        assert ("CDS", "ND1") in names and ("rRNA", "12S ribosomal RNA") in names
        assert any(f.feature_type == "intergenic" for f in prov.features("NC_000101.1", 1038, 1100))
        rec = prov.annotations.record("NC_000101")                 # unversioned lookup -> latest version
        assert rec.status == "OK" and rec.length_bp == 4000 and rec.topology == "circular"
        # the stored table gives exactly what the GenBank parser gives (names, spans, strand)
        direct = _annot_features(records["NC_000101.1"], 1, 4000)
        mine = [(f.feature_type, f.gene_name, f.start, f.end, f.strand) for f in prov.features("NC_000101.1", 0, 4000)
                if f.feature_type != "intergenic"]
        theirs = [(f.feature_type, f.gene_name, f.start, f.end, f.strand) for f in direct if f.feature_type in af.FEATURE_TYPES]
        assert sorted(mine, key=repr) == sorted(theirs, key=repr)
        # an accession absent from the table falls back to the GenBank cache directory (manual-fetch path)
        assert not prov.annotations.is_cached("NC_000999.1")
        cache_dir.mkdir(parents=True, exist_ok=True)
        (cache_dir / "NC_000999.1.gb").write_text(make_gb("NC_000999"))
        assert prov.annotations.is_cached("NC_000999.1")
        assert prov.annotations.source_of("NC_000999.1") == "genbank cache"
        assert prov.features("NC_000999.1", 0, 4000)
    finally:
        prov.db.con.close()


def _annot_features(text, lo, hi):
    from fillet.alnview.annot import parse_genbank_text
    return parse_genbank_text(text).features


def test_provider_without_table_is_the_plain_genbank_cache(fillet, cache_dir, records):
    from fillet.alnview.provider import AlignmentProvider
    from fillet.alnview.annot import GenBankCacheProvider
    cache_dir.mkdir(parents=True)
    (cache_dir / "NC_000101.1.gb").write_text(records["NC_000101.1"])
    prov = AlignmentProvider(str(fillet))
    try:
        assert isinstance(prov.annotations, GenBankCacheProvider) and not prov.annotations.table.available()
        assert prov.annotations.is_cached("NC_000101.1") and prov.features("NC_000101.1", 0, 4000)
        assert not prov.annotations.is_cached("NC_000102.1")
    finally:
        prov.db.con.close()


def test_canvas_gene_track_paints_from_table(fillet, tmp_path, records, cache_dir):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from fillet.alnview.provider import AlignmentProvider
    af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(_cached(tmp_path, records)))
    prov = AlignmentProvider(str(fillet))
    try:
        is_cached = getattr(prov.annotations, "is_cached")
        assert is_cached("NC_000101.1") and prov.features("NC_000101.1", 0, 4000)      # exactly what _paint_genes calls
    finally:
        prov.db.con.close()


def _cached(tmp_path, records):
    cache = tmp_path / "gb"
    _fill_cache(cache, records)
    return cache


# ── (8) per-gene coverage ────────────────────────────────────────────────────────────

def test_gene_coverage_summary_matches_brute_force():
    from fillet.alnview.annot import parse_genbank_text
    feats = parse_genbank_text(make_gb("NC_000101", extra=JOIN_EXTRA)).features
    lo = [1, 50, 1100, 1500, 1990, 2205, 3150, 3390]
    hi = [60, 120, 1200, 1600, 2100, 2210, 3180, 3420]
    rows = af.gene_coverage_summary(feats, lo, hi)
    byname = {r["name"]: r for r in rows}

    def brute(a, b):
        depth = [0] * (b - a + 1)
        n = 0
        for x, y in zip(lo, hi):
            if y >= a and x <= b:
                n += 1
                for p in range(max(x, a), min(y, b) + 1):
                    depth[p - a] += 1
        return n, sum(1 for d in depth if d) / len(depth), sum(depth) / len(depth)
    for name, (a, b) in {"tRNA-Phe": (1, 70), "12S ribosomal RNA": (71, 1038), "ND1": (1100, 2100), "ND2": (2200, 3000)}.items():
        n, br, md = brute(a, b)
        assert byname[name]["reads"] == n and abs(byname[name]["breadth"] - br) < 1e-12
        assert abs(byname[name]["mean_depth"] - md) < 1e-12
    # the 'gene' features duplicating a CDS/RNA span are not listed twice
    assert [r["type"] for r in rows if r["name"] == "ND1"] == ["CDS"]
    # spliced feature = union of its pieces (3100..3200 and 3300..3400), reads 3150-3180 and 3390-3420 hit it
    spl = byname["SPL"]
    assert spl["length"] == 202 and spl["reads"] == 2
    assert abs(spl["breadth"] - ((3180 - 3150 + 1) + (3400 - 3390 + 1)) / 202) < 1e-12
    assert "ND1" in af.format_gene_table(rows, "all 8 reads")
    assert af.format_gene_table([]) == ""


def test_coverage_panel_tooltip_lists_genes(fillet, tmp_path, records, cache_dir):
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    from fillet.gui.coverage_panel import CoveragePanel
    af.build_annotations_table(str(fillet), gc.BuildOptions(), settings=_settings(_cached(tmp_path, records)))
    db = ViewerDB(str(fillet))
    try:
        p = CoveragePanel()
        p.load_coverage(["1001"], "Canis aaa", db, selected_samples=None)
        from qtpy.QtCore import QCoreApplication
        t0 = time.time()
        tips = []
        while time.time() - t0 < 10 and not any("Genes (" in t for t in tips):
            QCoreApplication.processEvents()
            time.sleep(0.02)
            tips = [it.toolTip() for it in p._view._left_scene.items() if hasattr(it, "toolTip")]   # left column (1.1.1)
        assert any("Genes (" in t and "ND1" in t for t in tips), tips[:5]
    finally:
        db.con.close()


# ── (9) hook, config, CLI ────────────────────────────────────────────────────────────

def test_prefetch_for_fillet_end_to_end_and_original_file_byte_identical(fillet, tmp_path, records):
    before = hashlib.sha256(Path(fillet).read_bytes()).hexdigest()
    net = FakeNCBI(records)
    clk = FakeClock()
    res = af.prefetch_for_fillet(str(fillet), _settings(tmp_path / "gb", max_records=50), opener=net, probe=True,
                                 clock=clk.now, sleep=clk.sleep)
    assert res["summary"].fetched == 3 and res["table"].startswith("built") and "annotations:" in res["line"]
    assert res["summary"].skipped_large == 1                           # the 5 Mb reference is not fetched
    assert hashlib.sha256(Path(fillet).read_bytes()).hexdigest() == before    # classification file untouched
    assert gc.sidecar_path(fillet).exists()


def test_hook_never_fails_the_run(fillet, tmp_path, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("derive exploded")
    monkeypatch.setattr(af, "derive_references", boom)
    res = af.prefetch_for_fillet(str(fillet), _settings(tmp_path / "gb"))
    assert "skipped" in res["line"] and res["summary"].error
    res = af.prefetch_for_fillet(str(tmp_path / "does_not_exist.fillet"), _settings(tmp_path / "gb"))
    assert "skipped" in res["line"] or "annotations" in res["line"]


def test_probe_failure_means_auto_mode_skips_the_network(fillet, tmp_path, records):
    def down(url, timeout):
        raise urllib.error.URLError("unreachable")
    net_calls = []
    res = af.prefetch_for_fillet(str(fillet), _settings(tmp_path / "gb"), opener=down, probe=True)
    assert res["summary"].fetched == 0 and res["summary"].offline and "probe failed" in res["line"]


def test_classification_file_identical_with_hook_on_and_off(tmp_path, records, monkeypatch):
    """The hook runs after the file is written and only adds the sidecar + the annotation cache: every table of the
    .fillet hashes identically before and after."""
    p = _write(tmp_path / "h.fillet")

    def tables(path):
        con = sqlite3.connect(str(path))
        try:
            names = sorted(r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'"))
            out = {}
            for t in names:
                try:
                    rows = con.execute(f"SELECT * FROM {t} ORDER BY rowid").fetchall()
                except sqlite3.OperationalError:          # WITHOUT ROWID table
                    rows = sorted(con.execute(f"SELECT * FROM {t}").fetchall(), key=repr)
                out[t] = hashlib.sha256(repr(rows).encode()).hexdigest()
            return out
        finally:
            con.close()
    off = tables(p)
    af.prefetch_for_fillet(str(p), _settings(tmp_path / "gb"), opener=FakeNCBI(records))
    assert tables(p) == off


def test_hook_wired_into_classify_after_the_file_and_is_guarded():
    import inspect
    from fillet import cli
    src = inspect.getsource(cli.cmd_classify)
    i_write = src.index("write_viewer_sqlite(sqlite_path")
    i_hook = src.index("annotations_fetch")
    assert i_hook > i_write and "except Exception" in src[i_hook:i_hook + 1200] and "hook_enabled" in src


def test_hook_disabled_by_config_and_env(monkeypatch):
    assert af.hook_enabled(af.settings_from_config({"annotations": {"prefetch": "auto"}})) is False   # conftest env
    monkeypatch.delenv("FILLET_NO_ANNOT_PREFETCH")
    assert af.hook_enabled(af.settings_from_config({"annotations": {"prefetch": "auto"}}))
    assert af.hook_enabled(af.settings_from_config({"annotations": {"prefetch": True}}))
    assert not af.hook_enabled(af.settings_from_config({"annotations": {"prefetch": "false"}}))
    assert not af.hook_enabled(af.settings_from_config({"annotations": {"prefetch": False}}))
    assert not af.hook_enabled(af.settings_from_config({}))                    # default = false: a run never contacts NCBI


def test_batch_move_carries_the_guicache_sidecar(tmp_path):
    """A .fillet moved into Libraries/ by a batch run takes its <file>.guicache sidecar with it (no orphan)."""
    from fillet.metagenome import _move_fillet_with_sidecars
    src = tmp_path / "S1.fillet"
    src.write_bytes(b"db")
    (tmp_path / "S1.fillet.guicache").write_bytes(b"side")
    (tmp_path / "Libraries").mkdir()
    dst = tmp_path / "Libraries" / "S1.fillet"
    _move_fillet_with_sidecars(src, dst)
    assert dst.read_bytes() == b"db"
    assert (tmp_path / "Libraries" / "S1.fillet.guicache").read_bytes() == b"side"
    assert not src.exists() and not (tmp_path / "S1.fillet.guicache").exists()
    # no sidecar present: still fine
    src2 = tmp_path / "S2.fillet"
    src2.write_bytes(b"x")
    _move_fillet_with_sidecars(src2, tmp_path / "Libraries" / "S2.fillet")
    assert (tmp_path / "Libraries" / "S2.fillet").exists()


def test_settings_parse_and_default_config_documents_the_section():
    st = af.settings_from_config({"annotations": {"max_records": "12", "local_dirs": ["/a", "/b"], "per_taxon": 0,
                                                   "batch_size": 999, "max_seconds": 5, "junk": 1}})
    assert st.max_records == 12 and st.local_dirs == ["/a", "/b"] and st.per_taxon == 1 and st.batch_size == 50
    assert af.settings_from_config({"annotations": "oops"}).prefetch == "false"
    import tomllib
    import fillet
    cfg = tomllib.loads((Path(fillet.__file__).parent / "data" / "default_config.toml").read_text())
    sec = cfg["annotations"]
    assert sec["prefetch"] == "false" and sec["max_records"] == 300 and sec["local_dirs"] == []
    assert af.settings_from_config(cfg).max_record_bp == 2_000_000


def test_cli_fetch_annotations_dry_run_offline_and_local(fillet, tmp_path, records, capsys, monkeypatch):
    from fillet import cli
    cache = tmp_path / "gb"
    local = tmp_path / "local"
    local.mkdir()
    for k, v in records.items():
        (local / f"{k}.gb").write_text(v)
    # dry run: reports, writes nothing
    rc = cli.main(["fetch-annotations", str(fillet), "--cache", str(cache), "--dry-run"])
    out = capsys.readouterr().out
    assert rc == 0 and "would be fetched" in out and not cache.exists() and not gc.sidecar_path(fillet).exists()
    # offline with local files: imported, table built, no network
    monkeypatch.setattr(af, "_default_opener", lambda *a, **k: (_ for _ in ()).throw(AssertionError("network used")))
    rc = cli.main(["fetch-annotations", str(fillet), "--cache", str(cache), "--local-dir", str(local), "--offline"])
    out = capsys.readouterr().out
    assert rc == 0 and "3 from local files" in out and "table built" in out
    assert (cache / "NC_000101.1.gb").is_file() and gc.sidecar_path(fillet).exists()
    # second run: everything cached
    rc = cli.main(["fetch-annotations", str(fillet), "--cache", str(cache), "--offline"])
    out = capsys.readouterr().out
    assert rc == 0 and "3 already cached" in out
    # errors
    assert cli.main(["fetch-annotations", str(tmp_path / "nope.fillet")]) == 1
    assert cli.main(["fetch-annotations", str(fillet), "--taxa", "bogus"]) == 2


def test_cli_offline_without_anything_is_a_summary_not_an_error(fillet, tmp_path, capsys):
    from fillet import cli
    rc = cli.main(["fetch-annotations", str(fillet), "--cache", str(tmp_path / "empty"), "--offline"])
    out = capsys.readouterr().out
    assert rc == 0 and "offline" in out and "skipped" in out
