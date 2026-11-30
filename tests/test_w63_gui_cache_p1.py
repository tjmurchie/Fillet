"""W63: precomputed `damage` and `coverage` GUI caches (gui_cache.py), their classify-time hooks, the shared single
payload pass of `fillet add-gui-cache`, the sidecar, equality with the live Damage / Coverage panel paths (leaf,
internal, merged multi-node, multi-sample) and the fallbacks.

Qt tests live in this same file (run it as ONE pytest process).
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import shutil
import sqlite3
import tempfile
import threading
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet import gui_cache as gc
from fillet.relic_lca import ReadAssignment, TaxonSummary, compute_damage_pattern
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite

SAMPLES = ("S1", "S2")


# ── synthetic builder ────────────────────────────────────────────────────────────────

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


def _damaged_pair(rng: random.Random, n: int):
    """(qseq, sseq) of length n: random reference, query with C->T near the 5' end and G->A near the 3' end."""
    s = "".join(rng.choice("ACGT") for _ in range(n))
    q = list(s)
    for i in range(min(6, n)):
        if s[i] == "C" and rng.random() < 0.5 - 0.07 * i:
            q[i] = "T"
        j = n - 1 - i
        if s[j] == "G" and rng.random() < 0.5 - 0.07 * i:
            q[j] = "A"
    if rng.random() < 0.15:                   # a gap (skipped by the damage maths)
        k = rng.randrange(8, max(9, n - 8))
        q[k] = "-"
    return "".join(q), s


def _read(taxid, acc, s0, s1, slen, rid, sample, rng, kind="ok", posterior=0.9, name="Ref"):
    n = rng.randrange(28, 70)
    hits = []
    if kind == "ok":
        q, s = _damaged_pair(rng, n)
        hits = [{"qseq": q, "sseq": s}]
    elif kind == "ext":                       # extended columns preferred over the aligned-only strings
        q, s = _damaged_pair(rng, n)
        q2, s2 = _damaged_pair(rng, n + 4)
        hits = [{"qseq": q, "sseq": s, "qseq_ext": q2, "sseq_ext": s2}]
    elif kind == "second":                    # first hit has no sequences: the second hit is used
        q, s = _damaged_pair(rng, n)
        hits = [{"qseq": "", "sseq": ""}, {"qseq": q, "sseq": s}]
    elif kind == "mismatch":                  # unequal lengths: skipped by compute_damage_pattern, still counts as a read
        hits = [{"qseq": "ACGT" * 5, "sseq": "ACG"}]
    elif kind == "nolen":                     # read_len 0: the length comes from the read sequence
        q, s = _damaged_pair(rng, n)
        hits = [{"qseq": q, "sseq": s}]
    seq = "ACGT" * 9
    return ReadAssignment(
        read_id=rid, sample_id=sample, assigned_taxid=taxid, assigned_name="", assigned_rank="species",
        posterior=posterior, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name=name, best_bitscore=100.0, best_pident=95.0, best_qcov=0.9,
        read_len=(0 if kind == "nolen" else n), read_sequence=seq, best_subject_id=acc, best_sstart=s0, best_send=s1,
        best_slen=slen, lca_taxid=taxid, lca_name="", alignment_evidence_json=json.dumps(hits))


def _summary(taxid, name, n, sample):
    return TaxonSummary(taxid=taxid, name=name, rank="species", sample_id=sample, direct_hard_reads=n,
                        direct_weighted_reads=float(n), cumulative_hard_reads=n, cumulative_weighted_reads=float(n))


def _dataset(samples=SAMPLES, seed=7):
    rng = random.Random(seed)
    reads = []
    for smp in samples:
        for i in range(0, 900, 20):
            kind = ("ok", "ok", "ext", "second", "mismatch", "nolen")[(i // 20) % 6]
            reads.append(_read("1001", "AC1", i + 1, i + 100, 1000, f"a{smp}{i}", smp, rng, kind, 0.95 - (i % 7) / 20))
        for i in range(4):
            reads.append(_read("1001", "AC1b", 1 + i, 50 + i, 800, f"am{smp}{i}", smp, rng))
        for i in range(0, 1900, 40):                                  # taxon 1002: another reference
            reads.append(_read("1002", "AC3", i + 1, i + 100, 2000, f"b{smp}{i}", smp, rng, "ok", 0.6))
        for i in range(6):                                            # taxon 1003, under the kingdom directly
            reads.append(_read("1003", "AC9", 1 + i, 60 + i, 500, f"c{smp}{i}", smp, rng))
        for i in range(0, 600, 20):                                   # reverse-strand coordinates
            reads.append(_read("3000", "AC7", i + 100, i + 1, 1000, f"d{smp}{i}", smp, rng, "ok", 0.4))
        reads.append(_read("1001", "", None, None, None, f"nc{smp}", smp, rng))           # no accession
        reads.append(_read("1001", "ACZ", None, None, 700, f"nz{smp}", smp, rng))         # accession, no coordinates
        reads.append(_read("1001", "ACE", 30, 30, 700, f"ne{smp}", smp, rng))             # a == b: not a valid interval
        reads.append(_read("0", "ACX", 1, 10, 100, f"un{smp}", smp, rng))                  # unassigned: never cached
    summaries = []
    for smp in samples:
        for t, nm in (("1001", "Canis aaa"), ("1002", "Canis bbb"), ("1003", "Felis ccc"), ("3000", "Bactus dddd")):
            n = sum(1 for r in reads if r.assigned_taxid == t and r.sample_id == smp)
            summaries.append(_summary(t, nm, n, smp))
    return reads, summaries


def _write(path, reads, summaries, **kw):
    write_viewer_sqlite(path, _tax(), reads, summaries, **kw)
    return path


@pytest.fixture()
def fillet(tmp_path):
    reads, summaries = _dataset()
    return _write(tmp_path / "t.fillet", reads, summaries)


def _tables(p):
    con = sqlite3.connect(str(p))
    try:
        return {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    finally:
        con.close()


def _dump(p, tables):
    con = sqlite3.connect(str(p))
    try:
        return {t: hashlib.sha256(repr(con.execute(f"SELECT * FROM {t} ORDER BY rowid").fetchall()).encode()).hexdigest()
                for t in tables}
    finally:
        con.close()


_CLASS_TABLES = ("read_assignment", "summary", "taxon", "read_fate_summary")


# ── (1) schema + registry + hooks ─────────────────────────────────────────────────────

def test_hook_writes_tables_and_meta(fillet):
    assert {"gui_damage_taxon", "gui_cov_ref", "gui_cov_taxon", "gui_cache_meta"} <= _tables(fillet)
    con = sqlite3.connect(str(fillet))
    try:
        meta = dict(con.execute("SELECT key, value FROM gui_cache_meta"))
        assert set(json.loads(meta["tables"])) == {"assembly", "topn", "damage", "coverage"}
        dmg = json.loads(meta["cache:damage"])
        assert dmg["complete"] == 1 and dmg["format"] == 1
        assert (dmg["params"]["n_pos"], dmg["params"]["fld_min"], dmg["params"]["fld_max"]) == (25, 25, 90)
        assert dmg["source"]["max_rowid"] == con.execute("SELECT max(rowid) FROM read_assignment").fetchone()[0]
        cov = json.loads(meta["cache:coverage"])
        assert cov["complete"] == 1 and cov["params"]["score_bins"] == 1000
        # unassigned reads ('0') are never cached; one row per (sample, taxon)
        assert con.execute("SELECT count(*) FROM gui_damage_taxon WHERE taxid='0'").fetchone()[0] == 0
        assert con.execute("SELECT count(*) FROM gui_damage_taxon").fetchone()[0] == 4 * len(SAMPLES)
    finally:
        con.close()


def test_registry_lists_new_caches():
    assert {"assembly", "topn", "damage", "coverage"} <= set(gc.REGISTRY)
    assert gc.REGISTRY["coverage"].tables == (gc.COV_REF_TABLE, gc.COV_TAXON_TABLE)
    assert gc.CACHE_FORMATS["damage"] == 1 and gc.CACHE_FORMATS["coverage"] == 1


def test_hook_off_vs_on_classification_tables_identical(tmp_path):
    reads, summaries = _dataset()
    on = _write(tmp_path / "on.fillet", reads, summaries)
    off = _write(tmp_path / "off.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False,
                 gui_cache_assembly=False, gui_cache_topn=False)
    assert _dump(on, _CLASS_TABLES) == _dump(off, _CLASS_TABLES)
    t_off = _tables(off)
    assert not ({"gui_damage_taxon", "gui_cov_ref", "gui_cov_taxon", "assembly_candidates"} & t_off)
    # only the new caches off
    only = _write(tmp_path / "only.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    assert "assembly_candidates" in _tables(only) and "gui_damage_taxon" not in _tables(only)
    assert _dump(only, _CLASS_TABLES) == _dump(on, _CLASS_TABLES)


def test_accumulator_failure_never_breaks_export(tmp_path, monkeypatch):
    reads, summaries = _dataset()

    def boom(self, *a, **k):
        raise RuntimeError("accumulator exploded")
    monkeypatch.setattr(gc.DamageAccumulator, "add", boom)
    p = _write(tmp_path / "x.fillet", reads, summaries)
    # export finished; the damage cache could not be built from the loop; the builder retried from the assignments and
    # failed again under its own SAVEPOINT -> no damage table, everything else intact
    assert "read_assignment" in _tables(p) and "gui_damage_taxon" not in _tables(p)
    assert "gui_cov_ref" in _tables(p) and "assembly_candidates" in _tables(p)


def test_config_keys_documented_and_wired():
    from importlib import resources
    txt = (Path(gc.__file__).parent / "data" / "default_config.toml").read_text()
    assert "gui_cache_damage = true" in txt and "gui_cache_coverage = true" in txt
    src = (Path(gc.__file__).parent / "cli.py").read_text()
    assert "gui_cache_damage=" in src and "gui_cache_coverage=" in src


# ── (2) damage: cache == live ─────────────────────────────────────────────────────────

def _live_groups(path, taxids, selected):
    """Exactly the live _DmgWorker path (use_cache=False)."""
    from fillet.gui.damage_panel import _DmgWorker, _N_POS
    w = _DmgWorker(str(path), list(taxids), selected, limit=None, use_cache=False)
    out = []
    w.finished.connect(lambda r: out.append(r))
    w.error.connect(lambda m: out.append(("ERR", m)))
    w.run()
    assert out and out[0] and out[0][0] != "ERR", out
    return out[0]


def _cache_groups(path, taxids, selected):
    from fillet.gui.damage_panel import _DmgWorker
    w = _DmgWorker(str(path), list(taxids), selected, limit=400, use_cache=True)
    out = []
    w.finished.connect(lambda r: out.append(r))
    w.run()
    return out[0]


def _assert_groups_equal(live, cached):
    assert [g for g, _ in live] and sorted(g for g, _ in live) == sorted(g for g, _ in cached)
    lm, cm = dict(live), dict(cached)
    for g in lm:
        a, b = lm[g], cm[g]
        assert b.get("from_cache") is True
        for k in ("ct_5p", "ga_3p", "ct_5p_n", "ga_3p_n", "n_reads", "total_reads", "fld", "fld_mean"):
            assert a[k] == b[k], (g, k)
        assert a["fld_mode"] == b["fld_mode"] or sorted(a["fld"].values())[-1] == sorted(a["fld"].values())[-2]


@pytest.mark.parametrize("taxids", [["1001"], ["100"], ["33208"], ["1"], ["1001", "3000"], ["1002", "1003"]])
@pytest.mark.parametrize("selected", [None, ["S1"], ["S1", "S2"], ["S2"]])
def test_damage_cache_equals_live(fillet, taxids, selected):
    _assert_groups_equal(_live_groups(fillet, taxids, selected), _cache_groups(fillet, taxids, selected))


def test_damage_cache_rates_match_compute_damage_pattern_directly(fillet):
    con = sqlite3.connect(str(fillet))
    try:
        alns = []
        for (pj,) in con.execute("SELECT payload_json FROM read_assignment WHERE assigned_taxid IN ('1001') "):
            p = json.loads(pj)
            for h in p["hits"]:
                q = h.get("qseq_ext") or h.get("qseq") or ""
                s = h.get("sseq_ext") or h.get("sseq") or ""
                if q and s:
                    alns.append((q, s))
                    break
        ref = compute_damage_pattern(alns, n_pos=25)
    finally:
        con.close()
    got = _cache_groups(fillet, ["1001"], None)[0][1]
    assert got["ct_5p"] == ref["ct_5p"] and got["ga_3p"] == ref["ga_3p"] and got["n_reads"] == ref["n_reads"]
    assert got["ct_5p_n"] == ref["ct_5p_n"] and got["ga_3p_n"] == ref["ga_3p_n"]
    assert sum(got["ct_5p_n"]) > 0 and max(got["ct_5p"]) > 0     # the synthetic damage is really there


def test_damage_additive_over_descendants(fillet):
    """A node is the exact sum of its descendants' rows (integers)."""
    db = ViewerDB(str(fillet))
    try:
        node = db.damage_cache_patterns(["100"], None, 25, 25, 90)[0][1]
        parts = [db.damage_cache_patterns([t], None, 25, 25, 90)[0][1] for t in ("100", "1001", "1002")]
        # "100" already includes 1001/1002 (descendants): sum of the two species equals the genus node
        a, b = (db.damage_cache_patterns([t], None, 25, 25, 90)[0][1] for t in ("1001", "1002"))
        assert node["total_reads"] == a["total_reads"] + b["total_reads"]
        assert node["ct_5p_n"] == [x + y for x, y in zip(a["ct_5p_n"], b["ct_5p_n"])]
        assert node["n_reads"] == a["n_reads"] + b["n_reads"]
        assert len(parts) == 3
    finally:
        db.con.close()


def test_damage_fallbacks_silent(fillet, tmp_path):
    db = ViewerDB(str(fillet))
    try:
        assert db.damage_cache_patterns(["__unclassified__"], None, 25, 25, 90) is None       # virtual node
        assert db.damage_cache_patterns(["1001"], None, 15, 25, 90) is None                   # other parameters
        assert db.damage_cache_patterns(["1001"], [], 25, 25, 90) == []                       # explicit empty selection
    finally:
        db.con.close()
    # no cache table at all
    reads, summaries = _dataset()
    p = _write(tmp_path / "nocache.fillet", reads, summaries, gui_cache_damage=False)
    db = ViewerDB(str(p))
    try:
        assert db.damage_cache_patterns(["1001"], None, 25, 25, 90) is None
    finally:
        db.con.close()
    # live worker still works on it
    assert _live_groups(p, ["1001"], None)


def test_damage_stale_partial_and_format_fall_back(fillet):
    for patch in ("stale", "partial", "format"):
        con = sqlite3.connect(str(fillet))
        try:
            info = json.loads(con.execute("SELECT value FROM gui_cache_meta WHERE key='cache:damage'").fetchone()[0])
            orig = json.loads(json.dumps(info))
            if patch == "stale":
                info["source"]["max_rowid"] = 1
            elif patch == "partial":
                info["complete"] = 0
            else:
                info["format"] = 99
            con.execute("UPDATE gui_cache_meta SET value=? WHERE key='cache:damage'", (json.dumps(info),))
            con.commit()
        finally:
            con.close()
        db = ViewerDB(str(fillet))
        try:
            assert db.damage_cache_patterns(["1001"], None, 25, 25, 90) is None, patch
        finally:
            db.con.close()
        con = sqlite3.connect(str(fillet))
        con.execute("UPDATE gui_cache_meta SET value=? WHERE key='cache:damage'", (json.dumps(orig),))
        con.commit()
        con.close()
    db = ViewerDB(str(fillet))
    try:
        assert db.damage_cache_patterns(["1001"], None, 25, 25, 90)
    finally:
        db.con.close()


# ── (3) coverage: cache == live ───────────────────────────────────────────────────────

def _live_cov(path, taxids, selected):
    from fillet.gui.coverage_panel import _CovWorker
    w = _CovWorker(str(path), list(taxids), selected, 100000, use_cache=False)
    out = []
    w.finished.connect(lambda r: out.append(r))
    w.error.connect(lambda m: out.append({"ERR": m}))
    w.run()
    assert "ERR" not in out[0], out
    return out[0]


def _cache_cov(path, taxids, selected):
    from fillet.gui.coverage_panel import _CovWorker
    w = _CovWorker(str(path), list(taxids), selected, 2000, use_cache=True)
    out = []
    w.finished.connect(lambda r: out.append(r))
    w.run()
    return out[0]


@pytest.mark.parametrize("taxids", [["1001"], ["100"], ["33208"], ["1"], ["1001", "3000"], ["1002", "1003"]])
@pytest.mark.parametrize("selected", [None, ["S1"], ["S1", "S2"]])
def test_coverage_cache_equals_live(fillet, taxids, selected):
    from fillet.gui.coverage_panel import _coverage_score
    from fillet.coarse_coverage import depth_profile
    live, cached = _live_cov(fillet, taxids, selected), _cache_cov(fillet, taxids, selected)
    assert cached["from_cache"] is True
    # the live selected-samples path keeps reference rows without coordinates; the cache (like the unfiltered live
    # path) leaves them out
    ls = {s["subject_id"]: s for s in live["all_subjects"] if s["intervals"]}
    cs = {s["subject_id"]: s for s in cached["all_subjects"]}
    assert set(ls) == set(cs)
    assert live["total_reads"] == cached["total_reads"]
    for acc, s in ls.items():
        c = cs[acc]
        assert (c["slen"], len(c["intervals"]) <= 2000) == (int(s["slen"]), True)
        assert c["n_iv"] == len(s["intervals"])
        assert c["n_valid"] == len([iv for iv in s["intervals"] if iv["a"] < iv["b"]])
    # the coverage score: bit-identical (live loop over all intervals vs the cached exact depth bins)
    live_all = [s for s in live["all_subjects"] if s["intervals"]]
    cached_all = [s for s in cached["all_subjects"]]
    assert _coverage_score(live_all) == _coverage_score(cached_all)
    # exact per-reference depth profile for the shown references
    for c in cached["subjects"]:
        s = ls[c["subject_id"]]
        valid = [(iv["a"], iv["b"]) for iv in s["intervals"] if iv["a"] < iv["b"]]
        want = depth_profile(valid, int(s["slen"]))
        got = c["_prof"]
        assert (want is None) == (got is None)
        if want:
            assert want["cum"] == got["cum"] and want["bins"] == got["bins"] and want["n_reads"] == got["n_reads"]
            assert all(abs(x - y) < 1e-9 for x, y in zip(want["depth_x"], got["depth_x"]))
            assert abs(want["mean_depth"] - got["mean_depth"]) < 1e-12
    # ordering: references by interval count
    ns = [c["n_iv"] for c in cached["subjects"]]
    assert ns == sorted(ns, reverse=True) and len(cached["subjects"]) <= 10


def test_coverage_rect_sample_is_deterministic_and_bounded(fillet):
    a = _cache_cov(fillet, ["1"], None)
    b = _cache_cov(fillet, ["1"], None)
    assert [s["intervals"] for s in a["subjects"]] == [s["intervals"] for s in b["subjects"]]
    for s in a["subjects"]:
        assert len(s["intervals"]) <= gc.COV_MAX_RECTS


def test_coverage_fallbacks_silent(fillet, tmp_path):
    db = ViewerDB(str(fillet))
    try:
        assert db.coverage_cache_view(["__no_hits__"], None) is None
        assert db.coverage_cache_view(["1001"], [])["subjects"] == []
    finally:
        db.con.close()
    reads, summaries = _dataset()
    p = _write(tmp_path / "nocache.fillet", reads, summaries, gui_cache_coverage=False)
    db = ViewerDB(str(p))
    try:
        assert db.coverage_cache_view(["1001"], None) is None
    finally:
        db.con.close()
    live = _cache_cov(p, ["1001"], None)           # use_cache=True but no cache: live path
    assert not live.get("from_cache") and live["subjects"]


def test_coverage_corrupt_blob_falls_back(fillet):
    con = sqlite3.connect(str(fillet))
    con.execute("UPDATE gui_cov_ref SET depth_z=x'0102' WHERE taxid='1001'")
    con.commit()
    con.close()
    db = ViewerDB(str(fillet))
    try:
        assert db.coverage_cache_view(["1001"], None) is None
    finally:
        db.con.close()
    assert _cache_cov(fillet, ["1001"], None)["subjects"]        # the worker silently used the live path


# ── (4) the add-gui-cache pass: sidecar tables == hook tables; single pass; check ─────

def _cache_rows(path, schema_prefix=""):
    con = sqlite3.connect(str(path))
    try:
        out = {}
        for t in ("gui_damage_taxon", "gui_cov_ref", "gui_cov_taxon"):
            out[t] = con.execute(f"SELECT * FROM {schema_prefix}{t} ORDER BY 1,2,3").fetchall() if t != "gui_damage_taxon" \
                else con.execute(f"SELECT * FROM {schema_prefix}{t} ORDER BY 1,2").fetchall()
        return out
    finally:
        con.close()


def test_tool_tables_equal_hook_tables(fillet, tmp_path):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "bare.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    opts = gc.BuildOptions(threads=1)
    reps = gc.build_caches(str(bare), ["damage", "coverage"], opts)
    assert [r.status for r in reps] == ["built"] and reps[0].cache == "damage+coverage"
    assert reps[0].extra.get("single_pass") is True
    side = gc.sidecar_path(bare)
    assert side.exists()
    con = sqlite3.connect(str(fillet))
    hook = {
        "d": con.execute("SELECT * FROM gui_damage_taxon ORDER BY 1,2").fetchall(),
        "c": con.execute("SELECT * FROM gui_cov_ref ORDER BY 1,2,3").fetchall(),
        "t": con.execute("SELECT * FROM gui_cov_taxon ORDER BY 1,2").fetchall()}
    con.close()
    con = sqlite3.connect(str(side))
    tool = {
        "d": con.execute("SELECT * FROM gui_damage_taxon ORDER BY 1,2").fetchall(),
        "c": con.execute("SELECT * FROM gui_cov_ref ORDER BY 1,2,3").fetchall(),
        "t": con.execute("SELECT * FROM gui_cov_taxon ORDER BY 1,2").fetchall()}
    con.close()
    assert hook["d"] == tool["d"] and hook["t"] == tool["t"]
    # sidecar interval blobs hold the same intervals (compression bytes may differ in principle: compare decoded)
    assert len(hook["c"]) == len(tool["c"])
    import zlib
    for h, t in zip(hook["c"], tool["c"]):
        assert h[:8] == t[:8]
        assert (h[8] and zlib.decompress(h[8])) == (t[8] and zlib.decompress(t[8]))
        assert (h[9] and zlib.decompress(h[9])) == (t[9] and zlib.decompress(t[9]))


def test_sidecar_used_by_panels_and_original_byte_identical(tmp_path):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "bare.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    sha = hashlib.sha256(Path(bare).read_bytes()).hexdigest()
    reps = gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions())
    assert reps[0].status == "built"
    assert hashlib.sha256(Path(bare).read_bytes()).hexdigest() == sha         # the original is never touched
    _assert_groups_equal(_live_groups(bare, ["100"], None), _cache_groups(bare, ["100"], None))
    cv = _cache_cov(bare, ["100"], None)
    assert cv["from_cache"] is True


def test_single_pass_decodes_each_payload_once(tmp_path, monkeypatch):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "bare.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False,
                  gui_cache_assembly=False, gui_cache_topn=False)
    calls = {"n": 0}
    real = json.loads

    def counting(s, *a, **k):
        calls["n"] += 1
        return real(s, *a, **k)
    monkeypatch.setattr(gc.json, "loads", counting)
    n_assigned = sum(1 for r in reads if r.assigned_taxid != "0")
    reps = gc.build_caches(str(bare), ["assembly", "damage", "coverage"], gc.BuildOptions())
    assert reps[0].status == "built" and reps[0].cache == "assembly+damage+coverage"
    # one payload decode per assigned read (plus a handful of small meta/summary decodes for the competitive flags)
    assert n_assigned <= calls["n"] <= n_assigned + 3 * len(SAMPLES) + 40


def test_skip_force_partial_and_dry_run(tmp_path):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "b.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    dry = gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions(dry_run=True))
    assert dry[0].status == "dry-run" and not gc.sidecar_path(bare).exists()
    part = gc.build_caches(str(bare), ["damage"], gc.BuildOptions(limit_reads=50))
    assert part[0].status == "built" and part[0].extra["partial"] is True
    db = ViewerDB(str(bare))
    try:
        assert db.damage_cache_patterns(["1001"], None, 25, 25, 90) is None       # partial caches are never used
    finally:
        db.con.close()
    full = gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions())
    assert full[0].status == "built"
    again = gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions())
    assert again[0].status == "skipped"
    one = gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions(force=True))
    assert one[0].status == "built"
    # the assembly cache already present is not rebuilt when only the new ones are missing
    gc.build_caches(str(bare), ["assembly"], gc.BuildOptions())
    mixed = gc.build_caches(str(bare), ["assembly", "damage"], gc.BuildOptions())
    assert mixed[0].status == "skipped"


def test_only_missing_caches_are_built(tmp_path):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "b.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False,
                  gui_cache_assembly=False, gui_cache_topn=False)
    assert gc.build_caches(str(bare), ["damage"], gc.BuildOptions())[0].cache == "damage"
    reps = gc.build_caches(str(bare), ["damage", "coverage", "assembly"], gc.BuildOptions())
    assert reps[0].cache == "coverage+assembly"           # damage already valid


def test_check_equality_and_corruption_detected(tmp_path):
    reads, summaries = _dataset()
    bare = _write(tmp_path / "b.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    gc.build_caches(str(bare), ["damage", "coverage"], gc.BuildOptions())
    for name in ("damage", "coverage"):
        res = gc.REGISTRY[name].check(str(bare), n_taxa=20)
        assert res["ok"] and res["checked"] >= 4, res
    side = gc.sidecar_path(bare)
    con = sqlite3.connect(str(side))
    row = con.execute("SELECT sample_id, taxid, counts FROM gui_damage_taxon LIMIT 1").fetchone()
    blob = bytearray(row[2])
    blob[0] ^= 0x7F
    con.execute("UPDATE gui_damage_taxon SET counts=? WHERE sample_id=? AND taxid=?", (bytes(blob), row[0], row[1]))
    con.execute("UPDATE gui_cov_ref SET n_iv=n_iv+1 WHERE taxid='1001' AND accession='AC1'")
    con.commit()
    con.close()
    assert not gc.REGISTRY["damage"].check(str(bare), n_taxa=50)["ok"]
    assert not gc.REGISTRY["coverage"].check(str(bare), n_taxa=50)["ok"]


def test_cli_add_gui_cache_build_check(tmp_path, capsys):
    from fillet import cli
    reads, summaries = _dataset()
    bare = _write(tmp_path / "b.fillet", reads, summaries, gui_cache_damage=False, gui_cache_coverage=False)
    rc = cli.main(["add-gui-cache", str(bare), "--only", "damage", "--only", "coverage"])
    out = capsys.readouterr().out
    assert rc == 0 and "damage+coverage: built" in out
    rc = cli.main(["add-gui-cache", str(bare), "--only", "damage", "--only", "coverage", "--check"])
    out = capsys.readouterr().out
    assert rc == 0 and "damage: OK" in out and "coverage: OK" in out


# ── (5) merged / multi-sample behaviour ───────────────────────────────────────────────

def test_merged_file_has_no_stale_cache_use(tmp_path):
    """merge_viewer_dbs does not copy caches; a merged file runs cache-less (live) until add-gui-cache is run."""
    from fillet.viewer_sqlite import merge_viewer_dbs
    r1, s1 = _dataset(samples=("S1",), seed=1)
    r2, s2 = _dataset(samples=("S2",), seed=2)
    a = _write(tmp_path / "a.fillet", r1, s1)
    b = _write(tmp_path / "b.fillet", r2, s2)
    m = tmp_path / "m.fillet"
    merge_viewer_dbs([a, b], m)
    assert "gui_damage_taxon" not in _tables(m)
    db = ViewerDB(str(m))
    try:
        assert db.damage_cache_patterns(["100"], None, 25, 25, 90) is None
        assert db.coverage_cache_view(["100"], None) is None
    finally:
        db.con.close()
    gc.build_caches(str(m), ["damage", "coverage"], gc.BuildOptions())
    _assert_groups_equal(_live_groups(m, ["100"], None), _cache_groups(m, ["100"], None))
    _assert_groups_equal(_live_groups(m, ["100"], ["S1", "S2"]), _cache_groups(m, ["100"], ["S1", "S2"]))


# ── (6) Qt panels ─────────────────────────────────────────────────────────────────────

_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    _APP = QApplication.instance() or QApplication([])
    return _APP


def _wait(cond, ms=8000):
    from qtpy.QtCore import QCoreApplication
    import time
    t0 = time.time()
    while time.time() - t0 < ms / 1000 and not cond():
        QCoreApplication.processEvents()
        time.sleep(0.01)
    return cond()


def test_damage_panel_shows_precomputed_caption_and_recompute_button(fillet):
    _app()
    from fillet.gui.damage_panel import DamagePanel
    db = ViewerDB(str(fillet))
    try:
        p = DamagePanel()
        p.load_damage(["100"], "Canis", db, selected_samples=None)
        assert _wait(lambda: "precomputed" in p._reads_label.text())
        assert p._btn_load_all.text() == "Recompute from reads" and p._btn_load_all.isEnabled()
        assert "400" not in p._reads_label.text()
        # the button recomputes live (no cache) and then reports the entire node
        p._btn_load_all.click()
        assert _wait(lambda: p._reads_label.text() == "(all reads)")
        assert p._btn_load_all.text() == "Entire node loaded"
    finally:
        db.con.close()


def test_damage_panel_without_cache_keeps_preview_wording(tmp_path):
    _app()
    from fillet.gui.damage_panel import DamagePanel
    reads, summaries = _dataset()
    path = _write(tmp_path / "nc.fillet", reads, summaries, gui_cache_damage=False)
    db = ViewerDB(str(path))
    try:
        p = DamagePanel()
        p.load_damage(["1001"], "Canis aaa", db, selected_samples=None, limit=5)
        assert _wait(lambda: p._title_label.text().startswith("Canis aaa"))
        assert "precomputed" not in p._reads_label.text()
        assert "preview" in p._reads_label.text()
    finally:
        db.con.close()


def test_coverage_panel_default_view_uses_cache_and_cap_goes_live(fillet):
    _app()
    from fillet.gui.coverage_panel import CoveragePanel
    db = ViewerDB(str(fillet))
    try:
        p = CoveragePanel()
        p.load_coverage(["100"], "Canis", db, selected_samples=None)
        assert _wait(lambda: "precomputed" in p._title_label.text())
        assert p._score_badge.text().startswith("Cov. score")
        # picking an explicit cap in the bar reads the reads live
        p._reload_with_limit(2000)
        assert _wait(lambda: "precomputed" not in p._title_label.text() and "reads" in p._title_label.text())
    finally:
        db.con.close()


def test_coverage_panel_renders_cached_view(fillet):
    _app()
    from fillet.gui.coverage_panel import CoveragePanel
    db = ViewerDB(str(fillet))
    try:
        p = CoveragePanel()
        p.load_coverage(["33208"], "Metazoa", db, selected_samples=["S1", "S2"])
        assert _wait(lambda: "precomputed" in p._title_label.text())
        assert len(p._view._scene.items()) > 50
        assert "Render error" not in p._title_label.text()
    finally:
        db.con.close()
