"""W59 P0: (1) ViewerDB.reads() query-plan fix (unary plus on sample_id / drop the clause for a full
selection), (2) the `topn` cache (per sample x taxon top-500 rowids) used by reads(ordered, limit<=500),
(3) the shared sidecar/registry behaviour of several caches.  No Qt here."""
from __future__ import annotations

import json
import sqlite3
import shutil
from pathlib import Path

import pytest

import test_w59_gui_cache_assembly as base
from fillet import gui_cache as gc
from fillet.viewer_sqlite import ViewerDB


# ── (1) query plan regression ────────────────────────────────────────────────────────

def _big_table_like_a_fillet(tmp_path, n=30000):
    """Same read_assignment DDL/indexes as a real .fillet, many rows, ONE sample, no sqlite_stat1."""
    reads, summaries = base._dataset()
    src = base._write(tmp_path / "schema.fillet", reads, summaries, gui_cache_assembly=False, gui_cache_topn=False)
    s = sqlite3.connect(str(src))
    ddl = [r[0] for r in s.execute("SELECT sql FROM sqlite_master WHERE tbl_name='read_assignment' AND sql IS NOT NULL")]
    s.close()
    c = sqlite3.connect(":memory:")
    for d in ddl:
        c.execute(d)
    import random
    rnd = random.Random(3)
    c.executemany(
        "INSERT INTO read_assignment(read_key,read_id,sample_id,assigned_taxid,assigned_name,assigned_rank,posterior,"
        "entropy,status,reason,read_len,read_sequence,payload_json,best_subject_id) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [(f"k{i}", f"r{i}", "S1", str(rnd.randint(1, 300)), "", "", rnd.random(), 0.1, "ok", "", 50, "ACGT", "{}", "a")
         for i in range(n)])
    return c


def _plan(con, sql, params):
    return " | ".join(r[3] for r in con.execute("EXPLAIN QUERY PLAN " + sql, params))


def test_unplussed_query_picks_the_sample_index_and_the_fix_does_not(tmp_path):
    c = _big_table_like_a_fillet(tmp_path)
    # (W58 measured the un-plussed form choosing idx_read_sample on the real 10 GB file; on this synthetic table the
    # planner's choice depends on its default statistics, so only the FIXED form is asserted.)
    sql, params = ViewerDB._append_sample_clause(
        "SELECT payload_json FROM read_assignment WHERE assigned_taxid IN (?)", ["5"], ["S1"])
    plan = _plan(c, sql, params)
    assert "idx_read_sample" not in plan and "idx_read_taxid" in plan
    sql, params = ViewerDB._append_sample_clause(
        "SELECT payload_json FROM read_assignment WHERE assigned_taxid IN (?)", ["5"], "S1")
    assert "idx_read_sample" not in _plan(c, sql + " ORDER BY posterior DESC, read_len DESC", params)


def test_reads_full_selection_omits_the_sample_clause_and_partial_keeps_plus(tmp_path):
    reads, summaries = base._dataset(extra_samples=("S2",))
    f = base._write(tmp_path / "m.fillet", reads, summaries, gui_cache_assembly=False, gui_cache_topn=False)
    db = ViewerDB(f)
    seen = []
    db.con.set_trace_callback(seen.append)
    all_rows = db.reads(["1001"], sample=["S1", "S2"], limit=None, ordered=False)
    sql_all = [s for s in seen if "FROM read_assignment WHERE assigned_taxid IN" in s]
    assert sql_all and "sample_id" not in sql_all[-1]
    seen.clear()
    one = db.reads(["1001"], sample=["S1"], limit=None, ordered=False)
    sql_one = [s for s in seen if "FROM read_assignment WHERE assigned_taxid IN" in s]
    assert "+sample_id IN" in sql_one[-1]
    assert {r["sample_id"] for r in one} == {"S1"} and {r["sample_id"] for r in all_rows} == {"S1", "S2"}
    assert len(all_rows) == 2 * len(one)
    assert db.reads(["1001"], sample=[], limit=None) == []
    db.close()


# ── (2) topn cache ───────────────────────────────────────────────────────────────────

def _mk(tmp_path, name="t.fillet", **kw):
    reads, summaries = base._dataset(extra_samples=("S2",))
    # distinct posteriors so the order is unambiguous
    for i, r in enumerate(reads):
        r.posterior = 0.5 + (i % 997) / 2000.0 + i * 1e-7
    return base._write(tmp_path / name, reads, summaries, **kw), reads


def test_hook_writes_topn_and_tool_builds_identical_rows(tmp_path):
    hooked, reads = _mk(tmp_path, "h.fillet")
    legacy, _ = _mk(tmp_path, "l.fillet", gui_cache_assembly=False, gui_cache_topn=False)
    assert "gui_topn_reads" in base._tables(hooked) and "gui_topn_reads" not in base._tables(legacy)
    rep = gc.build_topn_from_file(str(legacy), gc.BuildOptions())
    assert rep.status == "built" and rep.extra["index_only"]
    a = sqlite3.connect(str(hooked))
    b = sqlite3.connect(str(legacy) + ".guicache")
    try:
        q = "SELECT sample_id, taxid, rk, read_rowid, posterior FROM gui_topn_reads ORDER BY 1,2,3"
        assert a.execute(q).fetchall() == b.execute(q).fetchall() and a.execute(q).fetchall()
    finally:
        a.close()
        b.close()


def test_reads_from_topn_equals_live_for_leaf_internal_root_and_sample_subset(tmp_path):
    f, _ = _mk(tmp_path)
    cached_db = ViewerDB(f)
    live_db = ViewerDB(f)
    live_db._reads_from_topn = lambda *a, **k: None          # force the live SQL
    cases = [(["1001"], ["S1"]), (["1001"], ["S1", "S2"]), (["100"], ["S1", "S2"]), (["1"], ["S1", "S2"]),
             (["1"], ["S2"]), (["3000"], "S1"), (["1002", "1003"], "__ALL__")]
    for taxids, smp in cases:
        for limit in (1, 7, 500):
            got = cached_db.reads(taxids, sample=smp, limit=limit)
            want = live_db.reads(taxids, sample=smp, limit=limit)
            assert [(r["read_id"], r["sample_id"]) for r in got] == [(r["read_id"], r["sample_id"]) for r in want], (taxids, smp, limit)
    assert cached_db.gui_cache_handle().has("topn")
    cached_db.close()
    live_db.close()


def test_topn_used_only_for_ordered_small_limits(tmp_path):
    f, _ = _mk(tmp_path)
    db = ViewerDB(f)
    calls = []
    orig = db._reads_from_topn
    db._reads_from_topn = lambda *a, **k: (calls.append(a[2]), orig(*a, **k))[1]
    db.reads(["1001"], limit=10)
    db.reads(["1001"], limit=5000)           # above the cache depth -> live
    db.reads(["1001"], limit=10, ordered=False)
    assert calls == [10]
    db.close()


def test_topn_fallbacks_missing_stale_partial_corrupt(tmp_path):
    f, _ = _mk(tmp_path, gui_cache_topn=False)
    db = ViewerDB(f)
    assert db._reads_from_topn(["1001"], "__ALL__", 5) is None           # no cache
    db.close()
    gc.build_topn_from_file(str(f), gc.BuildOptions())
    db = ViewerDB(f)
    assert db._reads_from_topn(["1001"], "__ALL__", 5)                    # sidecar attached
    db.close()
    # stale: the file changes after the sidecar was built
    con = sqlite3.connect(str(f))
    con.execute("INSERT INTO read_assignment(read_key,read_id,sample_id,assigned_taxid,assigned_name,assigned_rank,"
                "posterior,entropy,status,reason,read_len,read_sequence,payload_json,best_subject_id) "
                "VALUES('kk','rr','S1','1001','','',0.99,0.1,'assigned','',10,'ACGT','{}','AC1')")
    con.commit()
    con.close()
    db = ViewerDB(f)
    assert db._reads_from_topn(["1001"], "__ALL__", 5) is None
    assert db.gui_cache_handle().state("topn")["state"] == "stale"
    assert db.reads(["1001"], limit=5)                                    # live path still answers
    db.close()


def test_topn_corrupt_rowids_fall_back_to_live(tmp_path):
    f, _ = _mk(tmp_path)
    con = sqlite3.connect(str(f))
    con.execute("UPDATE gui_topn_reads SET read_rowid = read_rowid + 10000000 WHERE taxid='1001'")
    con.commit()
    con.close()
    db = ViewerDB(f)
    assert db._reads_from_topn(["1001"], "__ALL__", 5) is None
    assert len(db.reads(["1001"], limit=5)) == 5
    db.close()


def test_topn_check_and_corruption_detected(tmp_path):
    f, _ = _mk(tmp_path)
    assert gc.check_topn_cache(str(f))["ok"]
    con = sqlite3.connect(str(f))
    con.execute("UPDATE gui_topn_reads SET read_rowid = 1 WHERE rk = 2 AND taxid='1001'")
    con.commit()
    con.close()
    res = gc.check_topn_cache(str(f))
    assert not res["ok"] and any("1001" in m for m in res["mismatches"])


def test_hook_off_leaves_other_tables_identical_with_topn(tmp_path):
    reads, summaries = base._dataset(extra_samples=("S2",))
    on = base._write(tmp_path / "on.fillet", reads, summaries)
    off = base._write(tmp_path / "off.fillet", reads, summaries, gui_cache_assembly=False, gui_cache_topn=False)
    skip = ("assembly_candidates", "gui_cache_meta", "gui_topn_reads")
    assert base._dump(on, skip=skip) == base._dump(off, skip=skip)


def test_topn_hook_rejects_mismatched_rowids(tmp_path):
    reads, summaries = base._dataset()
    p = base._write(tmp_path / "x.fillet", reads, summaries, gui_cache_topn=False, gui_cache_assembly=False)
    con = sqlite3.connect(str(p))
    with pytest.raises(RuntimeError):
        gc.build_topn_from_assignments(con, reads[:-3])      # claims fewer reads than the table holds
    con.close()


# ── (3) several caches in one sidecar / registry ─────────────────────────────────────

def test_two_caches_share_one_sidecar_and_registry(tmp_path):
    f, _ = _mk(tmp_path, gui_cache_assembly=False, gui_cache_topn=False)
    assert gc.build_assembly_from_file(str(f), gc.BuildOptions()).status == "built"
    assert gc.build_topn_from_file(str(f), gc.BuildOptions()).status == "built"
    con = sqlite3.connect(str(f) + ".guicache")
    try:
        meta = dict(con.execute("SELECT key, value FROM gui_cache_meta"))
        assert json.loads(meta["tables"]) == ["assembly", "topn"]
        for n in ("assembly", "topn"):
            info = json.loads(meta[f"cache:{n}"])
            assert info["complete"] == 1 and info["format"] == 1 and info["source"]["max_rowid"]
        names = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        assert {"assembly_candidates", "gui_topn_reads"} <= names
    finally:
        con.close()
    assert gc.build_topn_from_file(str(f), gc.BuildOptions()).status == "skipped"
    assert gc.build_topn_from_file(str(f), gc.BuildOptions(force=True)).status == "built"
    assert gc.check_assembly_cache(str(f))["ok"] and gc.check_topn_cache(str(f))["ok"]


def test_newer_format_is_ignored_and_original_file_untouched(tmp_path):
    f, _ = _mk(tmp_path, gui_cache_assembly=False, gui_cache_topn=False)
    import hashlib
    before = hashlib.sha256(Path(f).read_bytes()).hexdigest()
    gc.build_assembly_from_file(str(f), gc.BuildOptions())
    gc.build_topn_from_file(str(f), gc.BuildOptions())
    assert hashlib.sha256(Path(f).read_bytes()).hexdigest() == before          # sidecar only
    con = sqlite3.connect(str(f) + ".guicache")
    info = json.loads(con.execute("SELECT value FROM gui_cache_meta WHERE key='cache:topn'").fetchone()[0])
    info["format"] = 99
    con.execute("UPDATE gui_cache_meta SET value=? WHERE key='cache:topn'", (json.dumps(info),))
    con.commit()
    con.close()
    db = ViewerDB(f)
    assert db.gui_cache_handle().state("topn")["state"] == "absent"
    assert db.gui_cache_handle().has("assembly")
    db.close()


def test_cli_check_and_only_topn(tmp_path, capsys):
    from fillet import cli
    f, _ = _mk(tmp_path, gui_cache_assembly=False, gui_cache_topn=False)
    assert cli.main(["add-gui-cache", str(f), "--only", "topn"]) == 0
    out = capsys.readouterr().out
    assert "topn: built" in out and "assembly" not in out
    assert cli.main(["add-gui-cache", str(f), "--only", "topn", "--check"]) == 0
    assert "topn: OK" in capsys.readouterr().out
    assert cli.main(["add-gui-cache", str(f)]) == 0                           # builds the missing assembly cache
    out2 = capsys.readouterr().out
    assert "assembly" in out2 and ": built" in out2            # W63: assembly/damage/coverage come out of one shared pass
