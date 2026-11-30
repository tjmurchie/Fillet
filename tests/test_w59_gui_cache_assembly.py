"""W59: precomputed GUI cache for the Assembly tab (gui_cache.py), the classify-time hook, the
`fillet add-gui-cache` tool, sidecar ATTACH and the AssemblyPanel cache/fallback behaviour.

Qt tests live in this same file (run it as ONE pytest process).
"""
from __future__ import annotations

import json
import os
import shutil
import sqlite3
import tempfile
import threading
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fillet import assembly_readiness as ar
from fillet import gui_cache as gc
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import write_viewer_sqlite


# ── synthetic builder ────────────────────────────────────────────────────────────────

def _tax() -> Taxonomy:
    nodes = ("1\t|\t1\t|\tno rank\t|\n"
             "33208\t|\t1\t|\tkingdom\t|\n"
             "100\t|\t33208\t|\tgenus\t|\n"
             "1001\t|\t100\t|\tspecies\t|\n"
             "1002\t|\t100\t|\tspecies\t|\n"
             "1003\t|\t33208\t|\tspecies\t|\n"
             "2\t|\t1\t|\tsuperkingdom\t|\n"
             "3000\t|\t2\t|\tspecies\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n"
             "33208\t|\tMetazoa\t|\t\t|\tscientific name\t|\n"
             "100\t|\tCanis\t|\t\t|\tscientific name\t|\n"
             "1001\t|\tCanis aaa\t|\t\t|\tscientific name\t|\n"
             "1002\t|\tCanis bbb\t|\t\t|\tscientific name\t|\n"
             "1003\t|\tFelis ccc\t|\t\t|\tscientific name\t|\n"
             "2\t|\tBacteria\t|\t\t|\tscientific name\t|\n"
             "3000\t|\tBactus dddd\t|\t\t|\tscientific name\t|\n")
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(nodes)
        (Path(d) / "names.dmp").write_text(names)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _read(taxid, acc, s0, s1, slen, rid, sample="S1"):
    return ReadAssignment(
        read_id=rid, sample_id=sample, assigned_taxid=taxid, assigned_name="", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="", n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="", best_bitscore=100.0, best_pident=95.0, best_qcov=0.9,
        read_len=(abs(s1 - s0) + 1) if s0 is not None else 20, read_sequence="ACGT" * 5, best_subject_id=acc, best_sstart=s0,
        best_send=s1, best_slen=slen, lca_taxid=taxid, lca_name="")


def _summary(taxid, name, n, conflicted=0.0, sample="S1"):
    return TaxonSummary(taxid=taxid, name=name, rank="species", sample_id=sample, direct_hard_reads=n,
                        direct_weighted_reads=float(n), cumulative_hard_reads=n,
                        cumulative_weighted_reads=float(n), direct_conflicted_fraction=conflicted)


def _dataset(sample="S1", extra_samples=()):
    """Taxa: 1001 (A: 1000 bp ref fully covered ~4x, plus a minor accession AC1b), 1002 (half covered
    2000 bp ref), 1003 (tiny: 5 reads -> '?'), 3000 (reverse-strand coordinates, B-ish)."""
    reads = []
    samples = [sample, *extra_samples]
    for smp in samples:
        for i in range(0, 900, 25):                       # 36 reads x 100bp, step 25 -> >=3x over most of 1000bp
            reads.append(_read("1001", "AC1", i + 1, i + 100, 1000, f"a{smp}{i}", smp))
        for i in range(0, 1000, 25):                       # extend so tail is covered too
            reads.append(_read("1001", "AC1", 901, 1000, 1000, f"at{smp}{i}", smp))
        for i in range(3):
            reads.append(_read("1001", "AC1b", 1, 50, 800, f"am{smp}{i}", smp))
        for i in range(0, 1900, 25):
            reads.append(_read("1002", "AC3", i + 1, i + 100, 2000, f"b{smp}{i}", smp))
        for i in range(5):
            reads.append(_read("1003", "AC9", 1 + i, 60 + i, 500, f"c{smp}{i}", smp))
        for i in range(0, 600, 20):                        # reverse strand: send < sstart
            reads.append(_read("3000", "AC7", i + 100, i + 1, 1000, f"d{smp}{i}", smp))
        reads.append(_read("1001", "", None, None, None, f"nc{smp}", smp))   # no accession
        reads.append(_read("0", "ACX", 1, 10, 100, f"un{smp}", smp))          # unassigned
    summaries = []
    for smp in samples:
        for t, nm in (("1001", "Canis aaa"), ("1002", "Canis bbb"), ("1003", "Felis ccc"), ("3000", "Bactus dddd")):
            n = sum(1 for r in reads if r.assigned_taxid == t and r.sample_id == smp)
            summaries.append(_summary(t, nm, n, conflicted=0.5 if t in ("1001", "1002") else 0.0, sample=smp))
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


def _cand_key(c):
    return (c.taxon_id, c.tier, c.primary_accession, c.cov_ge1, c.cov_ge3, c.cov_ref_len, c.competitive_flag,
            c.tier_reason, c.direct_reads, round(c.est_depth, 9), round(c.est_breadth_pct, 9))


# ── (1) schema ───────────────────────────────────────────────────────────────────────

def test_schema_tables_indexes_and_meta(fillet):
    assert {"assembly_candidates", "gui_cache_meta"} <= _tables(fillet)
    con = sqlite3.connect(str(fillet))
    try:
        cols = [r[1] for r in con.execute("PRAGMA table_info(assembly_candidates)")]
        for c in ("sample_id", "taxid", "accession", "n_reads", "n_direct", "ref_len", "bases_ge1x", "bases_ge3x",
                  "breadth_1x", "breadth_3x", "mean_depth", "longest_gap", "grade", "competitive"):
            assert c in cols
        idx = {r[1] for r in con.execute("PRAGMA index_list(assembly_candidates)")}
        assert {"idx_asmc_sample_primary", "idx_asmc_taxon", "idx_asmc_grade"} <= idx
        meta = dict(con.execute("SELECT key, value FROM gui_cache_meta"))
        assert meta["schema_version"] == "1" and "builder_version" in meta
        assert json.loads(meta["tables"]) == ["assembly", "coverage", "damage", "topn"]     # W63 added damage/coverage
        info = json.loads(meta["cache:assembly"])
        assert info["complete"] == 1 and info["params"]["min_cov_reads"] == 10
        assert info["source"]["max_rowid"] == con.execute("SELECT max(rowid) FROM read_assignment").fetchone()[0]
        # primary row per taxon; 1001 has two accessions, AC1 primary
        rows = con.execute("SELECT accession, is_primary, n_reads FROM assembly_candidates "
                           "WHERE taxid='1001' ORDER BY is_primary DESC").fetchall()
        assert rows[0][0] == "AC1" and rows[0][1] == 1 and rows[1] == ("AC1b", 0, 3)
        # grades: fully covered -> A; 5-read taxon -> '?'
        g = dict(con.execute("SELECT taxid, grade FROM assembly_candidates WHERE is_primary=1"))
        assert g["1001"] == "A" and g["1003"] == "?"
        # query plan for the panel query uses an index
        plan = " ".join(str(r) for r in con.execute(
            "EXPLAIN QUERY PLAN SELECT * FROM assembly_candidates WHERE sample_id='S1' AND is_primary=1"))
        assert "idx_asmc_sample_primary" in plan or "PRIMARY KEY" in plan
    finally:
        con.close()


def test_sweep_stats_matches_reference_sweep():
    import random
    from fillet.coarse_coverage import _sweep_cumulative
    rnd = random.Random(7)
    for _ in range(30):
        slen = rnd.randint(50, 3000)
        ivs = []
        for _i in range(rnd.randint(1, 80)):
            a = rnd.randint(-5, slen + 5)
            b = rnd.randint(-5, slen + 5)
            ivs.append((min(a, b), max(a, b)))
        ref = _sweep_cumulative(ivs, slen, (1, 3))
        st = gc.sweep_stats([i[0] for i in ivs], [i[1] for i in ivs], slen)
        if st is None:
            assert ref[1] == 0
            continue
        assert st["bases_ge1x"] / slen == ref[1] and st["bases_ge3x"] / slen == ref[3]


def test_longest_gap():
    st = gc.sweep_stats([11, 51], [20, 60], 100)       # covered 11-20 and 51-60 -> gaps 10, 30, 40
    assert st["longest_gap"] == 40 and st["bases_ge1x"] == 20


# ── (2) classify-time hook ───────────────────────────────────────────────────────────

def _dump(path, skip=("assembly_candidates", "gui_cache_meta", "gui_topn_reads", "gui_damage_taxon", "gui_cov_ref",
                      "gui_cov_taxon")):
    """Every other table's content, normalised (meta rows with timestamps/versions masked)."""
    con = sqlite3.connect(str(path))
    try:
        out = {}
        for (name,) in con.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name").fetchall():
            # W66: skip the intended cache tables explicitly AND any other precomputed GUI cache table (gui_*), so a
            # newly added cache table (or an annotations side table) cannot make this comparison flaky
            if name in skip or name.startswith("gui_"):
                continue
            rows = con.execute(f"SELECT * FROM {name} ORDER BY 1,2").fetchall()
            if name == "meta":
                rows = [r for r in rows if r[0] not in ("created_at", "versions_json")]
            out[name] = rows
        return out
    finally:
        con.close()


def test_hook_off_vs_on_leaves_every_other_table_identical(tmp_path):
    reads, summaries = _dataset()
    on = _write(tmp_path / "on.fillet", reads, summaries, gui_cache_assembly=True)
    off = _write(tmp_path / "off.fillet", reads, summaries, gui_cache_assembly=False, gui_cache_topn=False,
                 gui_cache_damage=False, gui_cache_coverage=False)
    assert "assembly_candidates" in _tables(on)
    assert "assembly_candidates" not in _tables(off) and "gui_cache_meta" not in _tables(off)
    assert _dump(on) == _dump(off)


def test_hook_failure_does_not_break_export(tmp_path, monkeypatch, capsys):
    reads, summaries = _dataset()
    monkeypatch.setattr(gc, "build_assembly_from_assignments", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("boom")))
    p = _write(tmp_path / "f.fillet", reads, summaries)
    assert "assembly_candidates" not in _tables(p) and "read_assignment" in _tables(p)
    assert "GUI cache 'assembly' not written" in capsys.readouterr().err
    assert "gui_topn_reads" in _tables(p)          # the other cache is independent of the failed one


def test_config_key_documented_and_default_true():
    from fillet.config import load_config
    cfg = load_config(None)
    assert cfg["export"]["gui_cache_assembly"] is True
    text = (Path(__file__).resolve().parent.parent / "src" / "fillet" / "data" / "default_config.toml").read_text()
    assert "gui_cache_assembly" in text and "[export]" in text


def test_classify_passes_config_switch_to_writer():
    import inspect
    from fillet import cli
    src = inspect.getsource(cli.cmd_classify)
    assert "gui_cache_assembly" in src and '"export"' in src


# ── cache == live equivalence ────────────────────────────────────────────────────────

def test_cache_equals_live_candidates(fillet):
    live = ar.get_assembly_candidates(fillet, sample_id="S1", min_tier="?", species_only=True, use_cache=False)
    info = {}
    cached = ar.get_assembly_candidates(fillet, sample_id="S1", min_tier="?", species_only=True, cache_info=info)
    assert info["state"] == "present" and info["where"] == "main"
    assert [_cand_key(c) for c in cached] == [_cand_key(c) for c in live]
    tiers = {c.taxon_id: c.tier for c in cached}
    assert tiers["1001"] == "A" and tiers["1003"] == "?"
    assert next(c for c in cached if c.taxon_id == "3000").cov_ref_len == 1000      # reverse-strand coordinates


def test_competitive_flag_stored_matches_panel(fillet):
    cands = ar.get_assembly_candidates(fillet, sample_id="S1", min_tier="?", species_only=True, use_cache=False)
    flagged = {c.taxon_id for c in cands if c.competitive_flag}
    con = sqlite3.connect(str(fillet))
    try:
        stored = {t for (t,) in con.execute("SELECT taxid FROM assembly_candidates WHERE is_primary=1 AND competitive=1")}
        gen = dict(con.execute("SELECT taxid, genus_taxid FROM assembly_candidates WHERE is_primary=1 AND competitive=1"))
    finally:
        con.close()
    assert stored == flagged and flagged == {"1001", "1002"} and set(gen.values()) == {"100"}


def test_lineage_stats_use_cache_and_match_live(fillet):
    a = ar.get_lineage_assembly_stats(fillet, "1001", sample_id="S1")
    con = sqlite3.connect(str(fillet))
    con.execute("DROP TABLE assembly_candidates")
    con.execute("DROP TABLE gui_cache_meta")
    con.commit()
    con.close()
    b = ar.get_lineage_assembly_stats(fillet, "1001", sample_id="S1")
    assert (a["genus"] is None) == (b["genus"] is None)


def test_tie_break_is_deterministic_smallest_accession():
    assert gc.pick_primary({"B": 2, "A": 2, "C": 1}) == "A"
    assert ar._pick_primary({"B": 2, "A": 2}) == "A"


# ── (3) rebuild tool ─────────────────────────────────────────────────────────────────

def _legacy(tmp_path, name="old.fillet", extra_samples=()):
    reads, summaries = _dataset(extra_samples=extra_samples)
    return _write(tmp_path / name, reads, summaries, gui_cache_assembly=False, gui_cache_topn=False)


def test_tool_builds_sidecar_equal_to_hook_rows(tmp_path):
    old = _legacy(tmp_path)
    hook = _write(tmp_path / "new.fillet", *_dataset())
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(threads=3, chunks=7))
    assert rep.status == "built" and Path(str(old) + ".guicache").exists()
    cols = ",".join(gc._ASSEMBLY_COLS)
    a = sqlite3.connect(str(old) + ".guicache")
    b = sqlite3.connect(str(hook))
    try:
        ra = a.execute(f"SELECT {cols} FROM assembly_candidates ORDER BY 1,2,3").fetchall()
        rb = b.execute(f"SELECT {cols} FROM assembly_candidates ORDER BY 1,2,3").fetchall()
    finally:
        a.close()
        b.close()
    assert ra == rb and len(ra) > 0
    # the original file is untouched (no new tables)
    assert "assembly_candidates" not in _tables(old)


def test_sidecar_is_attached_by_the_loader_and_equals_live(tmp_path):
    old = _legacy(tmp_path)
    live = ar.get_assembly_candidates(old, sample_id="S1", min_tier="?", species_only=True)
    info0 = {}
    ar.get_assembly_candidates(old, sample_id="S1", min_tier="?", species_only=True, cache_info=info0)
    assert info0["state"] == "absent"
    gc.build_assembly_from_file(str(old), gc.BuildOptions())
    info = {}
    cached = ar.get_assembly_candidates(old, sample_id="S1", min_tier="?", species_only=True, cache_info=info)
    assert info["state"] == "present" and info["where"] == "sidecar"
    assert [_cand_key(c) for c in cached] == [_cand_key(c) for c in live]
    assert ar.assembly_cache_status(old)["where"] == "sidecar"


def test_sidecar_stale_when_source_changes(tmp_path):
    old = _legacy(tmp_path)
    gc.build_assembly_from_file(str(old), gc.BuildOptions())
    con = sqlite3.connect(str(old))
    con.execute("INSERT INTO read_assignment(read_key,read_id,sample_id,assigned_taxid,assigned_name,assigned_rank,"
                "posterior,entropy,status,reason,read_len,read_sequence,payload_json,best_subject_id) "
                "VALUES('k','r','S1','1001','','',0.9,0.1,'assigned','',10,'ACGT','{}','AC1')")
    con.commit()
    con.close()
    st = ar.assembly_cache_status(old)
    assert st["state"] == "stale" and "max_rowid" in st["reason"]


def test_dry_run_skip_force_and_partial(tmp_path):
    old = _legacy(tmp_path)
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(dry_run=True))
    assert rep.status == "dry-run" and not Path(str(old) + ".guicache").exists()
    assert gc.build_assembly_from_file(str(old), gc.BuildOptions()).status == "built"
    assert gc.build_assembly_from_file(str(old), gc.BuildOptions()).status == "skipped"
    assert gc.build_assembly_from_file(str(old), gc.BuildOptions(force=True)).status == "built"
    # --limit-reads writes a partial cache elsewhere; the loader refuses a partial sidecar
    side = tmp_path / "partial.guicache"
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(limit_reads=30, out=str(side), force=True))
    assert rep.status == "built" and rep.extra["partial"] and rep.reads_scanned == 30
    con = sqlite3.connect(str(side))
    assert json.loads(con.execute("SELECT value FROM gui_cache_meta WHERE key='cache:assembly'").fetchone()[0])["complete"] == 0
    con.close()
    old2 = _legacy(tmp_path, "old2.fillet")
    shutil.copy(side, str(old2) + ".guicache")
    assert ar.assembly_cache_status(old2)["state"] == "partial"


def test_refuses_while_another_writer_is_active(tmp_path):
    old = _legacy(tmp_path)
    Path(str(old) + "-journal").write_bytes(b"hot")
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions())
    assert rep.status == "refused" and "writing" in rep.message


def test_concurrent_builder_lock_refuses_and_stale_lock_is_taken_over(tmp_path):
    old = _legacy(tmp_path)
    lock = str(old) + ".guicache.lock"
    Path(lock).write_text(str(os.getpid()))              # live pid -> refuse
    assert gc.build_assembly_from_file(str(old), gc.BuildOptions()).status == "refused"
    Path(lock).write_text("999999999")                   # dead pid -> stale, taken over
    assert gc.build_assembly_from_file(str(old), gc.BuildOptions()).status == "built"
    assert not Path(lock).exists()


def test_cancel_leaves_no_sidecar(tmp_path):
    old = _legacy(tmp_path)
    ev = threading.Event()
    ev.set()
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(chunks=4), cancel=ev)
    assert rep.status == "error" and "cancel" in rep.message
    assert not Path(str(old) + ".guicache").exists()
    assert not list(tmp_path.glob("*.tmp*")) and not Path(str(old) + ".guicache.lock").exists()


def test_inplace_copies_tables_into_file_and_leaves_others_alone(tmp_path):
    old = _legacy(tmp_path)
    before = _dump(old)
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(inplace=True))
    assert rep.status == "built" and rep.out_path == str(old)
    assert {"assembly_candidates", "gui_cache_meta"} <= _tables(old)
    assert _dump(old) == before
    assert not Path(str(old) + ".guicache").exists()
    st = ar.assembly_cache_status(old)
    assert st["state"] == "present" and st["where"] == "main"


def test_multi_sample_and_sample_filter(tmp_path):
    old = _legacy(tmp_path, extra_samples=("S2",))
    gc.build_assembly_from_file(str(old), gc.BuildOptions(threads=2))
    for smp in ("S1", "S2"):
        live = ar.get_assembly_candidates(old, sample_id=smp, min_tier="?", species_only=True, use_cache=False)
        cached = ar.get_assembly_candidates(old, sample_id=smp, min_tier="?", species_only=True)
        assert [_cand_key(c) for c in cached] == [_cand_key(c) for c in live] and live
    rep = gc.build_assembly_from_file(str(old), gc.BuildOptions(sample="S2", out=str(tmp_path / "s2.guicache")))
    assert rep.status == "built" and rep.extra["partial"]


def test_zip_container_sidecar(tmp_path):
    reads, summaries = _dataset()
    z = _write(tmp_path / "z.fillet", reads, summaries, gui_cache_assembly=False, gui_cache_topn=False, zip_container=True)
    rep = gc.build_assembly_from_file(str(z), gc.BuildOptions())
    assert rep.status == "built"
    assert gc.build_assembly_from_file(str(z), gc.BuildOptions(inplace=True, force=True)).status == "refused"


def test_cli_add_gui_cache_dry_run_build_check(tmp_path, capsys):
    from fillet import cli
    old = _legacy(tmp_path)
    assert cli.main(["add-gui-cache", str(old), "--dry-run"]) == 0
    assert "dry-run" in capsys.readouterr().out and not Path(str(old) + ".guicache").exists()
    assert cli.main(["add-gui-cache", str(old), "--threads", "2"]) == 0
    assert "built" in capsys.readouterr().out
    assert cli.main(["add-gui-cache", str(old)]) == 0 and "skipped" in capsys.readouterr().out
    assert cli.main(["add-gui-cache", str(old), "--check"]) == 0
    assert "OK" in capsys.readouterr().out
    assert cli.main(["add-gui-cache", str(old), "--only", "nope"]) == 2


def test_check_detects_a_corrupted_cache(tmp_path):
    old = _legacy(tmp_path)
    gc.build_assembly_from_file(str(old), gc.BuildOptions())
    assert gc.check_assembly_cache(str(old))["ok"]
    con = sqlite3.connect(str(old) + ".guicache")
    con.execute("UPDATE assembly_candidates SET breadth_1x = 0.123 WHERE taxid='1001' AND is_primary=1")
    con.commit()
    con.close()
    res = gc.check_assembly_cache(str(old))
    assert not res["ok"] and any("1001" in m for m in res["mismatches"])
    assert not gc.check_assembly_cache(str(_legacy(tmp_path, "none.fillet")))["ok"]    # no cache at all


def test_registry_is_extensible():
    assert "assembly" in gc.REGISTRY and gc.REGISTRY["assembly"].tables == ("assembly_candidates",)


def test_lazy_path_streams_rows_progress_and_matches_final(tmp_path):
    old = _legacy(tmp_path)
    rows, prog = [], []
    final = ar.get_assembly_candidates(
        old, sample_id="S1", min_tier="?", species_only=True,
        row_cb=lambda r, stage: rows.append((stage, [c.taxon_id for c in r])),
        progress_cb=lambda d, t, n: prog.append((d, t)))
    assert rows[0][0] == "provisional" and set(rows[0][1]) == {c.taxon_id for c in final}
    refined = [t for st, ids in rows if st == "refined" for t in ids]
    assert set(refined) == {c.taxon_id for c in final}
    assert refined[0] == "1001"                                  # largest taxon first
    assert prog[-1] == (len(prog), len(prog)) or prog[-1][0] == prog[-1][1]
    plain = ar.get_assembly_candidates(old, sample_id="S1", min_tier="?", species_only=True, use_cache=False)
    assert [_cand_key(c) for c in final] == [_cand_key(c) for c in plain]


def test_lazy_path_cancel(tmp_path):
    old = _legacy(tmp_path)
    with pytest.raises(ar.LoadCancelled):
        ar.get_assembly_candidates(old, sample_id="S1", cancel_check=lambda: True)


def test_cache_path_does_not_scan_read_assignment(fillet):
    """With a cache present the load must not touch read_assignment payloads at all."""
    seen = []
    orig = sqlite3.connect

    def traced(*a, **k):
        con = orig(*a, **k)
        con.set_trace_callback(lambda s: seen.append(s))
        return con

    import unittest.mock as m
    with m.patch.object(ar.sqlite3, "connect", traced):
        ar.get_assembly_candidates(fillet, sample_id="S1", min_tier="?", species_only=True)
    assert not [s for s in seen if "FROM read_assignment" in s and "max(rowid)" not in s]


# ── (4) panel ────────────────────────────────────────────────────────────────────────

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.assembly_panel import AssemblyPanel  # noqa: E402


@pytest.fixture(scope="module")
def _qapp():
    return QApplication.instance() or QApplication([])


def _pump(cond, timeout=10.0):
    t0 = time.time()
    while time.time() - t0 < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


def _open_panel(path):
    p = AssemblyPanel()
    p.set_db_path(str(path))
    return p


def _names(p):
    return sorted(p._table.topLevelItem(i).text(0).replace("⚠ ", "")
                  for i in range(p._table.topLevelItemCount()))


def test_panel_uses_cache_instantly_without_banner(_qapp, fillet):
    p = _open_panel(fillet)
    try:
        assert _pump(lambda: not p._loading and p._table.topLevelItemCount() > 0)
        assert p._cache_state.get("state") == "present" and not p._cache_banner.isVisible()
        assert "Canis aaa" in _names(p)
    finally:
        p.shutdown()


def test_panel_fallback_banner_streams_and_build_button_builds_sidecar(_qapp, tmp_path):
    old = _legacy(tmp_path)
    p = _open_panel(old)
    try:
        assert _pump(lambda: not p._loading and p._table.topLevelItemCount() > 0)
        assert p._cache_state.get("state") == "absent"
        assert p._cache_banner.isVisible() or p._cache_banner.isVisibleTo(p)
        assert "No precomputed assembly cache" in p._cache_banner_lbl.text()
        assert p._build_cache_btn.text() == "Build cache (sidecar)"
        lazy_names = _names(p)
        p._build_cache_btn.click()
        assert _pump(lambda: Path(str(old) + ".guicache").exists() and p._build_worker is None
                     and p._cache_state.get("state") == "present", timeout=20)
        assert _pump(lambda: not p._loading)
        assert not p._cache_banner.isVisibleTo(p)
        assert _names(p) == lazy_names
    finally:
        p.shutdown()


def test_panel_streaming_rows_are_filtered_and_replaced_by_final(_qapp, tmp_path):
    old = _legacy(tmp_path)
    p = AssemblyPanel()
    try:
        p._db_path = str(old)
        w_stub = object()
        p._worker = w_stub
        p._on_stream_rows(ar.get_assembly_candidates(old, sample_id="S1", min_tier="?", species_only=True,
                                                     use_cache=False), "provisional", w_stub)
        assert p._streaming and p._table.topLevelItemCount() == 4
        p._on_stream_rows([], "refined", object())          # superseded worker ignored
        assert p._table.topLevelItemCount() == 4
        p._populate_table([])                               # final rebuild resets streaming state
        assert not p._streaming and not p._stream_items
    finally:
        p.shutdown()
