"""W56: Assembly tab load must survive being superseded; Refresh must always restart a fresh load.

Tyler (2026-11-26): clicked Assembly, the load started, he started something else, the Assembly load never
completed and Refresh did nothing.  Root cause: _refresh() returned early while a (multi-minute, uncancellable)
worker was still running and the Refresh button stayed disabled.
"""
from __future__ import annotations

import threading
import time
from types import SimpleNamespace

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.assembly_panel import AssemblyPanel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _cand(name, tid):
    return SimpleNamespace(
        sample_id="S1", taxon_id=tid, taxon_name=name, taxon_rank="species", kingdom="animals", genome_type="mito",
        ref_mode="x", direct_reads=500, n_covered_windows=30, mean_windows_per_ref=1.0, stack_concentration=0.1,
        composite_authenticity=0.8, direct_conflicted_fraction=0.0, est_mappable_reads=500.0, est_depth=10.0,
        est_breadth_pct=90.0, ref_genome_size_bp=16000, tier="A", tier_reason="r", primary_accession=None,
        primary_accession_name=None, alt_accessions=[], competitive_flag=False, db_scope_note="", assembly_notes=[])


def _pump(cond, timeout=5.0):
    end = time.time() + timeout
    while time.time() < end:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.01)
    return False


def _panel(tmp_path):
    p = AssemblyPanel()
    p._db_path = str(tmp_path / "x.fillet")
    return p


def test_refresh_during_slow_load_restarts_and_last_load_completes(monkeypatch, tmp_path):
    import fillet.assembly_readiness as ar
    started = []
    cancelled_seen = []

    def fake_get(db, **kw):
        n = len(started) + 1
        started.append(n)
        chk = kw.get("cancel_check")
        if n == 1:                                   # the abandoned slow load: runs until it is cancelled
            t0 = time.time()
            while time.time() - t0 < 10:
                if chk and chk():
                    cancelled_seen.append(1)
                    raise ar.LoadCancelled()
                time.sleep(0.005)
            return [_cand("STALE", "1")]
        return [_cand("FRESH", "2")]

    monkeypatch.setattr(ar, "get_assembly_candidates", fake_get)
    p = _panel(tmp_path)
    finished = []
    p.load_finished.connect(lambda: finished.append(1))
    p._refresh()                                     # slow load #1 in flight
    assert _pump(lambda: len(started) == 1)
    assert p._refresh_btn.isEnabled(), "Refresh must stay clickable while a load is running"
    p._refresh_btn.click()                           # Refresh: must supersede, not no-op
    assert _pump(lambda: [c.taxon_name for c in p._candidates] == ["FRESH"]), "the last load must complete"
    assert len(started) == 2
    assert _pump(lambda: cancelled_seen == [1]), "superseded worker is asked to stop"
    assert [c.taxon_name for c in p._candidates] == ["FRESH"], "stale result must never overwrite the fresh one"
    assert p._refresh_btn.isEnabled()
    assert finished == [1], "exactly one load_finished (the newest load) so the status bar spinner balances"
    p.shutdown()


def test_uncancellable_stale_worker_finishing_late_is_ignored(monkeypatch, tmp_path):
    import fillet.assembly_readiness as ar
    gate = threading.Event()
    calls = []

    def fake_get(db, **kw):
        n = len(calls) + 1
        calls.append(n)
        if n == 1:
            gate.wait(10)                            # ignores cancel_check entirely
            return [_cand("STALE", "1")]
        return [_cand("FRESH", "2")]

    monkeypatch.setattr(ar, "get_assembly_candidates", fake_get)
    p = _panel(tmp_path)
    p._refresh()
    assert _pump(lambda: calls == [1])
    p._refresh()
    assert _pump(lambda: [c.taxon_name for c in p._candidates] == ["FRESH"])
    gate.set()
    for w in list(p._slot.retained()):
        w.wait(3000)
    for _ in range(20):
        QApplication.processEvents()
    assert [c.taxon_name for c in p._candidates] == ["FRESH"]
    assert p._refresh_btn.isEnabled()
    p.shutdown()


def test_error_is_shown_in_the_panel_and_refresh_recovers(monkeypatch, tmp_path):
    import fillet.assembly_readiness as ar
    state = {"n": 0}

    def fake_get(db, **kw):
        state["n"] += 1
        if state["n"] == 1:
            raise RuntimeError("disk on fire")
        return [_cand("OK", "3")]

    monkeypatch.setattr(ar, "get_assembly_candidates", fake_get)
    p = _panel(tmp_path)
    p._refresh()
    assert _pump(lambda: "disk on fire" in p._status_lbl.text())
    assert p._refresh_btn.isEnabled()
    p._refresh_btn.click()
    assert _pump(lambda: [c.taxon_name for c in p._candidates] == ["OK"])
    p.shutdown()


def test_switching_to_a_cached_sample_abandons_the_in_flight_load(monkeypatch, tmp_path):
    import fillet.assembly_readiness as ar
    gate = threading.Event()

    def fake_get(db, **kw):
        if kw.get("sample_id") == "B":
            gate.wait(10)
            return [_cand("B-late", "9")]
        return [_cand("A", "1")]

    monkeypatch.setattr(ar, "get_assembly_candidates", fake_get)
    p = _panel(tmp_path)
    p._sample_combo.addItem("A")
    p._sample_combo.addItem("B")
    p._sample_combo.setCurrentText("A")
    p._refresh()
    assert _pump(lambda: [c.taxon_name for c in p._candidates] == ["A"])
    p._sample_combo.setCurrentText("B")
    p._refresh()                                     # slow B load in flight
    p._sample_combo.setCurrentText("A")
    p._refresh()                                     # cached A: shown at once, B abandoned
    assert [c.taxon_name for c in p._candidates] == ["A"]
    gate.set()
    for w in list(p._slot.retained()):
        w.wait(3000)
    for _ in range(20):
        QApplication.processEvents()
    assert [c.taxon_name for c in p._candidates] == ["A"], "late B must not repaint over the selected sample"
    assert p._refresh_btn.isEnabled()
    p.shutdown()


def test_get_assembly_candidates_honours_cancel_check(tmp_path):
    import sqlite3
    import fillet.assembly_readiness as ar
    f = tmp_path / "t.fillet"
    con = sqlite3.connect(str(f))
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL, flags TEXT DEFAULT '');
        CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT);
        CREATE TABLE pipeline_params(stage TEXT, param_key TEXT, param_value TEXT);
        CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT, assigned_taxid TEXT,
            assigned_name TEXT, assigned_rank TEXT, posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL, best_subject_id TEXT);
        INSERT INTO summary VALUES('5','S1','{}','');
    """)
    con.commit()
    con.close()
    with pytest.raises(ar.LoadCancelled):
        ar.get_assembly_candidates(f, sample_id="S1", cancel_check=lambda: True)


def test_read_fate_and_plausibility_refresh_always_restart(monkeypatch, tmp_path):
    """Same failure class as the Assembly tab: Refresh must supersede a still-running load, never silently no-op."""
    import fillet.read_fate as rf
    import fillet.viewer_sqlite as vs
    from fillet.gui.plausibility_audit_panel import PlausibilityAuditPanel
    from fillet.gui.read_fate_panel import ReadFatePanel

    gate = threading.Event()
    calls = {"rf": 0, "pa": 0}

    def fake_rf(db, sample):
        calls["rf"] += 1
        if calls["rf"] == 1:
            gate.wait(10)
        return []

    def fake_pa(db, sample):
        calls["pa"] += 1
        if calls["pa"] == 1:
            gate.wait(10)
        return [{"sample_id": "S", "name": f"call{calls['pa']}", "plausibility_category": "x", "suppressed": 0}]

    monkeypatch.setattr(rf, "read_fate_from_sqlite", fake_rf)
    monkeypatch.setattr(vs, "read_plausibility_audit", fake_pa)
    for cls, key in ((ReadFatePanel, "rf"), (PlausibilityAuditPanel, "pa")):
        p = cls()
        p._db_path = str(tmp_path / "x.fillet")
        p._refresh()
        assert _pump(lambda: calls[key] == 1)
        assert p._refresh_btn.isEnabled()
        p._refresh()                                 # pre-fix: silent no-op while load #1 was still running
        assert _pump(lambda: calls[key] == 2), cls.__name__
        assert _pump(lambda: "Loading" not in p._status_lbl.text())
        gate.set()
        p.shutdown()
        for _ in range(10):
            QApplication.processEvents()
        assert p._refresh_btn.isEnabled()
        gate.clear()
