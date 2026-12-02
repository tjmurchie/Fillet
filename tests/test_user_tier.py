"""User-assigned tier T6 (reversible override), the six-tier presets and the 'Filter active' notes.  Run in its own process (Qt)."""
from __future__ import annotations

import copy
import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import user_tier as ut  # noqa: E402


def _n(taxid, tier, children=(), reads=50, by_sample=None):
    m = {"hard_reads": reads, "direct_hard_reads": reads,
         "authenticity_badge": "◆" if tier is not None else ""}
    if tier is not None:
        m["authenticity_tier"] = tier
    if by_sample:
        m["by_sample"] = by_sample
    return {"taxid": str(taxid), "name": f"n{taxid}", "rank": "species", "metrics": m, "flags": [], "children": list(children)}


def _tree():
    leaf = _n(11, 1, by_sample={"S1": {"authenticity_tier": 1}})
    mid = _n(10, 2, [leaf, _n(12, 3)])
    return _n(1, 4, [mid, _n(20, None)])


def _find(tree, taxid):
    stack = [tree]
    while stack:
        n = stack.pop()
        if n["taxid"] == str(taxid):
            return n
        stack.extend(n["children"])
    raise KeyError(taxid)


# ── pure rules ────────────────────────────────────────────────────────────────────────────────────────────────────────

class TestOverrideRules:
    def test_override_applies_and_keeps_computed(self):
        t = _tree()
        assert ut.apply_overrides(t, {"10"}) == 1
        m = _find(t, 10)["metrics"]
        assert m["authenticity_tier"] == 6 and m["authenticity_tier_computed"] == 2 and m["authenticity_tier_user"] is True
        assert ut.tier_info(m) == (6, 2, True)
        assert ut.user_tier_text(m) == "computed T2, user-set T6"
        assert _find(t, 11)["metrics"]["authenticity_tier"] == 1            # other taxa untouched

    def test_restore_reverts_exactly(self):
        t = _tree()
        before = copy.deepcopy(t)
        ut.apply_overrides(t, {"10", "11", "20"})
        assert ut.count_user_set(t) == 3
        ut.apply_overrides(t, set())
        assert t == before                                                  # tier, badge, by_sample all back, no stray keys

    def test_no_tier_taxon_round_trips(self):
        t = _tree()
        ut.apply_overrides(t, {"20"})
        m = _find(t, 20)["metrics"]
        assert m["authenticity_tier"] == 6 and ut.tier_info(m) == (6, None, True)
        assert "no tier" in ut.user_tier_text(m)
        ut.apply_overrides(t, set())
        assert _find(t, 20)["metrics"].get("authenticity_tier") is None

    def test_by_sample_follows_the_override(self):
        t = _tree()
        ut.apply_overrides(t, {"11"})
        sm = _find(t, 11)["metrics"]["by_sample"]["S1"]
        assert sm["authenticity_tier"] == 6 and sm["authenticity_tier_computed"] == 1

    def test_subtree_taxids_is_the_tree_as_it_is_now(self):
        t = _tree()
        assert sorted(ut.subtree_taxids(_find(t, 10))) == ["10", "11", "12"]
        t["children"][0]["children"].append(_n(13, 2))           # a taxon that appears later is not in the stored set
        assert "13" not in {"10", "11", "12"}
        ut.apply_overrides(t, {"10", "11", "12"})
        assert _find(t, 13)["metrics"]["authenticity_tier"] == 2

    def test_apply_is_idempotent(self):
        t = _tree()
        ut.apply_overrides(t, {"10"})
        once = copy.deepcopy(t)
        ut.apply_overrides(t, {"10"})
        assert t == once

    def test_filter_honours_effective_tier(self):
        from fillet.gui.evidence_filter import node_passes_evidence
        t = _tree()
        m = _find(t, 11)["metrics"]
        assert node_passes_evidence(m["authenticity_tier"], 50, 50, max_tier=1)
        ut.apply_overrides(t, {"11"})
        assert not node_passes_evidence(m["authenticity_tier"], 50, 50, max_tier=5)     # now T6: hidden below any T<6 minimum
        assert node_passes_evidence(m["authenticity_tier"], 50, 50, max_tier=6)

    def test_persistence_round_trip(self, tmp_path):
        cfg = tmp_path / "s.ini"
        s = QSettings(str(cfg), QSettings.IniFormat)
        ut.store_overrides(s, "abc", ["10", "11"], True)
        ut.store_overrides(s, "abc", ["11"], False)
        ut.store_overrides(s, "other", ["12"], True)
        s.sync()
        s2 = QSettings(str(cfg), QSettings.IniFormat)           # a later session
        assert ut.load_overrides(s2, "abc") == {"10"} and ut.load_overrides(s2, "other") == {"12"}
        assert ut.load_overrides(s2, "") == set()

    def test_content_key_follows_the_file_not_the_path_string(self):
        a = ut.content_key("/path/to/data/x/run1.fillet", "2026-12-01 10:00:00", 100)
        assert a == ut.content_key("/home/u/NAS/x/run1.fillet", "2026-12-01 10:00:00", 999)      # other mount path: same marks
        assert a != ut.content_key("/path/to/data/x/run1.fillet", "2026-12-02 09:00:00", 100)    # rewritten by a rerun: clean
        assert a.startswith("c") and len(a) == 12
        b = ut.content_key("/tmp/none.fillet", "", 5)                                              # no stamp: resolved path + size
        assert b != ut.content_key("/tmp/none.fillet", "", 6) and b == ut.content_key("/tmp/none.fillet", "", 5)

    def test_legacy_marks_are_copied_once(self, tmp_path):
        s = QSettings(str(tmp_path / "m.ini"), QSettings.IniFormat)
        ut.store_overrides(s, "legacyhash12", ["10", "11"], True)
        assert ut.migrate_legacy(s, "cnew", "legacyhash12") == 2
        assert ut.load_overrides(s, "cnew") == {"10", "11"} and ut.load_overrides(s, "legacyhash12") == {"10", "11"}
        ut.store_overrides(s, "cnew", ["11"], False)
        assert ut.migrate_legacy(s, "cnew", "legacyhash12") == 0           # not again: the user's un-marking is kept
        assert ut.load_overrides(s, "cnew") == {"10"}
        ut.store_overrides(s, "cnew", ["10"], False)
        assert ut.migrate_legacy(s, "cnew", "legacyhash12") == 0 and ut.load_overrides(s, "cnew") == set()


# ── presets (pure) ────────────────────────────────────────────────────────────────────────────────────────────────────

class TestPresets:
    def test_scheme_and_labels(self):
        from fillet.gui import evidence_filter as ef
        assert [k for k, *_ in ef.EVIDENCE_PRESETS] == ["t1", "t1_t2", "t1_t3", "t1_t3_reads10", "reads10", "reads100"]
        assert "T1 only" in ef.preset_label("t1") and "very high confidence" in ef.preset_label("t1")
        assert "T1" in ef.preset_label("t1_t3") and "T3" in ef.preset_label("t1_t3") and "supported" in ef.preset_label("t1_t3")
        assert "at least 10 reads" in ef.preset_label("t1_t3_reads10") and ef.preset_spec("t1_t3_reads10") == (3, 10)
        assert ef.preset_spec("reads100") == (6, 100) and ef.preset_spec("well_supported") is None
        for k, *_ in ef.EVIDENCE_PRESETS:
            assert "well-supported" not in ef.preset_label(k).lower()
            assert 0 < len(ef.preset_tooltip(k)) <= 200 and 0 < len(ef.preset_tooltip(k, selecting=True)) <= 200


# ── window ────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    cfg = tmp_path_factory.mktemp("cfg")
    os.environ["XDG_CONFIG_HOME"] = str(cfg)
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(cfg))
    QSettings.setPath(QSettings.IniFormat, QSettings.UserScope, str(cfg))
    return QApplication.instance() or QApplication([])


def _pump(secs: float = 0.2) -> None:
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


def _wait(cond, timeout: float = 30.0) -> bool:
    t = time.time()
    while time.time() - t < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


@pytest.fixture(scope="module")
def fx_path(tmp_path_factory):
    from w41a_fixture import build_fixture
    import json
    import sqlite3
    d = tmp_path_factory.mktemp("usertier")
    p = build_fixture(d / "ut.fillet", 50)
    con = sqlite3.connect(str(p))        # the fixture has no tiers: give every taxon a computed tier T1..T5
    for taxid, sid, mj in con.execute("SELECT taxid, sample_id, metrics_json FROM summary").fetchall():
        m = json.loads(mj)
        m["authenticity_tier"] = 1 + (int(taxid) % 5)
        m["authenticity_badge"] = "◆"
        con.execute("UPDATE summary SET metrics_json=? WHERE taxid=? AND sample_id=?", (json.dumps(m), taxid, sid))
    con.commit()
    con.close()
    return p


def _open(fx_path):
    from fillet.gui.explainer_widgets import ExplainerHub
    from fillet.gui.main_window import FilletMainWindow
    ExplainerHub.reset_instance()
    w = FilletMainWindow()
    w.resize(1500, 950)
    w.show()
    _pump(0.3)
    w.open_db(str(fx_path))
    assert _wait(lambda: getattr(w, "_db", None) is not None)
    _pump(0.8)
    return w


def _close(w):
    w.hide()
    w.deleteLater()
    _pump(0.3)


def _pick_node(w):
    """A real node with a computed tier that is not 6, having at least one descendant if possible."""
    best = None
    for tid, nd in w._node_map.items():
        m = nd.get("metrics") or {}
        if nd.get("is_virtual_node") or m.get("authenticity_tier") in (None, 6, 0):
            continue
        if nd.get("children") and any((c.get("metrics") or {}).get("authenticity_tier") not in (None, 6, 0) for c in nd["children"]):
            return tid, nd
        best = best or (tid, nd)
    assert best is not None
    return best


class TestWindow:
    def test_mark_restore_node_subtree_and_persistence(self, fx_path):
        w = _open(fx_path)
        try:
            tid, nd = _pick_node(w)
            computed = nd["metrics"]["authenticity_tier"]
            db_hash = w._user_tier_hash()
            db_before = w._db.con.execute("SELECT metrics_json FROM summary ORDER BY rowid").fetchall()
            assert any("authenticity_tier" in r[0] for r in db_before)

            w._on_user_tier_requested(tid, True, False)
            m = w._node_map[tid]["metrics"]
            assert m["authenticity_tier"] == 6 and m["authenticity_tier_computed"] == computed
            assert ut.load_overrides(w._settings, db_hash) == {tid}
            assert ut.user_tier_text(m) == f"computed T{computed}, user-set T6"
            # the tree's layout node and badge carry the effective tier and the user indicator
            ln = next(n for n in _layout_nodes(w._tree_widget._root) if n.taxid == tid)
            assert ln.authenticity_tier == 6 and ln.user_tier_set and ln.computed_tier == computed
            from fillet import badges
            b = [x for x in badges.node_badges(ln) if x.family == "tier"][0]
            assert b.state == 6 and b.user_set and f"computed T{computed}" in b.detail
            assert "computed T" in w._tree_widget._build_tooltip(ln) and "set by you" in w._tree_widget._build_tooltip(ln)

            # restore this node
            w._on_user_tier_requested(tid, False, False)
            assert w._node_map[tid]["metrics"]["authenticity_tier"] == computed
            assert not ut.is_user_set(w._node_map[tid]["metrics"]) and ut.load_overrides(w._settings, db_hash) == set()

            # node + descendants, then restore only a descendant
            w._on_user_tier_requested(tid, True, True)
            ids = set(ut.subtree_taxids(w._node_map[tid]))
            assert ut.load_overrides(w._settings, db_hash) == ids
            assert all(ut.is_user_set(w._node_map[t]["metrics"]) for t in ids)
            w._on_user_tier_requested(tid, False, True)
            assert ut.load_overrides(w._settings, db_hash) == set()

            # persistence: mark, close, reopen the same file
            w._on_user_tier_requested(tid, True, False)
            _close(w)
            w = _open(fx_path)
            assert w._node_map[tid]["metrics"]["authenticity_tier"] == 6
            assert w._node_map[tid]["metrics"]["authenticity_tier_computed"] == computed
            w._on_user_tier_requested(tid, False, False)

            # the stored computed tier columns were never written
            assert w._db.con.execute("SELECT metrics_json FROM summary ORDER BY rowid").fetchall() == db_before
        finally:
            _close(w)

    def test_filter_and_exports_use_effective_tier(self, fx_path, tmp_path, monkeypatch):
        w = _open(fx_path)
        try:
            tid, nd = _pick_node(w)
            computed = nd["metrics"]["authenticity_tier"]
            w.apply_preset("t1_t3")
            w._on_user_tier_requested(tid, True, False)
            ev = w._top_table._evidence_filter
            assert ev is not None and ev[0] == 3
            from fillet.gui.evidence_filter import node_passes_evidence
            assert not node_passes_evidence(w._node_map[tid]["metrics"]["authenticity_tier"], 50, 50, 3)
            # Data view: effective and computed columns
            from fillet.gui.main_window import TaxaDataTable
            cols = {key: i for i, (_, key, _f) in enumerate(TaxaDataTable._COLS)}
            assert "authenticity_tier" in cols and "authenticity_tier_computed" in cols
            m = w._node_map[tid]["metrics"]
            row = w._data_table._extract_row(w._node_map[tid], m, [])
            assert row[cols["authenticity_tier"]][0].startswith("6") and "user-set" in row[cols["authenticity_tier"]][0]
            assert row[cols["authenticity_tier_computed"]][0] == str(computed)
            # Top taxa CSV
            out = tmp_path / "top.csv"
            from qtpy.QtWidgets import QFileDialog, QMessageBox
            monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(out), "")))
            monkeypatch.setattr(QMessageBox, "information", staticmethod(lambda *a, **k: None))
            w.export_csv()
            import csv
            rows = list(csv.DictReader(open(out, encoding="utf-8")))
            r = next(x for x in rows if x["taxid"] == tid) if any(x["taxid"] == tid for x in rows) else None
            assert "evidence_tier_effective" in rows[0] and "evidence_tier_computed" in rows[0] and "tier_user_set" in rows[0]
            if r is not None:
                assert r["evidence_tier_effective"] == "6" and r["evidence_tier_computed"] == str(computed) and r["tier_user_set"] == "yes"
            w._on_user_tier_requested(tid, False, False)
        finally:
            _close(w)

    def test_marks_follow_the_file_content_not_the_path(self, fx_path, tmp_path):
        import shutil
        import sqlite3

        def stamp(p, value):
            con = sqlite3.connect(str(p))
            con.execute("INSERT OR REPLACE INTO meta(key, value) VALUES('created_at', ?)", (value,))
            con.commit()
            con.close()
        a = tmp_path / "a" / "run.fillet"
        a.parent.mkdir()
        shutil.copy(fx_path, a)
        stamp(a, "2026-12-01 10:00:00")
        w = _open(a)
        try:
            tid, _nd = _pick_node(w)
            w._on_user_tier_requested(tid, True, False)
            assert w._current_user_t6() == [tid]
        finally:
            _close(w)
        b = tmp_path / "elsewhere" / "run.fillet"                 # the same file seen through another mount path
        b.parent.mkdir()
        shutil.copy(a, b)
        w = _open(b)
        try:
            assert w._current_user_t6() == [tid] and w._node_map[tid]["metrics"]["authenticity_tier"] == 6
        finally:
            _close(w)
        stamp(a, "2026-12-02 08:30:00")                           # a rerun rewrote the same path
        w = _open(a)
        try:
            assert w._current_user_t6() == [] and w._node_map[tid]["metrics"]["authenticity_tier"] != 6
        finally:
            _close(w)

    def test_session_import_replaces_the_t6_set(self, fx_path, tmp_path, monkeypatch):
        import json
        w = _open(fx_path)
        try:
            tid, _nd = _pick_node(w)
            other = next(t for t, n in w._node_map.items() if t != tid and not n.get("is_virtual_node")
                         and (n.get("metrics") or {}).get("authenticity_tier") not in (None, 6, 0))
            w._on_user_tier_requested(other, True, False)         # in the store but not in the session file below
            session = tmp_path / "s.fillet_project"
            session.write_text(json.dumps({"version": 2, "sources": [str(fx_path)], "user_tier_t6": [tid]}), encoding="utf-8")
            from qtpy.QtWidgets import QFileDialog
            monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(session), "")))
            w.open_project()
            _pump(1.0)
            assert w._current_user_t6() == [tid]                  # exactly the session's set
            w._on_user_tier_requested(tid, False, False)
        finally:
            _close(w)

    def test_flat_list_evidence_rule_equals_the_layout_node_rule(self):
        from fillet.gui.evidence_filter import node_passes_evidence
        from fillet.gui.main_window import TopTaxaTable
        from fillet.gui.tree_graphics import _LayoutNode
        kids = [_n(100 + i, t, reads=r, by_sample=({"S1": {"authenticity_tier": 4}} if t is None else None))
                for i, (t, r) in enumerate([(1, 5), (2, 50), (3, 12), (4, 80), (5, 9), (6, 300), (None, 40), (1, 200)])]
        tree = _n(1, 1, kids, reads=1000)
        tree["metrics"]["direct_hard_reads"] = 0
        table = TopTaxaTable()
        for mt, mr, basis in ((3, 0, "direct"), (6, 20, "direct"), (2, 10, "direct"), (5, 0, "direct"), (4, 50, "direct")):
            table.load(tree, ["S1"], rank_filter="all")
            table.set_evidence_filter(mt, mr, basis)
            table._render()
            shown = {table.item(r, 0).data(0x0100)["taxid"] for r in range(table.rowCount())}
            expect = set()
            for n in table._nodes:
                if int((n.get("metrics") or {}).get("hard_reads") or 0) <= 0:
                    continue
                ln = _LayoutNode(n, 0)
                direct = ln.direct_reads if (ln.direct_reads or n.get("children")) else ln.reads
                if node_passes_evidence(ln.authenticity_tier, direct, ln.reads, mt, mr, basis) if table._evidence_filter else True:
                    expect.add(n["taxid"])
            assert shown == expect, (mt, mr, shown ^ expect)

    def test_evidence_heatmap_export_gets_the_user_marks(self, fx_path, tmp_path, monkeypatch):
        w = _open(fx_path)
        try:
            tid, nd = _pick_node(w)
            computed = nd["metrics"]["authenticity_tier"]
            w._on_user_tier_requested(tid, True, False)
            assert w._current_user_t6() == [tid]
            got = {}
            from qtpy.QtWidgets import QFileDialog
            monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(tmp_path / "hm.pdf"), "")))
            monkeypatch.setattr(w._analysis_panel, "export_evidence_heatmap_async",
                                lambda path, cb, **kw: got.update(kw))
            w._export_evidence_heatmap_files()
            assert got.get("user_t6") == [tid]
            # and the file the panel would read yields the effective tier
            from fillet import evidence_heatmap as eh
            cols, _tax = eh.load_columns([str(fx_path)], user_t6=got["user_t6"])
            cells = [c.cells[int(tid)] for c in cols if int(tid) in c.cells]
            assert cells and all(c.tier == 6 and c.computed == computed for c in cells)
            w._on_user_tier_requested(tid, False, False)
        finally:
            w._evidence_export_busy = False
            _close(w)

    def test_select_by_tier_uses_effective_tier(self, fx_path):
        w = _open(fx_path)
        try:
            tid, nd = _pick_node(w)
            w._set_evidence_filter(max_tier=6, min_reads=0)
            w._sel_evidence("t1_t3")
            sel_before = set(w._tree_widget.get_selected_taxids())
            w._on_user_tier_requested(tid, True, False)
            w._sel_evidence("t1_t3")
            assert tid not in set(w._tree_widget.get_selected_taxids())
            if nd["metrics"].get("authenticity_tier_computed", 9) <= 3:
                assert tid in sel_before
            w._on_user_tier_requested(tid, False, False)
        finally:
            _close(w)

    def test_context_menu_entries_and_short_tooltips(self, fx_path):
        w = _open(fx_path)
        try:
            from qtpy.QtWidgets import QMenu
            import inspect
            from fillet.gui import tree_graphics as tg
            src = inspect.getsource(tg.TaxonGraphicsTree.contextMenuEvent)
            for text in ("Mark as T6 (user contaminant)", "Restore computed tier", "this node and all descendants"):
                assert text in src
            assert w._tree_widget.user_tier_requested is not None
            for tip in (w._sel_tier_menu.actions()[0].toolTip(),):
                assert 0 < len(tip) <= 200
        finally:
            _close(w)

    def test_filter_active_note_shows_only_while_active(self, fx_path):
        w = _open(fx_path)
        try:
            notes = [n for _wd, n in w._filter_notes]
            assert len(notes) >= 4
            assert not any(n.isVisibleTo(n.parentWidget()) for n in notes)
            w.apply_preset("t1_t2")
            assert all(n.isVisibleTo(n.parentWidget()) for n in notes)
            texts = [n.text() for _wd, n in w._filter_notes if _wd is not w._top_table]
            assert texts and all("Filter active" in t and "T1 to T2" in t and "still lists every taxon" in t for t in texts)
            w._set_evidence_filter(max_tier=6, min_reads=0)
            assert not any(n.isVisibleTo(n.parentWidget()) for n in notes)
        finally:
            _close(w)

    def test_filter_window_quick_settings(self, fx_path):
        w = _open(fx_path)
        try:
            win = w._evidence_window
            idx = win.preset_combo.findData("t1_t3_reads10")
            assert idx > 0
            win._apply_preset_index(idx)
            assert w.evidence_filter() == (3, 10, "direct") and win.preset_combo.currentIndex() == 0
            w._set_evidence_filter(max_tier=6, min_reads=0)
        finally:
            _close(w)


def _layout_nodes(root):
    out, stack = [], [root]
    while stack:
        n = stack.pop()
        out.append(n)
        stack.extend(n.children)
    return out
