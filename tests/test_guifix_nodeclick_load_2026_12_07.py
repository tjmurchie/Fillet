"""2026-12-07: node-click loading policy for the bottom panels (Always / Ask / Manual), the inline ask bar, the
'Load for this node' button, the visible Stop/Start button, the large-load guard and the Top Taxa large-row expand guard.
Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(tmp_path_factory.mktemp("cfg")))
    return QApplication.instance() or QApplication([])


def _pump(secs=0.2):
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


def _wait(cond, timeout=30.0):
    t = time.time()
    while time.time() - t < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


@pytest.fixture(scope="module")
def win(tmp_path_factory):
    from w41a_fixture import build_fixture
    from fillet.gui.main_window import FilletMainWindow
    f = build_fixture(tmp_path_factory.mktemp("nc") / "nc.fillet", 120)
    w = FilletMainWindow()
    w.resize(1500, 950)
    w.show()
    _pump(0.3)
    w.open_db(str(f))
    assert _wait(lambda: getattr(w, "_db", None) is not None)
    _pump(0.8)
    w._inspect_dock.setVisible(True)
    w._bottom_bar.set_expanded_state(True)
    yield w
    w.hide()
    w.deleteLater()
    _pump(0.3)


@pytest.fixture(autouse=True)
def _reset(request):
    if "win" in request.fixturenames:
        w = request.getfixturevalue("win")
        w._cancel_bottom_loads()
        w.set_bottom_load_mode("always")
        w._bottom_large_reads = 20_000
        w._tab_keys.clear()
        w._bottom_stopped.clear()
        w._bottom_declined.clear()
        w._bottom_bar.ask_bar.hide()
        w._last_selected_node = None            # no leftover selection: a tab switch must not auto-load it
        w._last_selected_taxid = None
        _wait(lambda: not w._bottom_load_active(), 5)
    yield


def _select(win, tid, name, reads=900):
    win._on_node_selected({"taxid": tid, "name": name, "rank": "species", "metrics": {"hard_reads": reads}})
    _pump(0.6)                                   # > the 250 ms debounce


def _show_tab(win, i):
    win._bottom_bar.switch_tab(i)
    _pump(0.1)


def _done(win):
    return _wait(lambda: not win._bottom_load_active(), 30)


# ── settings helpers ─────────────────────────────────────────────────────────────────────────────

def test_mode_helpers_default_always_and_normalise_garbage():
    from fillet.gui import nodeclick_load as n
    s = QSettings("TackleBox", "FilletTestHelpers")
    s.clear()
    assert n.read_mode(s) == "always" and n.read_large_threshold(s) == 20_000
    n.write_mode(s, "ASK")
    assert n.read_mode(s) == "ask"
    s.setValue(n.KEY_MODE, "banana")
    assert n.read_mode(s) == "always"
    s.setValue(n.KEY_LARGE, "-5")
    assert n.read_large_threshold(s) == 20_000
    s.setValue(n.KEY_LARGE, "1234")
    assert n.read_large_threshold(s) == 1234
    s.clear()


def test_default_mode_is_always_and_node_click_loads_like_before(win):
    assert win.bottom_load_mode() == "always"
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    assert _done(win)
    assert win._tab_keys[1][0] == ("12",)
    assert not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    assert "loaded for Ursus arctos" in win._bottom_bar.state_strip.state_lbl.text()
    assert "not loaded" not in win._bottom_bar.state_strip.state_lbl.text()


def test_mode_persists_in_qsettings_with_last_choice(win):
    from fillet.gui import nodeclick_load as n
    win.set_bottom_load_mode("ask")
    assert n.read_mode(win._settings) == "ask" and win._bottom_bar.state_strip.mode() == "ask"
    win.set_bottom_load_mode("manual")
    assert n.read_mode(win._settings) == "manual"
    # the strip's combo drives the same setter
    st = win._bottom_bar.state_strip
    st.mode_combo.setCurrentIndex(st.mode_combo.findData("ask"))
    st.mode_combo.activated.emit(st.mode_combo.currentIndex())
    assert win.bottom_load_mode() == "ask" and n.read_mode(win._settings) == "ask"
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    win._bottom_ask_answer("not_now")
    assert str(win._settings.value(n.KEY_LAST_CHOICE)) == "not_now"


# ── ask mode ─────────────────────────────────────────────────────────────────────────────────────

def test_ask_mode_clicking_a_node_shows_inline_bar_and_does_not_load(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos", 900)
    ab = win._bottom_bar.ask_bar
    assert ab.isVisibleTo(win._bottom_bar)
    assert "Ursus arctos" in ab.label.text() and "900" in ab.label.text() and "coverage" in ab.label.text().lower()
    assert 1 not in win._tab_keys and not win._bottom_load_active()
    assert [b.text() for b in (ab.load_btn, ab.not_now_btn, ab.always_btn, ab.manual_btn)] == \
        ["Load", "Not now", "Always", "Manual"]
    assert not ab.capped_btn.isVisibleTo(ab)
    assert "not loaded for Ursus arctos" in win._bottom_bar.state_strip.state_lbl.text()
    from qtpy.QtWidgets import QMessageBox
    assert not [w for w in QApplication.topLevelWidgets() if isinstance(w, QMessageBox) and w.isVisible()]  # non-modal


def test_ask_bar_load_loads_this_node(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    win._bottom_bar.ask_bar.load_btn.click()
    assert 1 in win._tab_keys and not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    assert _done(win)
    assert "loaded for Ursus arctos" in win._bottom_bar.state_strip.state_lbl.text()
    assert win.bottom_load_mode() == "ask"           # Load answers only this question


def test_ask_bar_not_now_leaves_panels_unloaded_and_does_not_nag_for_the_same_node(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    win._bottom_bar.ask_bar.not_now_btn.click()
    assert 1 not in win._tab_keys and not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    win._bottom_refresh_now()                         # same node: no second question
    assert not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    _select(win, "13", "Ursus americanus")            # a DIFFERENT node asks again
    assert win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    assert "Ursus americanus" in win._bottom_bar.ask_bar.label.text()
    # the Load button is still there at any point
    win._bottom_bar.state_strip.load_btn.click()
    assert win._tab_keys[1][0] == ("13",)
    assert _done(win)


def test_ask_bar_always_and_manual_switch_the_mode_and_persist(win):
    from fillet.gui import nodeclick_load as n
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    win._bottom_bar.ask_bar.always_btn.click()
    assert win.bottom_load_mode() == "always" and n.read_mode(win._settings) == "always"
    assert 1 in win._tab_keys                          # and it loads this node now
    assert _done(win)
    win.set_bottom_load_mode("ask")
    _select(win, "13", "Ursus americanus")
    win._bottom_bar.ask_bar.manual_btn.click()
    assert win.bottom_load_mode() == "manual" and n.read_mode(win._settings) == "manual"
    assert win._tab_keys[1][0] == ("12",)              # nothing new loaded


def test_ask_mode_does_not_ask_when_the_tab_already_shows_the_node(win):
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    assert _done(win)
    win.set_bottom_load_mode("ask")
    win._bottom_refresh_now()
    assert not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)


# ── manual mode + Load button ─────────────────────────────────────────────────────────────────────

def test_manual_mode_node_click_loads_nothing_and_load_button_does(win):
    win.set_bottom_load_mode("manual")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    st = win._bottom_bar.state_strip
    assert 1 not in win._tab_keys and not win._bottom_load_active()
    assert not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    assert "not loaded for Ursus arctos" in st.state_lbl.text()
    assert st.load_btn.isVisibleTo(st) and st.load_btn.text() == "Load for this node"
    _select(win, "13", "Ursus americanus")
    assert 1 not in win._tab_keys
    st.load_btn.click()
    assert win._tab_keys[1][0] == ("13",)
    assert _done(win)
    assert "loaded for Ursus americanus" in st.state_lbl.text() and not st.load_btn.isVisibleTo(st)


def test_authentication_tab_states_it_follows_the_selection(win):
    win.set_bottom_load_mode("manual")
    _show_tab(win, 3)
    win._bottom_update_state()
    assert "follows the selected node" in win._bottom_bar.state_strip.state_lbl.text()
    assert not win._bottom_bar.state_strip.load_btn.isVisibleTo(win._bottom_bar.state_strip)


# ── Stop / Start ──────────────────────────────────────────────────────────────────────────────────

def test_stop_cancels_cleanly_and_start_restarts(win):
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos")
    win._tab_keys.clear()
    win._bottom_bar.tab_shown.emit(1)
    st = win._bottom_bar.state_strip
    assert win._bottom_load_active()
    assert st.stop_btn.isVisibleTo(st) and st.stop_btn.text() == "Stop" and "loading" in st.state_lbl.text()
    st.stop_btn.click()
    assert not win._bottom_load_active()
    assert 1 not in win._tab_keys, "a stopped load must not count as loaded"
    assert st.stop_btn.text() == "Start" and st.stop_btn.isVisibleTo(st) and "stopped" in st.state_lbl.text()
    assert not st.load_btn.isVisibleTo(st)
    cov = win._cov_panel
    assert not (cov._thread is not None and cov._thread.isRunning()) or _wait(lambda: not cov._thread.isRunning(), 5)
    _pump(0.3)                                         # the GUI stays responsive: events pump fine
    st.stop_btn.click()                                # Start
    assert win._tab_keys[1][0] == ("12",) and win._bottom_load_active()
    assert st.stop_btn.text() == "Stop"
    assert _done(win)
    assert "loaded for Ursus arctos" in st.state_lbl.text() and not st.stop_btn.isVisibleTo(st)


def test_stop_only_cancels_panels_that_are_loading(win):
    calls = []
    for name in ("_aln_panel", "_cov_panel", "_dmg_panel"):
        p = getattr(win, name)
        orig = p.cancel_load
        p.cancel_load = (lambda o=orig, n=name: (calls.append(n), o())[1])
    try:
        win._cancel_bottom_loads()                      # nothing loading: no panel may be touched
        assert calls == []
        _show_tab(win, 2)
        _select(win, "12", "Ursus arctos")
        win._tab_keys.clear()
        win._bottom_bar.tab_shown.emit(2)
        win._cancel_bottom_loads()
        assert calls == ["_dmg_panel"]
    finally:
        for name in ("_aln_panel", "_cov_panel", "_dmg_panel"):
            delattr(getattr(win, name), "cancel_load")  # drop the instance-level wrapper


def test_damage_load_entire_node_reload_is_registered_and_cancellable(win):
    """The Damage tab's own 'Load entire node' reload must register as a bottom load so Esc / x / Stop reach it."""
    _show_tab(win, 2)
    _select(win, "12", "Ursus arctos")
    assert _done(win)
    calls = []
    orig = win._dmg_panel.cancel_load
    win._dmg_panel.cancel_load = lambda: (calls.append("dmg"), orig())[1]
    try:
        win._dmg_panel._reload_full()                   # same path as the panel's own button
        assert win._bottom_load_active() and "dmg" in win._panels_expected
        win._cancel_bottom_loads()
        assert calls == ["dmg"]
        assert not win._bottom_load_active()
    finally:
        del win._dmg_panel.cancel_load
        _pump(0.3)


def test_status_bar_cancel_and_esc_share_the_same_stopped_state(win):
    _show_tab(win, 2)
    _select(win, "12", "Ursus arctos")
    win._tab_keys.clear()
    win._bottom_bar.tab_shown.emit(2)
    assert win._bottom_load_active()
    win._load_cancel_btn.click()
    st = win._bottom_bar.state_strip
    assert st.stop_btn.text() == "Start" and 2 not in win._tab_keys and "stopped" in st.state_lbl.text()


# ── large-load threshold guard ───────────────────────────────────────────────────────────────────

def test_large_node_in_ask_mode_asks_load_capped_cancel(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos", 73_000)
    ab = win._bottom_bar.ask_bar
    assert ab.isVisibleTo(win._bottom_bar) and ab.large
    assert "73,000" in ab.label.text() and "20,000" in ab.label.text()
    assert [b.text() for b in (ab.load_btn, ab.capped_btn, ab.cancel_btn)] == ["Load", "Load capped", "Cancel"]
    assert ab.capped_btn.isVisibleTo(ab) and ab.cancel_btn.isVisibleTo(ab)
    assert not ab.not_now_btn.isVisibleTo(ab) and not ab.always_btn.isVisibleTo(ab)
    assert 1 not in win._tab_keys
    ab.cancel_btn.click()
    assert 1 not in win._tab_keys and not ab.isVisibleTo(win._bottom_bar)


def test_large_node_load_capped_uses_existing_cap(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos", 73_000)
    entire = []
    win._load_entire_bottom_tab = lambda idx, confirmed=False: entire.append((idx, confirmed))
    try:
        win._bottom_bar.ask_bar.capped_btn.click()
        assert win._tab_keys[1][0] == ("12",) and entire == []
        assert _done(win)
    finally:
        del win._load_entire_bottom_tab


def test_large_node_load_requests_entire_node_without_a_second_modal(win):
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos", 73_000)
    entire = []
    win._load_entire_bottom_tab = lambda idx, confirmed=False: entire.append((idx, confirmed))
    try:
        win._bottom_bar.ask_bar.load_btn.click()
        assert entire == [(1, True)]
        assert _done(win)
    finally:
        del win._load_entire_bottom_tab


def test_entire_node_confirmed_bypasses_the_modal_confirmation(win):
    asked = []
    lb = win._cov_panel._limit_bar
    old = lb.confirm
    lb.confirm = lambda *a, **k: (asked.append(1), False)[1]
    reqs = []
    orig_req = lb.request
    lb.request = lambda cap: (reqs.append((cap, lb.confirm(lb, 99999, "reads"))), True)[1]
    try:
        win._load_entire_bottom_tab(1, confirmed=True)
        assert reqs == [(None, True)] and asked == []           # confirm replaced by 'yes' while confirmed
        win._load_entire_bottom_tab(1, confirmed=False)
        assert reqs[-1] == (None, False) and asked == [1]       # unconfirmed keeps the original modal path
    finally:
        lb.request = orig_req
        lb.confirm = old


def test_large_node_in_always_mode_applies_existing_cap_without_asking(win):
    win.set_bottom_load_mode("always")
    _show_tab(win, 1)
    _select(win, "12", "Ursus arctos", 73_000)
    assert not win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar)
    assert win._tab_keys[1][0] == ("12",)
    assert _done(win)
    assert win._cov_panel._limit_bar.limit() is not None       # still the capped default, never silently "all"


def test_threshold_is_configurable_from_qsettings_and_small_nodes_never_get_the_large_form(win):
    from fillet.gui import nodeclick_load as n
    win._settings.setValue(n.KEY_LARGE, 500)
    assert n.read_large_threshold(win._settings) == 500
    win._settings.remove(n.KEY_LARGE)
    win.set_bottom_load_mode("ask")
    _show_tab(win, 1)
    win._bottom_large_reads = 500
    _select(win, "12", "Ursus arctos", 900)
    assert win._bottom_bar.ask_bar.large
    _select(win, "13", "Ursus americanus", 100)
    assert win._bottom_bar.ask_bar.isVisibleTo(win._bottom_bar) and not win._bottom_bar.ask_bar.large


# ── Top Taxa row expand guard ─────────────────────────────────────────────────────────────────────

def _node(taxid, name, rank, reads=100, tier=1, children=None):
    return {"taxid": taxid, "name": name, "rank": rank,
            "metrics": {"hard_reads": reads, "authenticity_tier": tier}, "children": children or []}


def _panel(reads, mode, monkeypatch, stats_fn):
    import fillet.assembly_readiness as ar
    from fillet.gui.top_taxa_panel import TopTaxaPanel
    monkeypatch.setattr(ar, "get_lineage_assembly_stats", stats_fn)
    species = _node("1000", "BigSpecies", "species", reads=reads)
    genus = _node("100", "G", "genus", reads=reads, children=[species])
    family = _node("10", "F", "family", reads=reads, children=[genus])
    tree = _node("1", "root", "no rank", reads=reads,
                 children=[_node("33208", "Metazoa", "kingdom", reads=reads, children=[family])])
    p = TopTaxaPanel()
    p.set_db_path("x.fillet")
    p.set_load_policy(lambda: mode, 20_000)
    p.load_tree(tree, ["s1"])
    t = p._make_tree(p._all_rows["Animals"], tier_idx=2)
    return p, t.topLevelItem(0), t


def _cand(name, tier):
    return SimpleNamespace(taxon_id="1", taxon_name=name, tier=tier, direct_reads=5, est_depth=1.0, est_breadth_pct=5.0)


def test_top_taxa_small_row_still_expands_synchronously(monkeypatch):
    p, top, _t = _panel(500, "ask", monkeypatch, lambda *a, **k: {"genus": _cand("G", "A"), "family": None})
    p._on_tree_item_expanded(top, tier_idx=2)
    assert top.childCount() == 1 and "Genus" in top.child(0).text(0)


def test_top_taxa_large_row_in_ask_mode_waits_for_a_click_and_does_not_query(monkeypatch):
    calls = []
    p, top, _t = _panel(73_000, "ask", monkeypatch,
                        lambda *a, **k: (calls.append(1), {"genus": _cand("G", "A"), "family": None})[1])
    p._on_tree_item_expanded(top, tier_idx=2)
    assert calls == [] and top.childCount() == 1 and "73,000" in top.child(0).text(0)
    p._on_row_clicked(top.child(0), 0)                   # the row is the Start button
    assert _wait(lambda: top.childCount() == 1 and "Genus" in top.child(0).text(0), 10)
    assert calls == [1]


def test_top_taxa_large_row_in_always_mode_loads_in_background_and_can_be_stopped(monkeypatch):
    import threading
    gate = threading.Event()

    def slow(*a, **k):
        gate.wait(10)
        return {"genus": _cand("G", "A"), "family": None}

    p, top, _t = _panel(73_000, "always", monkeypatch, slow)
    t0 = time.time()
    p._on_tree_item_expanded(top, tier_idx=2)
    assert time.time() - t0 < 1.0, "the GUI thread must not wait for the query"
    assert "stop" in top.child(0).text(0).lower()
    p._on_row_clicked(top.child(0), 0)                   # Stop
    assert "stopped" in top.child(0).text(0).lower()
    gate.set()
    _pump(0.6)                                           # the late result is ignored
    assert top.childCount() == 1 and "stopped" in top.child(0).text(0).lower()
    p._on_row_clicked(top.child(0), 0)                   # Start again
    assert _wait(lambda: "Genus" in top.child(0).text(0), 10)


def test_top_taxa_background_error_is_shown_on_the_row_with_retry(monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("db busy")

    p, top, _t = _panel(73_000, "always", monkeypatch, boom)
    p._on_tree_item_expanded(top, tier_idx=2)
    assert _wait(lambda: "db busy" in top.child(0).text(0), 10) and "retry" in top.child(0).text(0)


def test_main_window_wires_the_top_taxa_policy(win):
    win.set_bottom_load_mode("ask")
    assert win._top_taxa_panel._load_mode() == "ask" and win._top_taxa_panel.large_reads == win._bottom_large_reads
