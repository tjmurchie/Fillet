"""Community panel (1.1.1, tickets C3 / C4 / C6 / C7): blank-aware samples, toolbar evidence filter and user marks,
panel defects (slot-0 switch, sedaDNA mode, Sync, Export All formats, SIMPER pairs, ellipse tooltip) and the NMDS slot.

Offscreen Qt; the panel is driven directly (its debounce timers are bypassed by calling ``_update_all_slots``).  Community
mode stays hidden in the GUI: nothing here un-hides it.
"""
from __future__ import annotations

import os
import time
from unittest import mock

import numpy as np
import pytest

pytest.importorskip("qtpy")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from qtpy.QtCore import QCoreApplication, QEvent, Qt  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import user_tier  # noqa: E402
from fillet.gui import community_panel as cp  # noqa: E402
from fillet.gui.community_panel import CommunityAnalysisPanel, _PlotSlot  # noqa: E402

from test_community_partition import finalize, node  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


S = ["S1", "S2", "S3", "S4", "BLANK"]


def make_tree():
    sp = [node(100 + i, f"Sp{i}", "species",
               {s: ((i * 7 + j * 3) % 23 + 5) if s != "BLANK" else (40 if i == 0 else 0) for j, s in enumerate(S)},
               tier=1 if i != 5 else 3) for i in range(6)]
    gen = node(99, "Gen", "genus", {}, tier=1, children=sp)
    root = node(1, "root", "no rank", {}, tier=None,
                children=[node(2759, "Eukaryota", "domain", {}, tier=2, children=[gen])])
    return finalize(root, S, blanks=("BLANK",))


_PANELS: list = []


def make_panel(tree=None, samples=S):
    p = CommunityAnalysisPanel()
    _PANELS.append(p)
    p.set_data(tree or make_tree(), list(samples), {}, None)
    p._update_all_slots()
    return p


@pytest.fixture(autouse=True)
def _stop_panel_threads():
    """A panel's stats debounce can fire while a later render is still running; never let a test end (and the panel be
    destroyed) with a real stats worker still running."""
    yield
    while _PANELS:
        p = _PANELS.pop()
        p._debounce.stop()
        p._stats_debounce.stop()
        for w in [p._stats_worker, *p._retiring_stats_workers]:
            if w is not None and hasattr(w, "wait"):
                w.wait(10000)


def _settle():
    for _ in range(4):
        QApplication.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
        time.sleep(0.02)


class _FakeSignal:
    def connect(self, *_a):
        pass

    def disconnect(self, *_a):
        pass


class _FakeWorker:
    """Stands in for the QThread stats worker: records what it is asked to compute."""
    calls: list = []

    def __init__(self, D, groups, n_perm=999):
        self.D, self.groups, self.n_perm = D, groups, n_perm
        self.result_ready = _FakeSignal()
        self.finished = _FakeSignal()
        _FakeWorker.calls.append(self)

    def start(self):
        pass

    def isRunning(self):
        return False

    def quit(self):
        pass


# ── C4: blanks ─────────────────────────────────────────────────────────────────────────────────────────────────────

def test_blank_is_listed_badged_unticked_and_not_checkable():
    p = make_panel()
    items = {p._sample_list.item(i).data(Qt.UserRole): p._sample_list.item(i) for i in range(p._sample_list.count())}
    assert set(items) == set(S)
    blank = items["BLANK"]
    assert "[blank]" in blank.text()
    assert blank.checkState() == Qt.Unchecked
    assert not (blank.flags() & Qt.ItemIsUserCheckable)
    assert p._blank_samples == {"BLANK"}


def test_blank_is_excluded_from_matrix_stats_groups_alpha_and_ordination():
    """Old: the matrix had 5 columns incl. BLANK and BLANK was grouped with real samples in the PERMANOVA."""
    p = make_panel()
    assert p._active_samples() == ["S1", "S2", "S3", "S4"]
    assert p._matrix_samples == ["S1", "S2", "S3", "S4"]
    assert p._mat.shape[1] == 4
    for slot in p._slots:
        assert slot._samples == ["S1", "S2", "S3", "S4"] and slot._mat.shape[1] == 4
    assert "1 blank(s) excluded: BLANK" in p._status_note.text()
    # a manual grouping that puts BLANK in a group: the stats must not see it
    p._registry.set_manual_groups({"G1": ["S1", "S2"], "G2": ["S3", "S4", "BLANK"]})
    p._group_combo.setCurrentIndex(p._group_combo.findData("manual"))
    _settle()
    p._update_all_slots()
    _FakeWorker.calls.clear()
    with mock.patch.object(cp, "_StatsWorker", _FakeWorker):
        p._start_stats()
    assert len(_FakeWorker.calls) == 1
    w = _FakeWorker.calls[0]
    assert w.groups == ["G1", "G1", "G2", "G2"]
    assert w.D.shape == (4, 4)


def test_include_blanks_is_an_explicit_opt_in():
    p = make_panel()
    p._include_blanks_cb.setChecked(True)
    blank = [p._sample_list.item(i) for i in range(p._sample_list.count())
             if p._sample_list.item(i).data(Qt.UserRole) == "BLANK"][0]
    assert blank.flags() & Qt.ItemIsUserCheckable
    assert "BLANK" not in p._active_samples()                 # checkable, but still unticked
    blank.setCheckState(Qt.Checked)
    p._update_all_slots()
    assert "BLANK" in p._matrix_samples and p._mat.shape[1] == 5
    assert "INCLUDED" in p._status_note.text()


def test_toggling_include_blanks_keeps_the_users_other_ticks():
    p = make_panel()
    p._sample_list.item(0).setCheckState(Qt.Unchecked)         # S1 unticked on purpose
    p._include_blanks_cb.setChecked(True)
    assert "S1" not in p._active_samples()
    p._include_blanks_cb.setChecked(False)
    assert p._active_samples() == ["S2", "S3", "S4"]


def test_unticking_every_sample_shows_a_no_samples_state_not_all_samples():
    """Old: _active_samples() fell back to every sample (blank included) when none was ticked."""
    p = make_panel()
    for i in range(p._sample_list.count()):
        it = p._sample_list.item(i)
        if it.flags() & Qt.ItemIsUserCheckable:
            it.setCheckState(Qt.Unchecked)
    assert p._active_samples() == []
    p._update_all_slots()
    assert p._mat.size == 0 and p._matrix_samples == []
    assert "No samples selected" in p._status_note.text()
    p._start_stats()                                          # must not raise
    for slot in p._slots:
        slot.render()                                         # the "No data" state


def test_sample_with_no_reads_in_scope_is_left_out_with_a_notice():
    t = make_tree()
    for sp in t["children"][0]["children"][0]["children"]:     # S4 has nothing in scope
        sp["_direct"]["S4"] = 0
    finalize(t, S, blanks=("BLANK",))
    p = make_panel(t)
    assert p._matrix_samples == ["S1", "S2", "S3"] and p._empty_dropped == ["S4"]
    assert p._mat.shape[1] == 3
    assert "left out: S4" in p._status_note.text()


def test_count_matrix_export_records_blanks_and_scope(tmp_path, monkeypatch):
    p = make_panel()
    out = tmp_path / "m.tsv"
    monkeypatch.setattr(cp.QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    monkeypatch.setattr(cp.QMessageBox, "information", lambda *a, **k: None)
    p._export_matrix()
    text = out.read_text(encoding="utf-8")
    assert "# Blanks excluded: BLANK" in text
    assert "DIRECT reads" in text and "T6" in text and "max_tier=T3" in text
    data_lines = [l for l in text.splitlines() if not l.startswith("#")]
    assert data_lines[0] == "taxon\tS1\tS2\tS3\tS4"          # the blank is not a column


# ── C3: toolbar evidence filter and user T6 marks re-render the panel ────────────────────────────────────────────────

def test_toolbar_evidence_filter_changes_the_matrix_and_triggers_a_rerender():
    p = make_panel()
    n_all = len(p._taxa_labels)
    assert n_all == 6                                          # T1 x5 + T3 x1 (Supported admits T1-T3)
    p._debounce.stop()
    p.set_evidence_filter(1, 0, "direct")                      # toolbar: T1 only
    assert p._debounce.isActive()                              # a re-render is scheduled
    p._update_all_slots()
    assert len(p._taxa_labels) == 5 and "Sp5" not in p._taxa_labels
    p.set_evidence_filter(6, 0, "direct")                      # filter off again
    p._update_all_slots()
    assert len(p._taxa_labels) == 6


def test_toolbar_read_filter_replaces_the_panel_min_reads_and_uses_its_basis():
    p = make_panel()
    p.set_evidence_filter(6, 10_000, "direct")
    p._update_all_slots()
    assert p._mat.size == 0
    p.set_evidence_filter(6, 0, "direct")
    p._update_all_slots()
    assert p._mat.size > 0


def test_follow_toolbar_off_ignores_the_toolbar_filter():
    p = make_panel()
    p._follow_cb.setChecked(False)
    p._debounce.stop()
    p.set_evidence_filter(1, 0, "direct")
    assert not p._debounce.isActive()
    p._update_all_slots()
    assert len(p._taxa_labels) == 6


def test_user_t6_mark_removes_the_taxon_and_its_reads_after_a_refresh():
    t = make_tree()
    p = make_panel(t)
    before = int(p._mat.sum())
    assert "Sp2" in p._taxa_labels
    reads_sp2 = int(p._mat[p._taxa_labels.index("Sp2")].sum())
    user_tier.apply_overrides(t, {"102"})                      # what the main window does on 'Mark as T6'
    p._debounce.stop()
    p.refresh_user_marks()
    assert p._debounce.isActive()
    p._update_all_slots()
    assert "Sp2" not in p._taxa_labels
    assert int(p._mat.sum()) == before - reads_sp2
    assert int(p._scoped.flagged.sum()) >= reads_sp2


def test_t6_taxon_is_never_readmitted_by_the_auth_combo():
    t = make_tree()
    t["children"][0]["children"][0]["children"][0]["metrics"]["authenticity_tier"] = 6
    t["children"][0]["children"][0]["children"][0]["metrics"]["composite_authenticity"] = 0.99
    p = make_panel(t)
    for label in cp.AUTH_FILTER_LABELS:
        p._auth_combo.setCurrentText(label)
        p._update_all_slots()
        assert "Sp0" not in p._taxa_labels, label


def test_analysis_panel_forwards_filter_and_marks_to_the_community_panel(monkeypatch):
    monkeypatch.setenv("FILLET_ENABLE_COMMUNITY", "1")
    from fillet.gui.analysis_panel import AnalysisPanel
    ap = AnalysisPanel()
    assert ap._community_panel is not None
    ap.set_evidence_filter(2, 5, "cumulative")
    assert ap._community_panel._evidence_state == (2, 5, "cumulative")
    ap._community_panel._debounce.stop()
    ap.refresh_user_marks()
    assert ap._community_panel._debounce.isActive()


def test_forwarding_is_a_noop_while_community_mode_is_hidden(monkeypatch):
    monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
    from fillet.gui.analysis_panel import AnalysisPanel
    ap = AnalysisPanel()
    assert ap._community_panel is None
    ap.set_evidence_filter(2, 5, "direct")
    ap.refresh_user_marks()


def test_main_window_pushes_filter_and_mark_changes_to_the_analysis_panel(monkeypatch):
    from fillet.gui.main_window import FilletMainWindow
    fake = mock.MagicMock()
    fake._evidence_state = (3, 7, "direct")
    FilletMainWindow._apply_evidence_filter(fake)
    fake._analysis_panel.set_evidence_filter.assert_called_once_with(3, 7, "direct")
    FilletMainWindow._after_user_tier_change(fake)
    fake._analysis_panel.refresh_user_marks.assert_called_once_with()


# ── C6: panel defects ────────────────────────────────────────────────────────────────────────────────────────────────

def test_start_stats_after_slot_zero_leaves_the_ordination_does_not_raise():
    """Old: RuntimeError 'wrapped C/C++ object of type QComboBox has been deleted' (the stale _dist_combo)."""
    p = make_panel()
    p._registry.set_manual_groups({"G1": ["S1", "S2"], "G2": ["S3", "S4"]})
    p._group_combo.setCurrentIndex(p._group_combo.findData("manual"))
    p._update_all_slots()
    p._slots[0]._on_dist_changed("Jaccard")
    p._slots[0]._chart_combo.setCurrentText("Alpha Diversity")
    _settle()
    _FakeWorker.calls.clear()
    with mock.patch.object(cp, "_StatsWorker", _FakeWorker):
        p._start_stats()                                       # raised before
    assert p._stats_metric == "Jaccard"                        # the remembered metric
    assert len(_FakeWorker.calls) == 1


def test_option_widget_attributes_are_dropped_with_their_widgets():
    s = _PlotSlot(0)
    s._chart_combo.setCurrentText("PCoA")
    assert hasattr(s, "_dist_combo")
    s._chart_combo.setCurrentText("Heatmap")
    assert not hasattr(s, "_dist_combo") and not hasattr(s, "_ellipse_cb")


def test_sedadna_checkbox_changes_the_default_metric_of_every_slot():
    """Old: the checkbox did nothing (every slot stayed on Horn-Morisita)."""
    p = make_panel()
    assert all(s._get_dist_metric() == "Horn-Morisita (sedaDNA)" for s in p._slots)
    p._sedadna_cb.setChecked(False)
    p._update_all_slots()
    assert all(s._get_dist_metric() == "Bray-Curtis" for s in p._slots)
    # a metric chosen on purpose survives later data pushes while the mode is unchanged
    p._slots[0]._on_dist_changed("Jaccard")
    p._update_all_slots()
    assert p._slots[0]._get_dist_metric() == "Jaccard"
    p._sedadna_cb.setChecked(True)
    p._update_all_slots()
    assert all(s._get_dist_metric() == "Horn-Morisita (sedaDNA)" for s in p._slots)
    assert p._slots[0]._dist_combo.currentText() == "Horn-Morisita (sedaDNA)"


def test_sedadna_mode_change_reschedules_the_stats():
    p = make_panel()
    p._registry.set_manual_groups({"G1": ["S1", "S2"], "G2": ["S3", "S4"]})
    p._group_combo.setCurrentIndex(p._group_combo.findData("manual"))
    p._update_all_slots()
    p._stats_debounce.stop()
    p._sedadna_cb.setChecked(False)
    p._update_all_slots()
    assert p._stats_debounce.isActive()


def test_the_dead_sync_checkbox_is_gone():
    s = _PlotSlot(0)
    assert not hasattr(s, "_sync_cb") and not hasattr(s, "_sync_scope")


def test_pca_slot_has_no_dist_combo_it_would_ignore():
    s = _PlotSlot(0)
    s._chart_combo.setCurrentText("PCA")
    assert not hasattr(s, "_dist_combo")


@pytest.mark.parametrize("fmt,choice", [("svg", "SVG (editable vector)"), ("pdf", "PDF (editable vector)"),
                                       ("png", "PNG (300 dpi)")])
def test_export_all_writes_the_chosen_format(tmp_path, monkeypatch, fmt, choice):
    """Old: fmt was hard-coded to 'png'."""
    p = make_panel()
    monkeypatch.setattr(cp.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path))
    monkeypatch.setattr(cp.QMessageBox, "information", lambda *a, **k: None)
    from qtpy.QtWidgets import QInputDialog
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **k: (choice, True))
    p._export_all()
    files = sorted(os.listdir(tmp_path))
    assert len(files) == 4 and all(f.endswith("." + fmt) for f in files), files
    head = (tmp_path / files[0]).read_bytes()[:8]
    assert {"svg": b"<?xml", "pdf": b"%PDF", "png": b"\x89PNG"}[fmt] in head or fmt == "svg"


def test_export_all_cancelled_format_writes_nothing(tmp_path, monkeypatch):
    p = make_panel()
    monkeypatch.setattr(cp.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path))
    from qtpy.QtWidgets import QInputDialog
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **k: ("", False))
    p._export_all()
    assert os.listdir(tmp_path) == []


def test_ellipse_tooltip_describes_a_data_ellipse_not_a_confidence_interval_of_the_centroid():
    tip = cp._TT["ellipses"]
    assert "data ellipse" in tip and "not a confidence interval" in tip
    assert "CI of the group centroid, NOT individual points" not in tip
    assert len(tip) <= 200


def _simper_panel():
    t = make_tree()
    p = make_panel(t)
    p._registry.set_manual_groups({"G1": ["S1"], "G2": ["S2"], "G3": ["S3", "S4"]})
    p._group_combo.setCurrentIndex(p._group_combo.findData("manual"))
    p._update_all_slots()
    p._slots[3]._chart_combo.setCurrentText("SIMPER")
    _settle()
    return p


def test_simper_pair_selector_lists_every_pair_and_draws_the_selected_one():
    p = _simper_panel()
    slot = p._slots[3]
    combo = slot._simper_combo
    labels = [combo.itemText(i) for i in range(combo.count())]
    assert labels == ["G1 vs G2", "G1 vs G3", "G2 vs G3", "All pairs"]
    combo.setCurrentIndex(2)
    titles = [a.get_title() for a in slot._fig.axes if a.get_title()]
    assert titles == ["SIMPER (Bray-Curtis): G2 vs G3"]
    combo.setCurrentIndex(3)                                   # all pairs, side by side
    titles = [a.get_title() for a in slot._fig.axes if a.get_title()]
    assert titles == ["SIMPER (Bray-Curtis): G1 vs G2", "SIMPER (Bray-Curtis): G1 vs G3", "SIMPER (Bray-Curtis): G2 vs G3"]


def test_stacked_bar_has_an_other_band_and_a_legend():
    t = make_tree()
    sp = [node(300 + i, f"Z{i}", "species", {s: 3 + (i % 5) for s in S[:4]}, tier=1) for i in range(30)]
    t["children"][0]["children"][0]["children"].extend(sp)
    finalize(t, S, blanks=("BLANK",))
    p = make_panel(t)
    slot = p._slots[0]
    slot._chart_combo.setCurrentText("Stacked Bar")
    ax = slot._fig.axes[0]
    labels = [txt.get_text() for txt in ax.get_legend().get_texts()]
    assert "Other taxa" in labels and len(labels) == 21
    tops = np.zeros(4)
    for patch in ax.patches:
        tops[int(round(patch.get_x() + patch.get_width() / 2))] = max(
            tops[int(round(patch.get_x() + patch.get_width() / 2))], patch.get_y() + patch.get_height())
    np.testing.assert_allclose(tops, 1.0, atol=1e-9)


# ── C7: the NMDS slot ───────────────────────────────────────────────────────────────────────────────────────────────

def test_nmds_slot_reports_kruskal_stress1_and_is_cached():
    pytest.importorskip("sklearn")
    p = make_panel()
    slot = p._slots[2]
    assert slot._chart == "NMDS"
    texts = [t.get_text() for a in slot._fig.axes for t in a.texts]
    assert any(t.startswith("Stress-1 = ") for t in texts), texts
    from fillet.gui import community_engine as ce
    D = ce.compute_distance_cached(slot._mat, slot._get_dist_metric())
    assert ce.run_nmds_cached(D) is ce.run_nmds_cached(D)


def test_nmds_slot_shows_the_fallback_message_when_scikit_learn_is_missing(monkeypatch):
    import builtins
    real_import = builtins.__import__

    def _blocked(name, *a, **k):
        if name == "sklearn" or name.startswith("sklearn."):
            raise ImportError("blocked")
        return real_import(name, *a, **k)

    from fillet.gui import community_engine as ce
    ce.clear_cache()
    monkeypatch.setattr(builtins, "__import__", _blocked)
    p = make_panel()
    slot = p._slots[2]
    texts = [t.get_text() for a in slot._fig.axes for t in a.texts]
    assert any("scikit-learn is not installed" in t for t in texts), texts
    assert any("NMDS fallback" in a.get_title() for a in slot._fig.axes)
    ce.clear_cache()
