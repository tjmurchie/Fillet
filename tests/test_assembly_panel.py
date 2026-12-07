"""Tests for fillet.gui.assembly_panel -- loading-indicator wiring only.

2026-07-23: the Assembly Candidates tab could sit blank for a long time on
first visit with only a small, easy-to-miss "Loading..." status label -- the
user assumed this was a rendering bug rather than a slow background load.
load_started/load_finished let MainWindow drive the shared status-bar
loading indicator (message + live % + ETA) alongside this panel's own label.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.assembly_panel import AssemblyPanel, _COLUMNS, _COLUMN_TOOLTIPS  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _candidate(**overrides):
    base = dict(
        sample_id="S1", taxon_id="1", taxon_name="Test taxon", taxon_rank="species",
        kingdom="animals", genome_type="nuclear", ref_mode="organelles-prokaryotes",
        direct_reads=500, n_covered_windows=30, mean_windows_per_ref=1.0,
        stack_concentration=0.1, composite_authenticity=0.8, direct_conflicted_fraction=0.0,
        est_mappable_reads=500.0, est_depth=10.0, est_breadth_pct=90.0, ref_genome_size_bp=16000,
        tier="A", tier_reason="reads 500 ≥ 100, windows 30 ≥ 25, stk 0.10 < 0.50",
        primary_accession=None, primary_accession_name=None, alt_accessions=[],
        competitive_flag=False, db_scope_note="", assembly_notes=[],
    )
    base.update(overrides)
    return SimpleNamespace(**base)


def _wait_for_lineage_load(panel):
    """Block until the background _LineageLoadWorker(s) started by the most
    recent _on_item_expanded() call finish, then pump the event loop so the
    cross-thread `finished` signal is actually delivered/processed (C2:
    the lookup now runs on a QThread instead of blocking the main thread)."""
    assert panel._lineage_workers, "expected _on_item_expanded to have started a background worker"
    for worker in list(panel._lineage_workers):
        worker.wait(2000)
    QApplication.processEvents()


class TestHeaderAndTierTooltips:
    """2026-07-23 finding: no column header (including "Tier") had any
    tooltip, and the A/B/C/D letter gave no explanation of what it meant
    or why a given candidate got that tier."""

    def test_every_column_has_a_header_tooltip(self):
        headers = {header for header, _, _, _ in _COLUMNS}
        missing = headers - set(_COLUMN_TOOLTIPS)
        assert not missing, f"Columns missing a header tooltip: {missing}"

    def test_header_items_actually_carry_the_tooltip(self):
        panel = AssemblyPanel()
        tier_col = [i for i, (h, *_) in enumerate(_COLUMNS) if h == "Readiness"][0]
        tip = panel._table.headerItem().toolTip(tier_col)
        assert tip != ""
        assert "assembly readiness" in tip.lower() and "evidence tier" in tip.lower()  # says it is NOT the evidence tier

    def test_tier_cell_tooltip_uses_this_candidates_own_reason(self):
        panel = AssemblyPanel()
        cand = _candidate(tier="A", tier_reason="reads 500 ≥ 100, windows 30 ≥ 25")
        panel._populate_table([cand])
        tier_col = [i for i, (h, *_) in enumerate(_COLUMNS) if h == "Readiness"][0]
        cell = panel._table.topLevelItem(0)
        tip = cell.toolTip(tier_col)
        assert "reads 500" in tip
        assert tip.startswith("Assembly readiness A:")


class TestHeaderLabelOverlapAndTierSummaryTooltips:
    """2026-07-24: the Sample:/Kingdom:/Genome type:/Min tier: labels sat as
    separate sibling widgets right next to their combo boxes with no fixed
    width, overlapping at narrower panel widths. Each combo's own default
    entry ("All samples"/"All kingdoms"/"All types"/"Any tier") already says
    what it filters, so the standalone labels were dropped in favor of a
    tooltip on the combo itself. Separately, the tier summary strip
    (Readiness A: N, Readiness B: N, ...) had no tooltip explaining what each tier
    means, unlike the tree's own per-candidate Tier cell tooltips."""

    def test_no_standalone_filter_labels_remain(self):
        panel = AssemblyPanel()
        # Only Refresh/Export QPushButtons should remain as "buttons with
        # text" in the filter row -- no bare QLabel("Sample:")-style widgets.
        from qtpy.QtWidgets import QLabel
        labels = panel.findChildren(QLabel)
        texts = {lbl.text() for lbl in labels}
        assert "Sample:" not in texts
        assert "Kingdom:" not in texts
        assert "Genome type:" not in texts
        assert "Min tier:" not in texts

    def test_each_filter_combo_has_a_tooltip_instead(self):
        panel = AssemblyPanel()
        assert panel._sample_combo.toolTip() != ""
        assert panel._kingdom_combo.toolTip() != ""
        assert panel._genome_type_combo.toolTip() != ""
        assert panel._min_tier_combo.toolTip() != ""

    def test_every_tier_summary_label_has_a_tooltip(self):
        panel = AssemblyPanel()
        for tier in ("A", "B", "C", "D", "COMPETITIVE"):
            tip = panel._tier_labels[tier].toolTip()
            assert tip != "", f"Tier {tier} summary label has no tooltip"

    def test_tier_summary_tooltip_text_matches_the_named_tier(self):
        panel = AssemblyPanel()
        assert "Assembly readiness A" in panel._tier_labels["A"].toolTip()
        assert "Assembly readiness D" in panel._tier_labels["D"].toolTip()
        assert panel._tier_labels["A"].text().startswith("Readiness A")
        assert "competitive" in panel._tier_labels["COMPETITIVE"].toolTip().lower()


class TestSpeciesOnlyWiring:
    """2026-07-23: Assembly Candidates showed genus/family/clade-level rows
    (e.g. plant clade "lamiids") -- the GUI's background worker must request
    species_only=True from get_assembly_candidates()."""

    def test_load_worker_requests_species_only(self, tmp_path, monkeypatch):
        from fillet.gui.assembly_panel import _LoadWorker
        import fillet.assembly_readiness as ar

        captured = {}

        def _fake_get_assembly_candidates(db, **kwargs):
            captured.update(kwargs)
            return []

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get_assembly_candidates)
        worker = _LoadWorker(str(tmp_path / "x.fillet"), None, None, None, "D")
        worker.run()
        assert captured.get("species_only") is True


class TestExpandableLineageSubRows:
    """2026-07-23: "within the species level candidate, you can click on it,
    and a few sub rows appear below showing the stats for reads to the
    species, genus, and family ranks". Genus/family stats are fetched lazily
    on first expand, not eagerly for every candidate up front."""

    def _taxon_col(self):
        return [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]

    def test_populate_adds_a_placeholder_child_without_fetching(self, monkeypatch):
        import fillet.assembly_readiness as ar
        called = []
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: called.append(1) or {"genus": None, "family": None},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        assert top.childCount() == 1  # dummy placeholder only
        assert called == []  # not fetched yet -- only on actual expand

    def test_expanding_fetches_and_replaces_dummy_with_real_rows(self, monkeypatch):
        import fillet.assembly_readiness as ar
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")
        family_cand = _candidate(taxon_id="10", taxon_name="TestFamily", taxon_rank="family")
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": genus_cand, "family": family_cand},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        _wait_for_lineage_load(panel)
        assert top.childCount() == 2
        taxon_col = self._taxon_col()
        labels = {top.child(i).text(taxon_col) for i in range(top.childCount())}
        assert any("Genus" in lbl and "TestGenus" in lbl for lbl in labels)
        assert any("Family" in lbl and "TestFamily" in lbl for lbl in labels)

    def test_no_lineage_data_shows_a_real_message_not_a_crash(self, monkeypatch):
        import fillet.assembly_readiness as ar
        monkeypatch.setattr(ar, "get_lineage_assembly_stats", lambda *a, **k: {"genus": None, "family": None})
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        _wait_for_lineage_load(panel)
        assert top.childCount() == 1
        assert "no" in top.child(0).text(0).lower()

    def test_repopulating_the_tree_while_a_lineage_fetch_is_in_flight_does_not_touch_the_stale_item(self, monkeypatch):
        """2026-09-13 regression (found during C2's own adversarial review):
        _on_item_expanded's background-worker finished-callback closure holds
        the raw QTreeWidgetItem it was started for. If the tree is repopulated
        (Refresh, a filter/sample change, set_data()/set_db_path()) while that
        worker is still in flight, Qt deletes the C++-side item out from under
        the closure -- touching it in the callback would raise "wrapped C/C++
        object of type QTreeWidgetItem has been deleted" (SIGABRT under a bare
        QApplication with no custom excepthook; a logged "Unexpected Error"
        dialog in the real shipped app, which does install one). The fix is a
        generation counter (_tree_generation, bumped by _populate_table()) the
        callback checks before touching its captured item."""
        import time
        import fillet.assembly_readiness as ar

        def _slow_lookup(*a, **k):
            time.sleep(0.2)
            return {"genus": None, "family": None}

        monkeypatch.setattr(ar, "get_lineage_assembly_stats", _slow_lookup)
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)  # starts the slow background fetch for `top`

        # Simulate a Refresh/filter/sample-change landing WHILE that fetch is
        # still running -- this is exactly what _populate_table() does on any
        # of those paths, and destroys the C++ side of every existing item,
        # including `top`.
        cand2 = _candidate(taxon_id="2000", taxon_name="OtherSpecies")
        panel._populate_table([cand2])
        new_top = panel._table.topLevelItem(0)

        # Let the stale worker's finished signal arrive and be processed --
        # pre-fix, this raises/aborts when the callback touches the deleted
        # `top`; post-fix, the generation mismatch makes it a clean no-op.
        _wait_for_lineage_load(panel)

        assert panel._table.topLevelItemCount() == 1
        assert new_top.text(self._taxon_col()) or True  # still a live, usable item
        assert "OtherSpecies" in panel._table.topLevelItem(0).text(self._taxon_col())

    def test_reentrant_repopulate_during_processevents_does_not_touch_the_stale_item(self, monkeypatch):
        """2026-09-13 (found during adversarial re-review of the fix above):
        _generation was originally captured AFTER load_started.emit()/
        QApplication.processEvents(), not before. If that processEvents()
        call reenters and dispatches a queued event that rebuilds the tree
        (e.g. a queued Refresh click -- trivially fast via M23's cache) BEFORE
        _on_item_expanded finishes starting the worker, the closure still
        captures the now-stale `item`, but _generation gets captured AFTER
        the rebuild too -- so it matches the CURRENT generation and the guard
        never fires, defeating it entirely. Fix: capture _generation before
        load_started.emit()/processEvents(), not after."""
        import time
        import fillet.assembly_readiness as ar
        from qtpy.QtWidgets import QApplication as _QApp

        def _slow_lookup(*a, **k):
            time.sleep(0.2)
            return {"genus": None, "family": None}

        monkeypatch.setattr(ar, "get_lineage_assembly_stats", _slow_lookup)
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)

        real_process_events = _QApp.processEvents
        state = {"reentered": False}

        def _reentrant_process_events(*a, **k):
            # Simulate a queued Refresh/filter-change event being dispatched
            # DURING this exact processEvents() pump, before _on_item_expanded
            # has finished starting its own worker.
            if not state["reentered"]:
                state["reentered"] = True
                cand2 = _candidate(taxon_id="2000", taxon_name="OtherSpecies")
                panel._populate_table([cand2])
            return real_process_events(*a, **k)

        monkeypatch.setattr(_QApp, "processEvents", _reentrant_process_events)
        panel._on_item_expanded(top)  # `top` is now stale by the time this returns
        monkeypatch.setattr(_QApp, "processEvents", real_process_events)

        _wait_for_lineage_load(panel)  # pre-fix: raises/aborts touching stale `top`

        assert panel._table.topLevelItemCount() == 1
        assert "OtherSpecies" in panel._table.topLevelItem(0).text(self._taxon_col())

    def test_re_expanding_does_not_refetch(self, monkeypatch):
        import fillet.assembly_readiness as ar
        calls = []
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")

        def _fake(*a, **k):
            calls.append(1)
            return {"genus": genus_cand, "family": None}

        monkeypatch.setattr(ar, "get_lineage_assembly_stats", _fake)
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        _wait_for_lineage_load(panel)
        panel._on_item_expanded(top)  # collapse/re-expand -- must not re-fetch
        assert len(calls) == 1


class TestClickSelectsTaxonInMainTree:
    """2026-07-24: Assembly Candidates was one of the only panels not wired
    to select its clicked row's taxon in the main tree (unlike top_table/
    krona/detail/top_taxa/bookmarks, all connected to _show_taxid_in_tree)."""

    def _taxon_col(self):
        return [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]

    def test_clicking_species_row_emits_its_taxid(self):
        panel = AssemblyPanel()
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(top, 0)
        assert captured == ["1000"]

    def test_clicking_genus_sub_row_emits_the_genus_taxid_not_the_species_one(self, monkeypatch):
        import fillet.assembly_readiness as ar
        genus_cand = _candidate(taxon_id="100", taxon_name="TestGenus", taxon_rank="genus")
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": genus_cand, "family": None},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        panel._on_item_expanded(top)
        _wait_for_lineage_load(panel)
        genus_row = top.child(0)
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(genus_row, 0)
        assert captured == ["100"]

    def test_clicking_placeholder_row_with_no_taxid_emits_nothing(self):
        panel = AssemblyPanel()
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)
        dummy_child = top.child(0)  # the "Loading…" placeholder, no taxid set
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._on_item_clicked(dummy_child, 0)
        assert captured == []


class TestLoadingSignals:
    def test_refresh_emits_load_started_before_starting_the_worker(self, tmp_path):
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel._refresh()
        assert started == [1]
        assert panel._status_lbl.text() == "Loading…"
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_on_loaded_emits_load_finished(self):
        panel = AssemblyPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([], "some error")
        assert finished == [1]


class TestLineageExpansionRunsInBackground:
    """C2 (2026-09-12): expanding a species row called
    get_lineage_assembly_stats() synchronously on the Qt main thread (no
    QThread, unlike _refresh()), with no load_started/load_finished emission
    and no QApplication.processEvents() call before starting -- freezing the
    whole GUI for however long the lookup took, with zero visual cue."""

    def test_on_item_expanded_returns_before_a_slow_lookup_completes(self, monkeypatch):
        import time
        import fillet.assembly_readiness as ar

        def _slow_lookup(*a, **k):
            time.sleep(0.3)
            return {"genus": None, "family": None}

        monkeypatch.setattr(ar, "get_lineage_assembly_stats", _slow_lookup)
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)

        start = time.monotonic()
        panel._on_item_expanded(top)
        elapsed = time.monotonic() - start
        # The 0.3s sleep lives inside the (fake) lookup; if _on_item_expanded
        # ran it directly on the calling thread (the pre-fix behavior), this
        # call itself would take ~0.3s instead of returning near-instantly.
        assert elapsed < 0.15, (
            f"_on_item_expanded blocked its caller for {elapsed:.3f}s -- the "
            "lineage lookup must run on a background QThread, not synchronously "
            "on the Qt main thread."
        )
        _wait_for_lineage_load(panel)  # drain the worker so the test exits clean

    def test_on_item_expanded_emits_load_started_and_load_finished(self, monkeypatch):
        import fillet.assembly_readiness as ar
        monkeypatch.setattr(
            ar, "get_lineage_assembly_stats",
            lambda *a, **k: {"genus": None, "family": None},
        )
        panel = AssemblyPanel()
        panel._db_path = "irrelevant.fillet"
        cand = _candidate(taxon_id="1000", taxon_name="TestSpecies")
        panel._populate_table([cand])
        top = panel._table.topLevelItem(0)

        started, finished = [], []
        panel.load_started.connect(lambda: started.append(1))
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_item_expanded(top)
        assert started == [1], "expanding a row must emit load_started like _refresh() does"
        assert finished == [], "load_finished must not fire until the background worker is actually done"
        _wait_for_lineage_load(panel)
        assert finished == [1]


class TestCandidateListCachingAcrossFilterOnlyChanges:
    """M23 (2026-09-12): kingdom/genome_type/min_tier are pure Python
    post-filters over an already-fully-fetched candidate list -- they never
    alter the SQL query (only sample_id does) -- but _refresh() had no
    caching layer, so changing only a filter dropdown re-ran the entire
    worker/query. The full per-sample candidate list is now cached and
    re-filtered in memory; only a genuine sample_id change re-dispatches
    the worker."""

    def _wait_for_worker(self, panel):
        assert panel._worker is not None
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_worker_is_dispatched_with_the_loosest_filters_so_it_is_cacheable(self, monkeypatch, tmp_path):
        import fillet.assembly_readiness as ar
        captured = {}

        def _fake_get(db, **kwargs):
            captured.update(kwargs)
            return []

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get)
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "x.fillet")
        panel._kingdom_combo.setCurrentText("Animals")
        panel._genome_type_combo.setCurrentText("mito")
        panel._min_tier_combo.setCurrentText("A only")
        panel._refresh()
        self._wait_for_worker(panel)
        # Dispatched with the loosest possible kingdom/genome_type/min_tier
        # (not the combo selections above) so the fetched list is the FULL
        # per-sample list, cacheable for later in-memory re-filtering.
        assert captured.get("kingdom_filter") is None
        assert captured.get("genome_type_filter") is None
        assert captured.get("min_tier") == "D"

    def test_second_refresh_with_only_a_filter_change_does_not_redispatch_worker(self, monkeypatch, tmp_path):
        import fillet.assembly_readiness as ar
        calls = []
        animal_cand = _candidate(taxon_id="1", taxon_name="Animal1", kingdom="animals", tier="A")
        plant_cand = _candidate(taxon_id="2", taxon_name="Plant1", kingdom="plants", tier="A")

        def _fake_get(db, **kwargs):
            calls.append(kwargs)
            return [animal_cand, plant_cand]

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get)
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "x.fillet")
        panel._refresh()
        self._wait_for_worker(panel)
        assert len(calls) == 1
        assert {c.taxon_name for c in panel._candidates} == {"Animal1", "Plant1"}

        # Change only the kingdom filter and "refresh" again (the only way a
        # filter change ever takes effect, since the combos aren't wired to
        # auto-refresh) -- must re-filter the cache, not re-dispatch.
        panel._kingdom_combo.setCurrentText("Animals")
        panel._refresh()
        assert len(calls) == 1, "changing only a filter dropdown must not re-dispatch the worker/query"
        assert [c.taxon_name for c in panel._candidates] == ["Animal1"]

    def test_genuinely_new_sample_id_does_redispatch(self, monkeypatch, tmp_path):
        import fillet.assembly_readiness as ar
        calls = []

        def _fake_get(db, **kwargs):
            calls.append(kwargs.get("sample_id"))
            return []

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get)
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "x.fillet")
        panel._sample_combo.addItem("S1")
        panel._refresh()
        self._wait_for_worker(panel)
        assert calls == [None]

        panel._sample_combo.setCurrentText("S1")
        panel._refresh()
        self._wait_for_worker(panel)
        assert calls == [None, "S1"]

    def test_set_db_path_invalidates_the_cache(self, monkeypatch, tmp_path):
        import fillet.assembly_readiness as ar
        calls = []

        def _fake_get(db, **kwargs):
            calls.append(1)
            return []

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get)
        panel = AssemblyPanel()
        panel.set_db_path(str(tmp_path / "a.fillet"))
        self._wait_for_worker(panel)
        assert len(calls) == 1

        panel.set_db_path(str(tmp_path / "b.fillet"))
        self._wait_for_worker(panel)
        assert len(calls) == 2, "opening a different db must not keep serving a cached candidate list"


class TestReentrantRefreshDoesNotOrphanOrMisfileAWorker:
    """2026-09-14: _refresh()'s own QApplication.processEvents() call (there
    only so the "Loading..." label can paint before the worker starts) can be
    reentered -- e.g. by a queued Refresh click for a DIFFERENT sample
    landing mid-dispatch, the same class of reentrancy already documented and
    guarded against for _on_item_expanded's own processEvents() call. If it
    is reentered, the inner _refresh() call dispatches its own _LoadWorker
    and assigns it to self._worker/self._pending_sample_id; when the OUTER
    call resumes, it overwrites both with ITS OWN new worker/sample_id,
    orphaning the inner worker. Confirmed via direct reproduction that this:
    (1) can mis-file a worker's results under the wrong sample_id cache key
    once self._pending_sample_id has been reassigned by the newer dispatch,
    and (2) since _LoadWorker (unlike _LineageLoadWorker, kept alive via
    _lineage_workers) held no strong ref list of its own, can abort the
    whole process with "QThread: Destroyed while thread is still running"
    if the orphaned worker is still actually running when garbage collected.
    Fix: a _workers strong-ref list (mirrors _lineage_workers), plus
    capturing sample_id/worker per-dispatch via closure so _on_loaded never
    has to read back the shared, mutable self._pending_sample_id/self._worker."""

    def test_reentrant_refresh_for_a_different_sample_does_not_crash_or_misfile_the_cache(
        self, monkeypatch, tmp_path
    ):
        import fillet.assembly_readiness as ar
        from qtpy.QtWidgets import QApplication as _QApp

        calls = []
        cand_a = _candidate(taxon_id="1", taxon_name="FromA")
        cand_b = _candidate(taxon_id="2", taxon_name="FromB")

        def _fake_get(db, **kwargs):
            sid = kwargs.get("sample_id")
            calls.append(sid)
            return [cand_a] if sid == "A" else [cand_b]

        monkeypatch.setattr(ar, "get_assembly_candidates", _fake_get)
        panel = AssemblyPanel()
        panel._db_path = str(tmp_path / "x.fillet")
        panel._sample_combo.addItem("A")
        panel._sample_combo.addItem("B")

        real_process_events = _QApp.processEvents
        state = {"reentered": False}

        def _reentrant_process_events(*a, **k):
            # Simulate a queued Refresh click for a DIFFERENT sample landing
            # during this exact processEvents() pump, before the outer
            # _refresh() call has reassigned self._worker/_pending_sample_id
            # for its own (still-loosest, sample "A") dispatch.
            if not state["reentered"]:
                state["reentered"] = True
                panel._sample_combo.setCurrentText("B")
                panel._refresh()
            return real_process_events(*a, **k)

        monkeypatch.setattr(_QApp, "processEvents", _reentrant_process_events)
        panel._sample_combo.setCurrentText("A")
        panel._refresh()  # pre-fix: could abort with "QThread: Destroyed..."
        monkeypatch.setattr(_QApp, "processEvents", real_process_events)

        # Drain whichever worker self._worker ended up pointing at, then let
        # any other still-tracked (previously orphaned, pre-fix) workers
        # finish too, and pump the event loop so both finished signals are
        # actually delivered/processed.
        assert panel._worker is not None
        panel._worker.wait(2000)
        for worker in list(panel._workers):
            worker.wait(2000)
        for _ in range(5):
            QApplication.processEvents()

        assert sorted(calls) == ["A", "B"], "both dispatches should have actually run"
        assert [c.taxon_name for c in panel._full_candidates_by_sample.get("A", [])] == ["FromA"], (
            "sample A's own results must be cached under key 'A', not mis-filed under "
            "whichever sample_id happened to be current when its finished signal arrived"
        )
        assert [c.taxon_name for c in panel._full_candidates_by_sample.get("B", [])] == ["FromB"], (
            "sample B's own results must be cached under key 'B', not mis-filed under "
            "whichever sample_id happened to be current when its finished signal arrived"
        )


class TestNumericColumnsSortNumerically:
    """2026-10 audit finding: all 6 numeric columns (direct reads, est.
    depth, est. breadth%, windows, stack concentration, composite
    authenticity) sorted lexicographically as text ('1000' < '9' as
    strings), defeating this panel's main use case -- finding the best
    assembly candidates by read count/depth/breadth. Same bug class and same
    fix (a QTreeWidgetItem.__lt__ override comparing a stashed numeric
    value) already proven in main_window.py's TaxaDataTable/_NumericItem for
    the equivalent QTableWidget case."""

    def _col(self, attr):
        from fillet.gui.assembly_panel import _COLUMNS
        return [i for i, (_, a, _, _) in enumerate(_COLUMNS) if a == attr][0]

    def test_direct_reads_sorts_numerically_not_lexicographically(self):
        from qtpy.QtCore import Qt as _Qt
        panel = AssemblyPanel()
        # Lexicographically "1000" < "9" < "90" -- numerically 9 < 90 < 1000.
        cands = [
            _candidate(taxon_name="Nine", direct_reads=9),
            _candidate(taxon_name="Ninety", direct_reads=90),
            _candidate(taxon_name="Thousand", direct_reads=1000),
        ]
        panel._populate_table(cands)
        col = self._col("direct_reads")
        panel._table.sortByColumn(col, _Qt.AscendingOrder)
        order = [panel._table.topLevelItem(i).text(0) for i in range(3)]
        assert order == ["Nine", "Ninety", "Thousand"], (
            f"expected ascending numeric order by direct_reads, got {order} "
            f"-- lexicographic string sort would give ['Thousand', 'Nine', 'Ninety']"
        )

    def test_composite_authenticity_float_column_sorts_numerically(self):
        from qtpy.QtCore import Qt as _Qt
        panel = AssemblyPanel()
        cands = [
            _candidate(taxon_name="Low", composite_authenticity=0.05),
            _candidate(taxon_name="Mid", composite_authenticity=0.5),
            _candidate(taxon_name="High", composite_authenticity=0.9),
        ]
        panel._populate_table(cands)
        col = self._col("composite_authenticity")
        panel._table.sortByColumn(col, _Qt.AscendingOrder)
        order = [panel._table.topLevelItem(i).text(0) for i in range(3)]
        assert order == ["Low", "Mid", "High"]
