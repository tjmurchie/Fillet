"""Tests for fillet.gui.main_window -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): tier 0
("Rejected") is a real, meaningful classification (relic_lca.py) computed
alongside a real authenticity_badge for every tier including 0 -- but
several places in this file collapsed "no tier assessed" and "genuinely
rejected tier 0" into the same falsy/blank representation, making a
rejected/contaminant-flagged taxon indistinguishable from one that was
never assessed at all (same bug class already found and fixed across
analysis_panel.py and tree_graphics.py this session).
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402

from fillet.gui.main_window import (  # noqa: E402
    TaxonDetailPanel,
    TaxaDataTable,
    SampleFilterPanel,
    ColorLegendPanel,
    DarkTaxidPanel,
    _DarkTaxaLoadWorker,
    _support_color,
    _open_file_with_path_bar,
    _TerminalLogWindow,
    SoftwareVersionsPanel,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestSoftwareVersionsPanelReferenceDbManifests:
    """Manifest Phase 2: reference-DB build-provenance rows appended to the
    Software/Versions panel's table (`main_window.py::SoftwareVersionsPanel`),
    sourced from the .fillet meta table's nt_db_manifest_json/
    kraken_db_manifest_json keys (viewer_sqlite.py)."""

    def test_absent_by_default(self):
        panel = SoftwareVersionsPanel()
        panel.load_from_meta({"versions_json": '{"fillet": {"version": "0.10.5"}}'})
        assert panel._db_manifests == {}
        assert panel._db_manifest_rows() == []

    def test_nt_db_manifest_appended_as_row(self):
        panel = SoftwareVersionsPanel()
        import json
        nt_manifest = json.dumps({
            "build_id": "FILLET-NT-2026-06-11-aaaa1111",
            "created_at": "2026-06-11T08:00:00+00:00",
            "source": {"nt_snapshot_date": "2026-06-11"},
        })
        panel.load_from_meta({
            "versions_json": '{"fillet": {"version": "0.10.5"}}',
            "nt_db_manifest_json": nt_manifest,
        })
        rows = panel._db_manifest_rows()
        assert len(rows) == 1
        assert rows[0]["component"] == "NT BLAST DB"
        assert rows[0]["version"] == "FILLET-NT-2026-06-11-aaaa1111"
        assert "snapshot: 2026-06-11" in rows[0]["notes"]

    def test_both_manifests_appended(self):
        panel = SoftwareVersionsPanel()
        import json
        panel.load_from_meta({
            "versions_json": '{"fillet": {"version": "0.10.5"}}',
            "nt_db_manifest_json": json.dumps({"build_id": "FILLET-NT-x", "created_at": "2026-06-11"}),
            "kraken_db_manifest_json": json.dumps({"build_id": "FILLET-KRAKEN-y", "created_at": "2026-07-20"}),
        })
        rows = panel._db_manifest_rows()
        components = {r["component"] for r in rows}
        assert components == {"NT BLAST DB", "KrakenUniq DB"}

    def test_corrupt_manifest_json_ignored_not_crashed(self):
        panel = SoftwareVersionsPanel()
        panel.load_from_meta({
            "versions_json": '{"fillet": {"version": "0.10.5"}}',
            "nt_db_manifest_json": "{not valid json",
        })
        assert panel._db_manifest_rows() == []

    def test_populate_table_includes_manifest_rows(self):
        panel = SoftwareVersionsPanel()
        import json
        panel.load_from_meta({
            "versions_json": '{"fillet": {"version": "0.10.5"}}',
            "nt_db_manifest_json": json.dumps({"build_id": "FILLET-NT-x", "created_at": "2026-06-11"}),
        })
        # _populate_table is called internally by load_from_meta(); confirm
        # the real QTableWidget ended up with the extra row, not just that
        # _db_manifest_rows() alone returns the right data.
        found = any(
            panel._table.item(r, 0) and panel._table.item(r, 0).text() == "NT BLAST DB"
            for r in range(panel._table.rowCount())
        )
        assert found


class TestDetailPanelTierZero:
    def test_tier_zero_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "1", "name": "RejectedTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 0, "authenticity_badge": "X", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Evidence tier" in panel._field_labels

    def test_tier_one_still_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "2", "name": "GoodTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 1, "authenticity_badge": "★", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Evidence tier" in panel._field_labels

    def test_no_tier_data_and_no_damage_omits_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "3", "name": "Unassessed", "rank": "species",
            "metrics": {"by_sample": {}},
        }
        panel.show_node(node)
        assert "Evidence tier" not in panel._field_labels


class TestDetailPanelPerSampleTierFallback:
    """With no top-level tier, the detail panel shows the WORST per-sample
    tier (tier 0 "Rejected" counts as the worst) and the badge of the sample
    that holds it, so a taxon flagged in any sample never looks clean."""

    def _authenticity_text(self, panel):
        from qtpy.QtWidgets import QLabel
        texts = [lbl.text() for lbl in panel.findChildren(QLabel) if "tier " in lbl.text()]
        assert len(texts) == 1, texts
        return texts[0]

    def test_a_rejected_sample_wins_over_a_real_tier(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "4", "name": "Mixed", "rank": "species",
            "metrics": {"by_sample": {
                "S1": {"authenticity_tier": 2, "authenticity_badge": "●"},
                "S2": {"authenticity_tier": 0, "authenticity_badge": "✕"},
            }},
        }
        panel.show_node(node)
        assert self._authenticity_text(panel).startswith("✕  tier 0  (") and self._authenticity_text(panel).endswith(" lines)")

    def test_weakest_real_tier_wins_with_its_own_badge(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "4", "name": "Mixed", "rank": "species",
            "metrics": {"by_sample": {
                "S1": {"authenticity_tier": 4, "authenticity_badge": "◇"},
                "S2": {"authenticity_tier": 1, "authenticity_badge": "★"},
            }},
        }
        panel.show_node(node)
        assert self._authenticity_text(panel).startswith("◆  tier 4  (")   # diamond text glyph comes from the tier number, not the stored badge column and self._authenticity_text(panel).endswith(" lines)")

    def test_tree_node_uses_the_same_rule(self):
        from fillet.gui.tree_graphics import _LayoutNode
        node = _LayoutNode({
            "taxid": "4", "name": "Mixed", "rank": "species",
            "metrics": {"by_sample": {
                "S1": {"authenticity_tier": 3, "authenticity_badge": "◆"},
                "S2": {"authenticity_tier": 1, "authenticity_badge": "★"},
            }},
        }, depth=0)
        assert node.authenticity_tier == 3
        assert node.authenticity_badge == "◆"


class TestDetailPanelSimulationSection:
    """Phase E: 'Simulation Ground Truth' detail-panel section (main_window.py's
    TaxonDetailPanel.show_node()), populated straight from the simulation_* fields
    ViewerDB.payload() attaches to a node's metrics -- no extra DB query."""

    def test_no_simulation_data_omits_section(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "1", "name": "PlainTaxon", "rank": "species",
            "metrics": {"by_sample": {}},
        }
        panel.show_node(node)
        assert "Simulated reads" not in panel._field_labels

    def test_zero_simulated_reads_omits_section(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "2", "name": "NeverSimulated", "rank": "species",
            "metrics": {"by_sample": {}, "simulation_n_simulated": 0},
        }
        panel.show_node(node)
        assert "Simulated reads" not in panel._field_labels

    def test_simulation_data_present_shows_section_and_counts(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "3", "name": "SimTaxon", "rank": "species",
            "metrics": {
                "by_sample": {},
                "simulation_n_simulated": 10,
                "simulation_n_TP_exact": 8,
                "simulation_n_FP_severe": 2,
                "simulation_recall": 1.0,
                "simulation_divergence": 0.2,
                "simulation_mean_tas": 0.8,
            },
        }
        panel.show_node(node)
        assert "Simulated reads" in panel._field_labels
        assert "TP exact" in panel._field_labels
        assert "FP severe" in panel._field_labels
        assert "Recall" in panel._field_labels
        assert "Divergence" in panel._field_labels
        assert "Mean TAS" in panel._field_labels
        # Zero-count categories not present in this node must not render a row
        assert "Near TP" not in panel._field_labels
        assert "TN (dedup)" not in panel._field_labels


class TestDataTableTierFormat:
    def _tier_cell(self, table, metrics):
        cols = [key for _, key, _ in table._COLS]
        idx = cols.index("authenticity_tier")
        row = table._extract_row({"name": "X", "rank": "species", "taxid": "1"}, metrics, [])
        return row[idx]

    def test_tier_zero_renders_as_zero_not_blank(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {"authenticity_tier": 0})
        assert display == "0"
        assert numeric == 0.0

    def test_tier_one_renders_normally(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {"authenticity_tier": 1})
        assert display == "1"
        assert numeric == 1.0

    def test_missing_tier_renders_blank(self):
        table = TaxaDataTable()
        display, numeric = self._tier_cell(table, {})
        assert display == ""


class TestDataTableLoadExcludesVirtualNodes:
    """2026-10 audit finding: TaxaDataTable.load() -> _collect_nodes()
    flattened the WHOLE tree with no virtual-node awareness at all, so
    __unclassified__/__no_hits__ pseudo-taxa appeared as real taxa rows --
    counted toward totals, exported to CSV, offered a dead NCBI link (no
    real taxid), and (being typically the single largest bucket) dominating
    the colour gradient so every real taxon rendered at the base colour."""

    def _tree_with_virtual_branch(self):
        return {
            "taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 600},
            "children": [
                {
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "virtual", "is_virtual_node": True,
                    "metrics": {"hard_reads": 500, "weighted_reads": 0.0, "direct_hard_reads": 500},
                    "children": [
                        {
                            "taxid": "__no_hits__", "name": "No alignments",
                            "rank": "virtual", "is_virtual_node": True,
                            "metrics": {"hard_reads": 500, "weighted_reads": 0.0, "direct_hard_reads": 500},
                            "children": [],
                        },
                    ],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {"hard_reads": 100}, "children": [],
                },
            ],
        }

    def test_load_excludes_virtual_nodes_from_self_nodes(self):
        table = TaxaDataTable()
        table.load(self._tree_with_virtual_branch(), ["S1"])
        taxids = {n.get("taxid") for n in table._nodes}
        assert "9" in taxids
        assert "1" in taxids  # the root itself is a real node, kept
        assert "__unclassified__" not in taxids
        assert "__no_hits__" not in taxids

    def test_rendered_rows_never_include_a_virtual_taxid(self):
        table = TaxaDataTable()
        table.load(self._tree_with_virtual_branch(), ["S1"])
        for row in range(table._table.rowCount()):
            item0 = table._table.item(row, 0)
            stashed = item0.data(Qt.UserRole + 1)
            assert not stashed.get("is_virtual_node")


class TestSelectionMenuExcludesVirtualNodes:
    """2026-10 audit finding: _show_selection_menu()'s "Select top N by
    reads" and "Select all visible nodes" actions both leaked virtual/
    pseudo-taxon taxids (__unclassified__ etc.) into the real multi-
    selection -- __unclassified__ is typically the single LARGEST bucket by
    reads, so it routinely won the "top N" cut, and from there flowed into
    TSV export / saved-selection persistence. A separate code path from
    selection_panel.py's own already-fixed "Top N by reads" quick-select
    tool (item 18/20 earlier this session)."""

    def _tree_with_virtual_branch(self):
        return {
            "taxid": "1", "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 600},
            "children": [
                {
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "virtual", "is_virtual_node": True,
                    "metrics": {"hard_reads": 500, "weighted_reads": 0.0, "direct_hard_reads": 500},
                    "children": [],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {"hard_reads": 100}, "children": [],
                },
            ],
        }

    def _trigger_menu_action(self, win, monkeypatch, action_text):
        from qtpy.QtWidgets import QMenu

        captured = {}
        orig_add_action = QMenu.addAction

        def _spy_add_action(self_menu, text, *a, **kw):
            act = orig_add_action(self_menu, text, *a, **kw)
            captured[text] = act
            return act

        monkeypatch.setattr(QMenu, "addAction", _spy_add_action)
        monkeypatch.setattr(QMenu, "exec", lambda *a, **kw: None)

        win._show_selection_menu()
        captured[action_text].trigger()

    def test_select_top_n_excludes_virtual_node(self, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._tree_data = self._tree_with_virtual_branch()
            self._trigger_menu_action(win, monkeypatch, "Select top 10 by reads")
            assert "__unclassified__" not in win._tree_widget._multi_selected_taxids
            assert "9" in win._tree_widget._multi_selected_taxids
        finally:
            win.close()

    def test_select_all_visible_excludes_virtual_node(self, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            tree = self._tree_with_virtual_branch()
            win._node_map = {}
            win._build_lineage_map(tree, [])
            self._trigger_menu_action(win, monkeypatch, "Select all visible nodes")
            assert "__unclassified__" not in win._tree_widget._multi_selected_taxids
            assert "9" in win._tree_widget._multi_selected_taxids
        finally:
            win.close()


class TestDataTableRenderPerformanceFix:
    """2026-07-24 bug (user report: "View: Data lagged before loading" --
    confirmed on a real production file, 15.5 seconds for only 223 visible
    rows). Root cause, found via profiling: `item.setData(Qt.UserRole + 1,
    n)` stored the FULL node dict (including its own nested `children` --
    the whole subtree beneath it, for any non-leaf node) on EVERY column of
    every row (21x redundant) -- storing an arbitrary Python object via Qt's
    setData() is >100x slower than a native str/int per call, confirmed by
    direct microbenchmark (0.63ms vs 0.0004ms). Fixed by storing a
    children-stripped shallow copy exactly ONCE per row (column 0 only),
    since every reader (_on_sel, _show_context_menu,
    _sync/_highlight_taxids_in_data) only ever needs taxid/name/rank/
    metrics/flags, never `children`. Measured speedup on the real file:
    15.57s -> 0.046s (~340x)."""

    def _big_node(self, taxid="9999", n_children=50):
        # A non-leaf node whose `children` subtree is nontrivial -- the
        # exact shape that made the original bug so expensive on a real file
        # (higher-rank nodes pool many descendants under `children`).
        return {
            "taxid": taxid, "name": "TestSpecies", "rank": "species",
            "metrics": {"hard_reads": 500, "authenticity_tier": 1}, "flags": [],
            "children": [{"taxid": str(i), "name": f"Child{i}", "rank": "species",
                          "metrics": {}, "flags": [], "children": []} for i in range(n_children)],
        }

    def test_set_data_called_once_per_row_not_once_per_column(self, monkeypatch):
        table = TaxaDataTable()
        table._nodes = [self._big_node()]
        calls = []
        from qtpy.QtWidgets import QTableWidgetItem
        orig_set_data = QTableWidgetItem.setData

        def _spy(self_item, role, value):
            if role == Qt.UserRole + 1:
                calls.append(value)
            return orig_set_data(self_item, role, value)

        monkeypatch.setattr(QTableWidgetItem, "setData", _spy)
        table._render()
        assert len(calls) == 1, f"expected exactly 1 UserRole+1 setData call per row, got {len(calls)}"

    def test_stashed_node_excludes_children_but_keeps_everything_else_needed(self):
        table = TaxaDataTable()
        node = self._big_node(n_children=3)
        table._nodes = [node]
        table._render()
        item0 = table._table.item(0, 0)
        stashed = item0.data(Qt.UserRole + 1)
        assert "children" not in stashed
        assert stashed["taxid"] == "9999"
        assert stashed["name"] == "TestSpecies"
        assert stashed["metrics"]["hard_reads"] == 500

    def test_selecting_a_row_still_emits_the_real_node_via_on_sel(self):
        table = TaxaDataTable()
        table._nodes = [self._big_node()]
        table._render()
        captured = []
        table.node_selected.connect(captured.append)
        table._table.selectRow(0)  # itemSelectionChanged already fires _on_sel()
        assert captured
        assert captured[-1]["taxid"] == "9999"

    def test_context_menu_still_resolves_the_real_node_regardless_of_clicked_column(self):
        table = TaxaDataTable()
        table._nodes = [self._big_node()]
        table._render()
        # Select a cell in a column other than 0 (context menu is triggered
        # from wherever the user right-clicked, not necessarily column 0).
        table._table.setCurrentCell(0, 3)
        table._table.selectRow(0)
        rows = table._table.selectedItems()
        assert rows  # sanity: selection produced items across multiple columns
        item0 = table._table.item(rows[0].row(), 0)
        n = item0.data(Qt.UserRole + 1)
        assert n["taxid"] == "9999"


class TestLoadingEtaEstimate:
    """2026-07-24 (item 6): loading operations should give an up-front ETA
    hint where one is known, rather than only the REACTIVE eta (which only
    appears once real progress has been reported and >5s have elapsed --
    too late for anything that finishes in, say, 8 seconds)."""

    def test_format_duration_seconds(self):
        from fillet.gui.main_window import FilletMainWindow
        assert FilletMainWindow._format_duration(8) == "8s"

    def test_format_duration_minutes(self):
        from fillet.gui.main_window import FilletMainWindow
        assert FilletMainWindow._format_duration(125) == "2m05s"

    def test_format_duration_hours(self):
        from fillet.gui.main_window import FilletMainWindow
        assert FilletMainWindow._format_duration(3900) == "1h05m"

    def test_loading_start_with_estimate_shows_tilde_eta_immediately(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._loading_start("Loading…", estimated_seconds=12)
            assert win._eta_lbl.text() == "~ETA 12s"
        finally:
            win.close()

    def test_loading_start_without_estimate_leaves_eta_blank(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._loading_start("Loading…")
            assert win._eta_lbl.text() == ""
        finally:
            win.close()


class TestSupportColorDeadFlag:
    def test_low_read_support_still_flags_red(self):
        assert _support_color(["low_read_support"], 5) is not None

    def test_dead_phylo_isolated_flag_no_longer_referenced(self):
        """phylo_isolated was never a real flag (relic_lca.py never writes
        it) -- a node carrying only that flag string must be colored by the
        normal read-count-based scale, not forced red, since nothing in the
        real pipeline ever produces this flag."""
        from qtpy.QtGui import QColor
        red = _support_color(["low_read_support"], 5)
        result = _support_color(["phylo_isolated"], 150)
        assert result.name() != red.name()


class TestFilterPresets:
    """The toolbar's old Min. support combo was replaced by the evidence-tier / minimum-read filter. The old Well-supported
    preset is gone: the Presets menu follows the six-tier scheme (T1 only, T1 to T2, T1 to T3, plus minimum-read presets);
    Flagged only keeps the internal 'flagged' support level; Reset clears both."""

    @pytest.mark.parametrize("key, want", [("t1", (1, 0)), ("t1_t2", (2, 0)), ("t1_t3", (3, 0)), ("t1_t3_reads10", (3, 10)),
                                           ("reads10", (6, 10)), ("reads100", (6, 100))])
    def test_tier_presets_set_min_tier_and_reads(self, key, want):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            assert win.apply_preset(key)
            assert win.evidence_filter()[:2] == want and win.evidence_filter()[2] == "direct" and win._support_key == "all"
            assert win._min_reads_spin.value() == 0 and win._min_damage_spin.value() == 0.0
            assert not win.apply_preset("well_supported") and not win.apply_preset("authenticated")
        finally:
            win.close()
            win.deleteLater()

    def test_preset_flagged_selects_flagged_and_reset_clears(self):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            win._preset_flagged()
            assert win._support_key == "flagged" and win.evidence_filter()[:2] == (6, 0)
            win.apply_preset("t1_t3")
            win._preset_reset()
            assert win._support_key == "all" and win.evidence_filter()[:2] == (6, 0)
        finally:
            win.close()
            win.deleteLater()


class TestCloseEventClosesZipContainerTempFile:
    """2026-10 audit finding: closeEvent() never called self._db.close(), so
    every zip-container .fillet ever opened leaked its full extracted temp
    SQLite file permanently. ViewerDB.__del__ falls back to the same close(),
    but a QMainWindow holding a ViewerDB via Qt-parented signal connections
    is exactly the kind of reference cycle CPython's GC doesn't promptly
    collect, so relying on __del__ wasn't actually working in practice."""

    def test_close_removes_the_extracted_zip_temp_file(self, tmp_path):
        import sqlite3
        from fillet.gui.main_window import FilletMainWindow
        from fillet.viewer_sqlite import ViewerDB, _wrap_sqlite_in_zip

        sqlite_db = tmp_path / "sample.fillet"
        con = sqlite3.connect(str(sqlite_db))
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
        con.execute("INSERT INTO meta VALUES ('samples', '[]')")
        con.commit()
        con.close()

        zip_db = tmp_path / "zipped.fillet"
        _wrap_sqlite_in_zip(sqlite_db, zip_db)

        db = ViewerDB(str(zip_db))
        # The connection's own real file path IS the extracted temp file --
        # ask SQLite directly rather than reaching into a private attribute.
        temp_path = Path(db.con.execute("PRAGMA database_list").fetchone()[2])
        assert temp_path.exists()

        win = FilletMainWindow()
        win._db = db
        try:
            win.close()
            assert not temp_path.exists(), (
                "closeEvent() must clean up the extracted zip temp file via "
                "self._db.close(), not leave it behind"
            )
        finally:
            win.deleteLater()


class TestOpenFileDialogPasteFilterNoNameError:
    """2026-07 finding, from Tyler's real GUI crash logs (~/.fillet/crashes):
    _open_file_with_path_bar()'s nested _PasteFixFilter.eventFilter() raised
    "NameError: cannot access free variable 'QEvent' where it is not
    associated with a value in enclosing scope" on a real keypress, twice in
    production weeks apart (crash_2026-06-22_11-20-03.txt,
    crash_2026-07-08_12-46-26.txt). Root cause: Qt/QObject/QEvent were
    re-imported locally inside this function even though they're already
    module-level names (main_window.py's own top-of-file import) -- the
    local re-import turned them into closure-cell free variables captured
    by the nested class, and by the time Qt's event loop actually invoked
    eventFilter() as a real callback (the installed filter/combo box
    outlives this function's own local stack frame), the cell was empty.
    Fixed by dropping the redundant local import so eventFilter() resolves
    Qt/QEvent as ordinary module globals instead of a closure.

    Note: a live QApplication.sendEvent() call made SYNCHRONOUSLY within the
    same _open_file_with_path_bar() call (below) passes both before and
    after the fix -- the real crash only manifested once Qt actually
    invoked the callback well after this function's own local stack frame
    had returned, a timing/frame-lifetime detail a synchronous test can't
    force. The bytecode-level test below verifies the actual fixed
    mechanism (QEvent/Qt no longer closure freevars) directly, and DOES
    discriminate pre- vs post-fix.
    """

    def test_event_filter_no_longer_captures_qevent_qt_as_closures(self):
        """The real, deterministic regression check: pre-fix, QEvent/Qt
        were free variables (LOAD_DEREF closure cells) inside eventFilter();
        post-fix they resolve as ordinary module globals (LOAD_GLOBAL),
        which is what actually eliminates the frame-lifetime fragility."""
        def find_nested(co, name):
            for const in co.co_consts:
                if hasattr(const, "co_name"):
                    if const.co_name == name:
                        return const
                    found = find_nested(const, name)
                    if found:
                        return found
            return None

        ef = find_nested(_open_file_with_path_bar.__code__, "eventFilter")
        assert ef is not None, "could not locate the nested eventFilter method"
        assert "QEvent" not in ef.co_freevars
        assert "Qt" not in ef.co_freevars
        assert "QObject" not in ef.co_freevars
        # And they must still be reachable, just as globals now
        assert "QEvent" in ef.co_names
        assert "Qt" in ef.co_names

    def test_paste_filter_handles_real_ctrl_v_keypress_without_crashing(self):
        from qtpy.QtWidgets import QComboBox, QFileDialog
        from qtpy.QtCore import QTimer, QEvent, Qt
        from qtpy.QtGui import QKeyEvent

        captured = {}

        def grab_and_close():
            for w in QApplication.topLevelWidgets():
                if isinstance(w, QFileDialog):
                    combos = w.findChildren(QComboBox)
                    if combos:
                        look_in = combos[0]
                        ev = QKeyEvent(QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier)
                        try:
                            QApplication.sendEvent(look_in, ev)
                        except Exception as exc:  # pragma: no cover - failure path
                            captured["error"] = exc
                    w.reject()
                    return

        QTimer.singleShot(50, grab_and_close)
        _open_file_with_path_bar(None, "Test", "/tmp", "All (*)")

        assert "error" not in captured, f"eventFilter raised: {captured.get('error')!r}"


def _shortcut_collisions(win):
    """Return a list of ``(key, first_name, second_name)`` collisions across
    both live ``QAction``\\ s and plain ``QShortcut``\\ s parented on ``win``.

    2026-09-12 audit finding (M19): ``main_window.py`` registers 8 window-level
    ``QShortcut(...)`` objects (see ``_build_shortcuts()``) in addition to its
    ``QAction``\\ s. Both participate in the exact same Qt ambiguous-shortcut
    runtime dispatch (default ``Qt.WindowShortcut`` context, same window), so a
    collision check that only walks ``findChildren(QAction)`` has a coverage
    gap: a future ``QShortcut`` added with a key sequence already used by a
    live ``QAction`` (or vice versa) would go undetected.
    """
    from qtpy.QtWidgets import QAction, QShortcut

    attr_by_action = {
        val: attr for attr, val in vars(win).items() if isinstance(val, QAction)
    }
    seen: dict = {}
    collisions = []

    def _record(key: str, name) -> None:
        if key not in seen:
            seen[key] = name
            return
        collisions.append((key, seen[key], name))

    for action in win.findChildren(QAction):
        seq = action.shortcut()
        if seq.isEmpty():
            continue
        name = attr_by_action.get(action, action.text())
        _record(seq.toString(), name)

    for shortcut in win.findChildren(QShortcut):
        seq = shortcut.key()
        if seq.isEmpty():
            continue
        # W41a: attach_explainer() gives each widget its own F1 with Qt.WidgetShortcut context (active only while
        # that widget has focus), so those can never be ambiguous with a window-level shortcut or each other.
        if shortcut.context() == Qt.WidgetShortcut:
            continue
        _record(seq.toString(), f"QShortcut({seq.toString()!r})")

    return collisions


class TestNoAmbiguousShortcuts:
    """2026-07-12 audit finding: THREE pairs of QActions on the same window
    shared an identical shortcut -- "Add samples from database" vs "Open
    compressed database" (Ctrl+Shift+O), "Open project" vs the "Samples
    panel" dock-visibility toggle (Ctrl+Shift+P), and View > &Analyze vs
    Analysis > "Go to &Analyze view" (Ctrl+Shift+A). All three pairs share
    this window as their shortcut context, so Qt could not reliably dispatch
    any of those key combos to either intended action.

    The View/Analysis &Analyze pair was INITIALLY assumed harmless in this
    test's first version, on the theory that both wire to the identical
    lambda -- but Qt's ambiguous-shortcut dispatch has no notion of "same
    slot, so it's fine": it blocks BOTH actions from firing regardless of
    what they're connected to. Fixed by leaving the shortcut on only ONE
    action per duplicate pair (the other stays reachable via its menu, just
    without a key binding) -- so this test now asserts NO two live QActions
    share a shortcut, full stop, with no allowlist for "intentional" pairs.

    2026-09-12 audit finding (M19): this originally only walked
    ``findChildren(QAction)``, missing the 8 plain ``QShortcut(...)``
    objects ``_build_shortcuts()`` registers directly on the window, which
    are just as capable of colliding with a QAction's shortcut (or with each
    other) under Qt's ambiguous-shortcut dispatch. Extended to also collect
    ``findChildren(QShortcut)`` into the same collision check via the shared
    ``_shortcut_collisions()`` helper above.
    """

    def test_no_two_distinct_actions_share_a_shortcut(self):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            collisions = _shortcut_collisions(win)
            if collisions:
                key, prev_name, cur_name = collisions[0]
                pytest.fail(
                    f"Ambiguous shortcut {key!r} shared by {prev_name!r} and {cur_name!r}"
                )
        finally:
            win.close()
            win.deleteLater()

    def test_qshortcut_vs_qaction_collision_is_detected(self):
        """Proves the M19 coverage gap is actually closed: a bare QShortcut
        parented on the window (exactly how ``_build_shortcuts()`` wires up
        its 8 shortcuts) that happens to reuse a live QAction's key sequence
        must be flagged as a collision, not silently missed because
        ``findChildren(QAction)`` alone can never see a QShortcut.
        """
        from qtpy.QtGui import QKeySequence
        from qtpy.QtWidgets import QAction, QShortcut

        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            actions_with_shortcuts = [
                a for a in win.findChildren(QAction) if not a.shortcut().isEmpty()
            ]
            assert actions_with_shortcuts, "expected at least one QAction with a real shortcut"
            colliding_seq = actions_with_shortcuts[0].shortcut()

            # Deliberately duplicate that key sequence on a plain QShortcut,
            # parented on the window the same way _build_shortcuts() does.
            dupe = QShortcut(QKeySequence(colliding_seq), win)
            dupe.activated.connect(lambda: None)

            collisions = _shortcut_collisions(win)
            assert collisions, (
                "a QShortcut reusing a live QAction's key sequence must be "
                "reported as an ambiguous-shortcut collision"
            )
        finally:
            win.close()
            win.deleteLater()


class TestMergeDialogNoDatabaseGuard:
    """2026-07-12 audit finding: unlike every sibling data-dependent action
    (open_additional_db, save_merged_db, reclassify_subtree_dialog,
    extract_reads -- all show a "No database open" message and return),
    _open_merge_dialog() had no `self._db is None` guard at all. Clicking
    "Merge samples & Rerun RELIC-LCA" with no database loaded didn't crash
    (MergeSamplesDialog._populate_samples() already no-ops on a None db) but
    silently opened an empty, non-functional dialog instead of guiding the
    user like its siblings do.
    """

    def test_no_database_shows_message_and_never_constructs_the_dialog(self, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            assert win._db is None
            shown = {}
            monkeypatch.setattr(
                "fillet.gui.main_window.QMessageBox.information",
                lambda *a, **k: shown.setdefault("called", True),
            )
            from unittest.mock import MagicMock
            import fillet.gui.merge_dialog as merge_dialog_mod
            spy = MagicMock()
            monkeypatch.setattr(merge_dialog_mod, "MergeSamplesDialog", spy)

            win._open_merge_dialog()

            assert shown.get("called") is True
            spy.assert_not_called()
        finally:
            win.close()
            win.deleteLater()


class TestSaveMergedDbNeverOverwritesASource:
    """Saving the combined view over one of the databases it was built from
    used to delete that source before reading it (data loss, reported as a
    success). It must show an error and leave the source intact."""

    def test_saving_over_a_source_shows_an_error_and_keeps_the_source(self, tmp_path, monkeypatch):
        from unittest.mock import MagicMock

        from fillet.gui.main_window import FilletMainWindow
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite

        tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
        paths = []
        for sid in ("S_A", "S_B"):
            a = ReadAssignment(
                read_id="r1", sample_id=sid, assigned_taxid="1", assigned_name="root",
                assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
                best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
            )
            p = tmp_path / f"{sid}.fillet"
            write_viewer_sqlite(p, tax, [a], [])
            paths.append(str(p))
        before = Path(paths[0]).read_bytes()

        win = FilletMainWindow()
        try:
            win._db = MagicMock()
            win._merged_sources = list(paths)
            monkeypatch.setattr(
                "fillet.gui.main_window.QFileDialog.getSaveFileName",
                lambda *a, **k: (paths[0], ""),
            )
            errors, infos = [], []
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.critical", lambda *a, **k: errors.append(a))
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **k: infos.append(a))

            win.save_merged_db()

            assert errors and "same file" in errors[0][-1]
            assert not infos
            assert Path(paths[0]).read_bytes() == before
        finally:
            win._db = None
            win.close()
            win.deleteLater()


class TestReclassifySubtreeDialogDisabled:
    """2026-07-10 audit finding (project_experimental_or_dormant_features.md
    item 4): ReclassifySubtreeDialog has never worked -- it never uses the
    taxids/subtree it's given, and builds a `fillet classify` command missing
    that subcommand's own required --input/taxonomy arguments. Properly fixing
    it needs read-extraction logic that doesn't exist anywhere in the dialog --
    a real feature build, not a patch. Disabled with a clear "not yet
    implemented" message (2026-07-15) rather than left silently broken and
    reachable from the tree's right-click context menu."""

    def test_shows_not_implemented_message_and_never_constructs_the_dialog(self, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            shown = {}
            monkeypatch.setattr(
                "fillet.gui.main_window.QMessageBox.information",
                lambda *a, **k: shown.setdefault("args", a),
            )
            from unittest.mock import MagicMock
            import fillet.gui.run_dialog as run_dialog_mod
            spy = MagicMock()
            monkeypatch.setattr(run_dialog_mod, "ReclassifySubtreeDialog", spy)

            win.reclassify_subtree_dialog(["9", "10"], "Bison bison")

            assert "args" in shown
            assert "not yet implemented" in shown["args"][-1].lower()
            spy.assert_not_called()
        finally:
            win.close()
            win.deleteLater()

    def test_shows_message_even_with_no_database_loaded(self, monkeypatch):
        """The dialog was never usable regardless of db state -- confirm the
        message fires unconditionally rather than only after some earlier
        `self._db is None` guard some other refactor might reintroduce."""
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            assert win._db is None
            shown = {}
            monkeypatch.setattr(
                "fillet.gui.main_window.QMessageBox.information",
                lambda *a, **k: shown.setdefault("called", True),
            )
            win.reclassify_subtree_dialog(["9"], "Bison bison")
            assert shown.get("called") is True
        finally:
            win.close()
            win.deleteLater()


class TestSampleFilterEmptySelectionNotCoercedToNone:
    """2026-07 audit finding: 'select zero samples' was indistinguishable
    from 'select all' -- the 6 inspector-panel load handlers coerced
    `selected_samples() or None`, collapsing an explicit empty selection
    into "no filter active" before it ever reached damage_panel.py/
    coverage_panel.py/alignment_panel.py (whose own workers already do the
    `is not None` check correctly, so passing the tainted value straight
    through was the actual bug). Static source check -- constructing a real
    FilletMainWindow with a loaded .fillet DB + an inspector selection just
    to exercise 6 near-identical one-line call sites is disproportionate to
    what's a mechanical 'was the or-None coercion actually removed' check."""

    def test_no_inspector_load_handler_still_coerces_empty_selection_to_none(self):
        import ast
        import inspect
        import fillet.gui.main_window as main_window_mod

        source = inspect.getsource(main_window_mod)
        assert "selected_samples() or None" not in source, (
            "an inspector-panel call site still coerces [] to None -- "
            "'select zero samples' will be indistinguishable from 'select all' again"
        )

        tree = ast.parse(source)
        target_methods = {
            "_on_inspector_load", "_load_overlay_panels", "_on_overlay_visibility_changed",
            "_on_inspector_load_aln", "_on_inspector_load_cov", "_on_inspector_load_dmg",
        }
        found_methods = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.FunctionDef) and node.name in target_methods:
                found_methods.add(node.name)
                calls_selected_samples = any(
                    isinstance(n, ast.Call)
                    and isinstance(n.func, ast.Attribute)
                    and n.func.attr == "selected_samples"
                    for n in ast.walk(node)
                )
                assert calls_selected_samples, (
                    f"{node.name} no longer calls selected_samples() at all"
                )
        assert found_methods == target_methods, (
            f"expected to find all 6 inspector-load methods, found {found_methods}"
        )


class TestSelectedSamplesNoneWhenNoSamplesKnownAtAll:
    """2026-07 adversarial-verification finding: the just-fixed invariant
    ("selected_samples() only returns [] via explicit user action") was
    actually FALSE -- a checkbox tree with zero rows (a legacy .fillet file
    predating the "samples" meta key, or a genuinely empty/all-unclassified
    run) also returns [] structurally, with no user action at all. Since []
    now means "show nothing" everywhere downstream, this inverted intent for
    that edge case: a DB with no known sample list but real underlying data
    would render every inspector panel as empty. Fixed by returning None
    (the "no filter" value) specifically when the checkbox tree itself has
    zero rows, distinct from real rows that are all unchecked."""

    def test_returns_none_when_no_samples_set_at_all(self):
        panel = SampleFilterPanel()
        assert panel.selected_samples() is None

    def test_returns_full_list_when_samples_set_and_all_checked_by_default(self):
        panel = SampleFilterPanel()
        panel.set_samples(["S1", "S2"], {})
        assert panel.selected_samples() == ["S1", "S2"]

    def test_returns_empty_list_when_real_rows_are_all_explicitly_unchecked(self):
        from qtpy.QtCore import Qt
        panel = SampleFilterPanel()
        panel.set_samples(["S1", "S2"], {})
        for i in range(panel._tree.topLevelItemCount()):
            panel._tree.topLevelItem(i).setCheckState(0, Qt.Unchecked)
        assert panel.selected_samples() == []


class TestLoadDeconvolutionNoneVsEmptySelection:
    """2026-07 adversarial-verification finding: _load_deconvolution was a
    7th selected_samples() consumer missed by the original None-vs-[] fix --
    its bare `if sample_ids:` truthy check collapsed None (no filter) and []
    (explicit zero-sample selection) into the same "query all samples"
    branch, same bug class already fixed at every other call site in this
    file."""

    def _panel_with_deconvolution_table(self, tmp_path):
        import sqlite3
        db_path = tmp_path / "v.sqlite"
        con = sqlite3.connect(str(db_path))
        con.execute(
            "CREATE TABLE deconvolution(clade_taxid TEXT, sample_id TEXT, species_name TEXT, "
            "proportion_mean REAL, proportion_ci_low REAL, proportion_ci_high REAL, bayes_factor REAL)"
        )
        con.executemany(
            "INSERT INTO deconvolution VALUES(?,?,?,?,?,?,?)",
            [
                ("9606", "S1", "Species A", 0.8, 0.7, 0.9, 5.0),
                ("9606", "S2", "Species B", 0.6, 0.5, 0.7, 3.0),
            ],
        )
        con.commit()
        con.close()

        from unittest.mock import MagicMock
        win = MagicMock()
        win._db = MagicMock()
        win._db.con = sqlite3.connect(str(db_path))
        return win

    def _call(self, win, taxid, sample_ids):
        import fillet.gui.main_window as main_window_mod
        return main_window_mod.FilletMainWindow._load_deconvolution(win, taxid, sample_ids)

    def test_none_queries_all_samples(self, tmp_path):
        win = self._panel_with_deconvolution_table(tmp_path)
        rows = self._call(win, "9606", None)
        assert rows is not None
        assert len(rows) == 2

    def test_empty_list_returns_none_without_querying_all(self, tmp_path):
        # The bug: an explicit zero-sample selection must NOT fall back to
        # showing every sample's deconvolution proportions.
        win = self._panel_with_deconvolution_table(tmp_path)
        rows = self._call(win, "9606", [])
        assert rows is None

    def test_populated_list_filters_to_those_samples(self, tmp_path):
        win = self._panel_with_deconvolution_table(tmp_path)
        rows = self._call(win, "9606", ["S1"])
        assert rows is not None
        assert len(rows) == 1
        assert rows[0]["name"] == "Species A"


class TestRefreshInspectorPanelsOnFilterChange:
    """2026-07 audit finding: damage_panel.py/coverage_panel.py/
    alignment_panel.py never refreshed when the Samples-tab filter changed --
    once loaded for a taxon, all 3 kept showing data computed under a STALE
    sample selection until the user re-clicked the taxon. Bound-method tests
    against a MagicMock 'self' (constructing a real FilletMainWindow with a
    loaded .fillet DB + an open inspector dock just to exercise this one
    method's branching is disproportionate to what's a handful of
    conditional attribute-based dispatch checks)."""

    def _make_self(self, *, dock_visible=True, db=object(), multi=(),
                   overlay_groups=None, taxids=None, name="Taxon X", node_metrics=None):
        from unittest.mock import MagicMock
        m = MagicMock()
        m._inspect_dock.isVisible.return_value = dock_visible
        m._db = db
        m._tree_widget._multi_selected_taxids = multi
        m._overlay_groups = overlay_groups if overlay_groups is not None else []
        m._get_inspector_taxids.return_value = (taxids if taxids is not None else ["9606"], name)
        m._sample_filter.selected_samples.return_value = ["S1"]
        m._last_selected_node = {"metrics": node_metrics} if node_metrics is not None else None
        return m

    def _call(self, m):
        import fillet.gui.main_window as main_window_mod
        main_window_mod.FilletMainWindow._refresh_inspector_panels_if_visible(m)

    def test_dock_not_visible_does_nothing(self):
        m = self._make_self(dock_visible=False)
        self._call(m)
        m._aln_panel.load_reads.assert_not_called()
        m._cov_panel.load_coverage.assert_not_called()
        m._dmg_panel.load_damage.assert_not_called()

    def test_no_db_loaded_does_nothing(self):
        m = self._make_self(db=None)
        self._call(m)
        m._aln_panel.load_reads.assert_not_called()
        m._cov_panel.load_coverage.assert_not_called()
        m._dmg_panel.load_damage.assert_not_called()

    def test_no_taxon_currently_inspected_does_nothing(self):
        m = self._make_self(taxids=[])
        self._call(m)
        m._aln_panel.load_reads.assert_not_called()

    def test_reloads_all_3_panels_with_the_current_selection(self):
        m = self._make_self(taxids=["9606"], name="Homo sapiens", node_metrics={"stack_concentration": 0.5})
        self._call(m)
        m._aln_panel.load_reads.assert_called_once_with(["9606"], "Homo sapiens", m._db, ["S1"])
        m._cov_panel.load_coverage.assert_called_once_with(
            ["9606"], "Homo sapiens", m._db, ["S1"], {"stack_concentration": 0.5}
        )
        m._dmg_panel.load_damage.assert_called_once_with(["9606"], "Homo sapiens", m._db, ["S1"])

    def test_reloads_with_an_explicitly_empty_selection_not_none(self):
        # Must forward whatever selected_samples() returns verbatim -- this is
        # exactly the None-vs-[] distinction fixed elsewhere in this file;
        # a refresh path re-introducing "or None" here would silently undo it.
        m = self._make_self()
        m._sample_filter.selected_samples.return_value = []
        self._call(m)
        m._dmg_panel.load_damage.assert_called_once_with(["9606"], "Taxon X", m._db, [])

    def test_multi_selection_with_overlay_active_uses_overlay_reload_instead(self):
        m = self._make_self(multi=["1", "2", "3"], overlay_groups=[("a", None, ["1"])])
        self._call(m)
        m._load_overlay_panels.assert_called_once()
        m._dmg_panel.load_damage.assert_not_called()

    def test_multi_selection_without_overlay_falls_through_to_normal_reload(self):
        # >1 selected but no overlay groups configured yet -- same guard
        # _on_inspector_load() itself uses.
        m = self._make_self(multi=["1", "2", "3"], overlay_groups=[])
        self._call(m)
        m._load_overlay_panels.assert_not_called()
        m._dmg_panel.load_damage.assert_called_once()

    def test_does_not_touch_dock_visibility_or_size_unlike_on_inspector_load(self):
        m = self._make_self()
        self._call(m)
        m._inspect_dock.setVisible.assert_not_called()
        m.resizeDocks.assert_not_called()

    def test_refresh_views_calls_the_new_refresh_method(self):
        """_refresh_views() must actually call the new method, or the fix
        above is dead code no filter-change path ever reaches."""
        import inspect
        import fillet.gui.main_window as main_window_mod
        source = inspect.getsource(main_window_mod.FilletMainWindow._refresh_views)
        assert "_refresh_inspector_panels_if_visible()" in source


class TestColorLegendPanelTracksActiveMode:
    """2026-07-23 bug: switching the tree's "Color:" combo to "Simulation
    truth" left the Legend tab still showing the unrelated Tier 1-5
    authenticity key -- the legend never learned which colour mode was
    active, so it couldn't explain what the tree's colours meant."""

    def test_defaults_to_authenticity_tier_legend(self):
        panel = ColorLegendPanel()
        txt = panel._text.toPlainText()
        assert "Evidence-tier badges" in txt
        assert "Simulation truth" not in txt

    def test_switching_to_simulation_mode_swaps_the_legend_content(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        txt = panel._text.toPlainText()
        assert "Simulation truth" in txt
        assert "Exact species match" in txt  # TP_exact label
        assert "different phylum/kingdom" in txt  # FP_severe label
        assert "Evidence-tier badges" not in txt

    def test_switching_back_to_tier_restores_authenticity_legend(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        panel.set_color_mode("tier")
        txt = panel._text.toPlainText()
        assert "Evidence-tier badges" in txt
        assert "Simulation truth" not in txt

    def test_threshold_modes_get_their_own_legend(self):
        from fillet.gui import tree_graphics as tg
        tg.set_spoke_context(None)       # whole-read default bands (other tests may have registered a local-mode context)
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        txt = panel._text.toPlainText()
        assert "Strong damage: excess >= 5%" in txt
        assert "Damage not assessable" in txt         # grey row: the spoke's N/A is never painted as 'no damage'
        assert "Evidence-tier badges" not in txt

    def test_sample_mode_shows_no_redundant_second_section(self):
        panel = ColorLegendPanel()
        panel.update_legend({"S1": QColor("#3498e0")}, {})
        panel.set_color_mode("sample")
        txt = panel._text.toPlainText()
        assert "Evidence-tier badges" not in txt
        assert "Simulation truth" not in txt

    def test_same_mode_set_twice_is_a_cheap_noop(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        first_txt = panel._text.toPlainText()
        panel.set_color_mode("simulation")
        assert panel._text.toPlainText() == first_txt


class TestColorLegendPanelSwatchesActuallyRender:
    """2026-07-23 follow-up bug (found via user report: "the Legend...
    doesn't show any colours"): every swatch above was built as
    `<span style="display:inline-block; width:...; height:...;
    background:...">` inside a QTextEdit. Qt's rich-text HTML subset does
    NOT render `background` on a sized inline span -- confirmed by
    rendering the panel offscreen and pixel-sampling the grabbed image: the
    swatch colour never appeared anywhere in the output, only background
    and text colours did. The `toPlainText()`-based tests above only ever
    checked the LABELS updated per mode, which is why this shipped -- they
    can't detect a colour that silently failed to paint. `_swatch_td()` now
    uses `<td bgcolor="...">`, which Qt's engine does support; these tests
    verify swatch colours are genuinely present in the rendered pixels, not
    just present in the HTML source string.
    """

    def _rendered_colors(self, panel) -> set:
        # Size tall enough to fit the FULL document (not just a fixed guess)
        # so content growth (e.g. the "Node badges" section added later)
        # doesn't push earlier sections below the grabbed viewport and cause
        # a false "color never rendered" failure -- grab() only captures
        # what's currently visible, not the scrolled-off remainder.
        panel.resize(260, 420)
        panel.show()
        QApplication.processEvents()
        # (plus the node-size key that now sits below the text sections)
        doc_height = int(panel._text.document().size().height()) + 60 + panel._size_key.sizeHint().height() + 40
        panel.resize(300, max(420, doc_height))
        QApplication.processEvents()
        img = panel.grab().toImage()
        colors = {img.pixelColor(x, y).name() for y in range(img.height()) for x in range(img.width())}
        panel.hide()
        return colors

    def test_sample_swatch_color_is_actually_painted(self):
        panel = ColorLegendPanel()
        panel.update_legend({"S1": QColor("#3498e0")}, {"S1": "unset"})
        assert "#3498e0" in self._rendered_colors(panel)

    def test_tier_mode_swatch_colors_are_actually_painted(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("tier")
        # Tier mode: a node-colour swatch (the tier symbol's colour) + the painted symbol per tier row.
        colors = self._rendered_colors(panel)
        assert "#f5c400" in colors or "#56b4e9" in colors

    def test_simulation_mode_swatch_colors_are_actually_painted(self):
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        colors = self._rendered_colors(panel)
        for cat in ("TP_exact", "FP_severe"):
            qc = _SIM_CATEGORY_COLORS[cat]
            name = qc.name() if hasattr(qc, "name") else qc
            assert name in colors, f"{cat} swatch colour {name} never rendered"

    def test_threshold_mode_swatch_colors_are_actually_painted(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        colors = self._rendered_colors(panel)
        for color, _label in ColorLegendPanel._THRESHOLD_LEGENDS["damage"]:
            assert color in colors, f"damage swatch colour {color} never rendered"

    def test_no_broken_inline_block_swatch_markup_remains(self):
        # Belt-and-suspenders: the broken pattern must not silently creep
        # back in for a future mode/section.
        panel = ColorLegendPanel()
        for mode in ("tier", "simulation", "damage", "posterior", "blank", "support", "sample"):
            panel.set_color_mode(mode)
            html = panel._text.toHtml()
            assert "display:inline-block" not in html, f"mode={mode} regressed to unsupported swatch markup"


class TestColorLegendPanelBorderSwatchTracksLiveTheme:
    """Audit finding: the "simulation" mode's "Not a simulated taxon" row and
    every _THRESHOLD_LEGENDS mode's "No reads" row hardcoded the swatch colour
    as the literal "#2c3a4a" instead of reading the live C_BORDER singleton --
    the same value _metric_color() actually paints those nodes with on the
    tree. C_BORDER is mutated in place by apply_theme() (theme switch) and by
    the Colours dialog (custom border colour), so under any non-default theme
    the tree correctly recoloured itself while this one legend swatch stayed
    frozen on the Dark Navy default, silently going stale."""

    @pytest.fixture(autouse=True)
    def _restore_theme(self):
        from fillet.gui.main_window import apply_theme
        apply_theme("Dark Navy")
        yield
        apply_theme("Dark Navy")

    def test_simulation_not_simulated_swatch_tracks_theme_change(self):
        from fillet.gui.main_window import apply_theme, C_BORDER
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        # W190: the simulation swatches are circle images (like the tree nodes), named after their colour
        assert f"swatch:circle/{C_BORDER.name()}" in panel._img_names

        apply_theme("Dark Graphite")  # C_BORDER -> "#4a4a4a", distinct from Dark Navy's "#2c3a4a"
        panel.set_color_mode("tier")     # force a re-render (set_color_mode no-ops on same mode)
        panel.set_color_mode("simulation")
        assert f"swatch:circle/{C_BORDER.name()}" in panel._img_names
        assert "swatch:circle/#2c3a4a" not in panel._img_names

    def test_threshold_no_reads_swatch_tracks_theme_change(self):
        from fillet.gui.main_window import apply_theme, C_BORDER
        panel = ColorLegendPanel()
        apply_theme("Dark Graphite")
        panel.set_color_mode("damage")
        html = panel._text.toHtml()
        assert f"swatch:circle/{C_BORDER.name()}" in panel._img_names      # circle swatch, live border colour
        assert "swatch:circle/#2c3a4a" not in panel._img_names


class TestColorLegendPanelNodeBadgesSection:
    """The Legend's "Node badges" section paints the REAL glyphs (badges.badge_image, the very painter the tree strip
    uses), grouped by family, with per-file counts; with no file loaded every entry is listed, with a file only the
    entries that are present (a "Show all entries" toggle lists the rest)."""

    @staticmethod
    def _img_names(panel):
        """The glyph (badge) image resources; the circular colour swatches are listed separately."""
        return {n for n in getattr(panel, "_img_names", []) if n.startswith("badge:")}

    def test_node_badges_section_present_regardless_of_mode(self):
        panel = ColorLegendPanel()
        for mode in ("tier", "simulation", "damage", "sample"):
            panel.set_color_mode(mode)
            txt = panel._text.toPlainText()
            assert "Node badges" in txt, f"missing in mode={mode}"
            for title in ("Your review", "Ecological context", "Read caveats"):
                assert title in txt, (mode, title)
            assert "Fossil" in txt and "regional species list" in txt and "Deconvolved" in txt
            assert "conflicted" in txt and "Contaminant" in txt

    def test_every_legend_glyph_is_the_tree_painter_image(self):
        """legend == tree: each <img> resource registered on the document equals badges.badge_image(...)."""
        from qtpy.QtCore import QUrl
        from qtpy.QtGui import QTextDocument
        from fillet import badges as bd
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")          # non-tier mode: the tier family is listed under Node badges too
        doc = panel._text.document()
        names = self._img_names(panel)
        expected = {f"badge:{fam}/{st}" for fam in bd.FAMILIES for st, _lab in bd.LEGEND[fam][2]}
        assert names == expected
        for fam in bd.FAMILIES:
            for st, _lab in bd.LEGEND[fam][2]:
                img = doc.resource(QTextDocument.ImageResource, QUrl(f"badge:{fam}/{st}"))
                assert img is not None and not img.isNull() if hasattr(img, "isNull") else img
                assert img == bd.badge_image(fam, st, 14, 2.0), (fam, st)

    def test_html_references_images_not_swatch_cells_for_badges(self):
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        html = panel._text.toHtml()
        assert 'src="badge:review/rejected"' in html
        assert 'src="badge:context/flagged"' in html

    def test_with_a_file_only_present_entries_are_listed(self):
        from fillet import badges as bd
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        panel.set_badge_counts({("tier", 3): 5, ("review", "rejected"): 2, ("context", "regional"): 7,
                                ("caveat", "both"): 1})
        txt = panel._text.toPlainText()
        assert "Rejected" in txt and "On the regional species list" in txt and "Conflicted and deconvolved" in txt
        assert "Fossil / palaeo" not in txt and "Flagged: ecologically" not in txt and "Contaminant" not in txt
        assert "Deconvolved node" not in txt
        assert self._img_names(panel) == {"badge:tier/3", "badge:review/rejected", "badge:context/regional",
                                          "badge:caveat/both"}
        assert "not in this file" in txt            # the pointer to the toggle

    def test_show_all_lists_the_rest_dimmed_and_persists(self):
        from qtpy.QtCore import QSettings
        import tempfile, os
        panel = ColorLegendPanel()
        with tempfile.TemporaryDirectory() as d:
            s = QSettings(os.path.join(d, "t.ini"), QSettings.IniFormat)
            panel.set_settings(s)
            panel.set_color_mode("damage")
            panel.set_badge_counts({("review", "rejected"): 2})
            assert "Fossil / palaeo" not in panel._text.toPlainText()
            panel.set_show_all_entries(True)
            txt = panel._text.toPlainText()
            assert "Fossil / palaeo" in txt and "Deconvolved node" in txt
            s.sync()
            assert s.value("legend/showAllEntries", False, type=bool) is True
            panel2 = ColorLegendPanel()
            panel2.set_settings(s)
            assert panel2.show_all_entries() is True

    def test_tier_mode_key_has_node_colour_swatch_and_symbol_per_present_tier(self):
        from fillet import tier_symbols as ts
        panel = ColorLegendPanel()
        panel.set_color_mode("tier")
        panel.set_badge_counts({("tier", 1): 4, ("tier", 3): 9})
        html = panel._text.toHtml()
        assert f"swatch:circle/{ts.fill_colour(1)}" in panel._img_names      # circle in the tier fill colour
        assert 'src="badge:tier/1"' in html and 'src="badge:tier/3"' in html
        assert 'src="badge:tier/2"' not in html       # not in this file
        txt = panel._text.toPlainText()
        assert "Evidence-tier badges" in txt and "Evidence tier 1" in txt and "Evidence tier 3" in txt

    def test_badge_colours_actually_render(self):
        from fillet import badges as bd
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        panel.resize(300, 420)
        panel.show()
        QApplication.processEvents()
        doc_height = int(panel._text.document().size().height()) + 90
        panel.resize(380, max(420, doc_height))
        panel._text.verticalScrollBar().setValue(0)
        QApplication.processEvents()
        img = panel.grab().toImage()
        colors = {img.pixelColor(x, y).name().lower() for y in range(img.height()) for x in range(img.width())}
        panel.hide()
        # painted glyphs are anti-aliased: look for a pixel close to each family colour rather than an exact hit
        def near(hexv):
            from qtpy.QtGui import QColor as _C
            c = _C(hexv)
            return any(abs(_C(n).red() - c.red()) < 24 and abs(_C(n).green() - c.green()) < 24
                       and abs(_C(n).blue() - c.blue()) < 24 for n in colors)
        for hexv in (bd.CONTEXT_COLORS["regional"], bd.CAVEAT_COLORS["conflicted"], bd.REVIEW_COLORS["contaminant"],
                     bd.REVIEW_COLORS["rejected"]):
            assert near(hexv), f"{hexv} never rendered"


class TestLogDbOpenedMetadataFields:
    """2026-07-23 bug (user report: "it says Built by: Fillet ? and the
    created: ?"): log_db_opened() read meta.get("fillet_version") and
    meta.get("created") -- keys the writer never populates. The real values
    live at meta["created_at"] (a plain timestamp string) and inside
    meta["versions_json"] (a JSON blob keyed by tool name, parsed to pull
    out versions_json["fillet"]["version"]). Confirmed on a real production
    file (garg_varlen.fillet): both real values were present under the
    correct keys the whole time, just never read by this method.
    """

    def _meta(self, **overrides):
        base = {"nodes_dmp_date": "2025-08-15"}
        base.update(overrides)
        return base

    def _fake_db_path(self, tmp_path):
        p = tmp_path / "x.fillet"
        p.write_bytes(b"0" * 1024)
        return str(p)

    def test_fillet_version_parsed_from_versions_json(self, tmp_path):
        win = _TerminalLogWindow()
        meta = self._meta(versions_json='{"fillet": {"version": "0.9.0"}}')
        win.log_db_opened(self._fake_db_path(tmp_path), meta, ["S1"], 100, 5, 0)
        txt = win._text.toPlainText()
        assert "Fillet 0.9.0" in txt
        assert "Fillet ?" not in txt

    def test_created_at_used_for_created_field(self, tmp_path):
        win = _TerminalLogWindow()
        meta = self._meta(created_at="2026-07-22 07:26:10")
        win.log_db_opened(self._fake_db_path(tmp_path), meta, ["S1"], 100, 5, 0)
        txt = win._text.toPlainText()
        assert "2026-07-22 07:26:10" in txt

    def test_missing_metadata_falls_back_to_placeholder_not_a_crash(self, tmp_path):
        win = _TerminalLogWindow()
        win.log_db_opened(self._fake_db_path(tmp_path), self._meta(), ["S1"], 100, 5, 0)
        txt = win._text.toPlainText()
        assert "Fillet ?" in txt
        assert "?" in txt  # created field

    def test_malformed_versions_json_falls_back_gracefully(self, tmp_path):
        win = _TerminalLogWindow()
        meta = self._meta(versions_json="not valid json")
        win.log_db_opened(self._fake_db_path(tmp_path), meta, ["S1"], 100, 5, 0)  # must not raise
        assert "Fillet ?" in win._text.toPlainText()

    def test_versions_json_missing_fillet_key_falls_back_gracefully(self, tmp_path):
        win = _TerminalLogWindow()
        meta = self._meta(versions_json='{"python": {"version": "3.12.9"}}')
        win.log_db_opened(self._fake_db_path(tmp_path), meta, ["S1"], 100, 5, 0)
        assert "Fillet ?" in win._text.toPlainText()


class TestInfoHtmlExtraHtmlEscaping:
    """2026-07-24 bug (user report: startup log showed a literal
    "<span style='color:#c8a010;'>...</span>" instead of colored text):
    show_startup_banner() pre-wrapped the crash-count note in a raw <span>
    and concatenated it into the plain-text argument _info_html() then
    HTML-escaped in full, turning the caller's own tags into literal
    "&lt;span...&gt;". _info_html() now takes an extra_html param appended
    AFTER escaping the base text, so callers can pass pre-built HTML
    fragments without them being escaped."""

    def test_extra_html_is_not_escaped(self):
        win = _TerminalLogWindow()
        html = win._info_html("GUI ready", extra_html='<span style="color:#c8a010;">note</span>')
        assert "&lt;span" not in html
        assert '<span style="color:#c8a010;">note</span>' in html

    def test_base_text_is_still_escaped(self):
        win = _TerminalLogWindow()
        html = win._info_html("<script>alert(1)</script>")
        assert "&lt;script&gt;" in html
        assert "<script>" not in html

    def test_no_extra_html_defaults_to_empty(self):
        win = _TerminalLogWindow()
        html = win._info_html("GUI ready")
        assert html.endswith("GUI ready</span>")

    def test_startup_banner_crash_note_renders_as_real_span_not_literal_text(self, tmp_path, monkeypatch):
        crash_dir = tmp_path / ".fillet" / "crashes"
        crash_dir.mkdir(parents=True)
        (crash_dir / "crash_1.txt").write_text("x")
        (crash_dir / "crash_2.txt").write_text("x")
        monkeypatch.setattr(Path, "home", lambda: tmp_path)
        win = _TerminalLogWindow()
        win.show_startup_banner("0.9.0", str(tmp_path / "log.txt"))
        html = win._text.toHtml()
        assert "&lt;span" not in html
        assert "2 crash report(s)" in win._text.toPlainText()


class TestSwitchViewResyncsAnalyzeTabSelection:
    """2026-07-23 bug: the Analyze tab's taxa checklist only ever synced from
    the tree's selection on the FIRST ("dirty") visit after a data load --
    switching away and back showed a stale or empty checklist even with
    several taxa actively selected in the tree. _switch_view() must re-sync
    every time the Analyze view is entered, not just when freshly loaded."""

    def _make_self(self, *, tree_data=object(), selected_taxids=None, dirty_views=None):
        from unittest.mock import MagicMock
        m = MagicMock()
        m._tree_data = tree_data
        m._tree_widget.get_selected_taxids.return_value = (
            selected_taxids if selected_taxids is not None else []
        )
        m._dirty_views = dirty_views if dirty_views is not None else set()
        m._stack.currentIndex.return_value = 6
        m._view_mode_combo.findData.return_value = -1
        return m

    def _call(self, m, mode="analyze"):
        import fillet.gui.main_window as main_window_mod
        main_window_mod.FilletMainWindow._switch_view(m, mode)

    def test_entering_analyze_view_seeds_selection_from_tree(self):
        m = self._make_self(selected_taxids=["9606", "10090"])
        self._call(m)
        m._analysis_panel.set_selection.assert_called_once_with(["9606", "10090"])

    def test_re_entering_analyze_view_resyncs_even_when_not_dirty(self):
        # Not in _dirty_views -- a prior visit already loaded it via
        # _load_view(), but re-entering must still pick up the tree's LATEST
        # selection rather than leaving the checklist as it was.
        m = self._make_self(selected_taxids=["1"], dirty_views=set())
        self._call(m)
        m._analysis_panel.set_selection.assert_called_once_with(["1"])

    def test_no_data_loaded_does_not_call_set_selection(self):
        m = self._make_self(tree_data=None)
        self._call(m)
        m._analysis_panel.set_selection.assert_not_called()

    def test_switching_to_a_different_view_does_not_touch_analyze_selection(self):
        m = self._make_self(selected_taxids=["1"])
        self._call(m, mode="tree")
        m._analysis_panel.set_selection.assert_not_called()


class TestKronaViewDetachedFromGui:
    """2026-10-21, Tyler: "let's detach krona for now... remove from the GUI
    for now until we have capacity/interest later to get streamlined" --
    v1 scope reduction, not a bug fix. KronaPanel/_krona_panel/_switch_view's
    own "krona" handling are all left fully intact (per Tyler's "leave the
    code in place for future updates") -- only the 2 user-facing entry
    points (View menu action, View-mode toolbar combo) were removed, so a
    user has no way to reach it. See
    project_gui_features_detached_for_v1.md for the running list of
    similarly-detached features."""

    def test_krona_not_in_view_mode_combo(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            labels = [win._view_mode_combo.itemText(i) for i in range(win._view_mode_combo.count())]
            modes = [win._view_mode_combo.itemData(i) for i in range(win._view_mode_combo.count())]
            assert not any("Krona" in lbl for lbl in labels)
            assert "krona" not in modes
        finally:
            win.close()

    def test_krona_action_not_in_view_menu(self):
        from qtpy.QtWidgets import QMenu
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            view_menu = next(m for m in win.menuBar().findChildren(QMenu) if m.title() == "&View")
            assert win._act_krona not in view_menu.actions()
        finally:
            win.close()

    def test_krona_panel_and_switch_view_handling_still_intact(self):
        # The underlying implementation must survive untouched for a future
        # re-attach -- only the UI entry points were removed.
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            assert hasattr(win, "_krona_panel")
            from fillet.gui.krona_panel import KronaPanel
            assert isinstance(win._krona_panel, KronaPanel)
        finally:
            win.close()


def _write_dark_taxon_db(path, rows):
    import sqlite3
    con = sqlite3.connect(str(path))
    con.execute("CREATE TABLE dark_taxon(taxid TEXT PRIMARY KEY, reason TEXT NOT NULL, chunk_id TEXT)")
    con.executemany("INSERT INTO dark_taxon VALUES (?,?,?)", rows)
    con.commit()
    con.close()


class TestDarkTaxaLoadWorker:
    """2026-07-23 bug: DarkTaxidPanel.load_from_db() ran its SQLite query and
    ~100K QTableWidgetItem creations SYNCHRONOUSLY on the GUI thread, freezing
    the whole app for however long that took -- worse than the "looks broken,
    just slow" complaint for the other lazy-loaded tabs, since nothing else
    in the app could respond at all while it ran. _DarkTaxaLoadWorker moves
    the query onto a QThread with its OWN sqlite connection (sharing the main
    thread's connection object across threads is unsafe)."""

    def test_run_emits_rows_from_real_db(self, tmp_path):
        db_path = tmp_path / "v.sqlite"
        _write_dark_taxon_db(db_path, [("100", "no_reference", "chunk1"), ("200", "no_reference", "chunk2")])
        worker = _DarkTaxaLoadWorker(str(db_path))
        captured = {}
        worker.finished.connect(lambda rows, error: captured.update(rows=rows, error=error))
        worker.run()  # synchronous call in this thread, mirrors simulation_panel's _LoadWorker tests
        assert captured["error"] == ""
        assert len(captured["rows"]) == 2
        assert captured["rows"][0][0] == "100"

    def test_run_emits_error_on_invalid_db(self, tmp_path):
        bad_path = tmp_path / "not_a_db.fillet"
        bad_path.write_text("not a sqlite file")
        worker = _DarkTaxaLoadWorker(str(bad_path))
        captured = {}
        worker.finished.connect(lambda rows, error: captured.update(rows=rows, error=error))
        worker.run()
        assert captured["rows"] == []
        assert captured["error"] != ""


class TestDarkTaxidPanelAsyncLoad:
    def test_load_from_db_path_does_not_populate_synchronously(self, tmp_path):
        """The call must return immediately without having populated the table
        yet -- proving the query genuinely runs off the GUI thread instead of
        blocking on it like the old load_from_db(con) did."""
        db_path = tmp_path / "v.sqlite"
        _write_dark_taxon_db(db_path, [("100", "no_reference", "chunk1")])
        panel = DarkTaxidPanel()
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel.load_from_db_path(str(db_path))
        assert started == [1]
        assert panel._count_lbl.text() == "Loading…"
        assert panel._table.rowCount() == 0
        panel._worker.wait(2000)  # let the background thread finish before the test ends
        QApplication.processEvents()

    def test_on_loaded_populates_table_and_emits_finished(self):
        panel = DarkTaxidPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([("100", "no_reference", "chunk1"), ("200", "no_reference", "chunk2")], "")
        assert finished == [1]
        assert panel._table.rowCount() == 2
        assert panel._count_lbl.text() == "2 dark taxa"

    def test_on_loaded_shows_error_and_still_emits_finished(self):
        panel = DarkTaxidPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([], "disk read error")
        assert finished == [1]
        assert "disk read error" in panel._count_lbl.text()


class TestDarkTaxaMovedFromDockToViewStack:
    """2026-07-24 (item 14, Tyler: "the 'dark taxa' tab is not that important
    of a tab to have so front and centre on the left panel... it could just
    be a separate list table like data or others"): Dark Taxa used to be a
    permanent QDockWidget tabbed alongside Bookmarks/Selection at the left
    edge. Moved into the same _switch_view stack as List/Tree/Krona/Batch/
    Data/Analyze instead -- no more standing dock, reachable via the View
    menu / view-mode combo like every other view."""

    def test_no_dark_taxid_dock_exists(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            assert not hasattr(win, "_dark_taxid_dock")
            assert not hasattr(win, "_act_dark_taxid_dock")
        finally:
            win.close()

    def test_dark_taxid_panel_is_a_stack_page(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            assert win._stack.widget(7) is win._dark_taxid_panel
        finally:
            win.close()

    def test_switch_view_dark_taxa_selects_its_stack_page_and_menu_action(self):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._switch_view("dark_taxa")
            assert win._stack.currentIndex() == 7
            assert win._act_dark_taxa_view.isChecked() is True
            assert win._act_tree.isChecked() is False
        finally:
            win.close()

    def test_switch_view_calls_load_view_when_dark_taxa_is_dirty(self, monkeypatch):
        # _dirty_views only gets populated at DB-open time (empty on a fresh
        # window) -- set it directly to test _switch_view's lazy-load
        # dispatch for "dark_taxa" without needing a full DB-open round trip.
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._dirty_views = {"dark_taxa"}
            calls = []
            monkeypatch.setattr(win, "_load_view", lambda mode: calls.append(mode))
            win._switch_view("dark_taxa")
            assert calls == ["dark_taxa"]
        finally:
            win.close()

    def test_load_view_dark_taxa_calls_load_from_db_path(self, monkeypatch, tmp_path):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._tree_data = {"taxid": "1", "name": "root", "children": [], "metrics": {}, "flags": []}
            win._dirty_views = {"dark_taxa"}
            db_path = tmp_path / "v.fillet"
            db_path.touch()
            fake_db = SimpleNamespace(path=str(db_path))
            win._db = fake_db
            calls = []
            monkeypatch.setattr(win._dark_taxid_panel, "load_from_db_path", lambda p: calls.append(p))
            win._load_view("dark_taxa")
            assert calls == [str(db_path)]
        finally:
            win.close()


class TestDragDropAcceptsRealFileExtensions:
    """2026-10 audit finding: dragEnterEvent()/dropEvent() only recognised a
    bare ".sqlite" extension, rejecting the project's own real database
    extensions (.fillet/.fltcomp/.fltmerge/.viewer.sqlite -- see the
    QFileDialog filter strings used elsewhere in this same class), while the
    welcome page's own text explicitly says "Drop a .fillet file here"."""

    class _StubUrl:
        def __init__(self, path: str):
            self._path = path

        def toLocalFile(self) -> str:
            return self._path

    class _StubMimeData:
        def __init__(self, paths):
            self._urls = [TestDragDropAcceptsRealFileExtensions._StubUrl(p) for p in paths]

        def hasUrls(self) -> bool:
            return bool(self._urls)

        def urls(self):
            return self._urls

    class _StubDragEvent:
        def __init__(self, paths):
            self._mime = TestDragDropAcceptsRealFileExtensions._StubMimeData(paths)
            self.accepted = False

        def mimeData(self):
            return self._mime

        def acceptProposedAction(self):
            self.accepted = True

    def test_drag_enter_accepts_dot_fillet(self, tmp_path):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            f = tmp_path / "sample.fillet"
            f.write_bytes(b"x")
            event = self._StubDragEvent([str(f)])
            win.dragEnterEvent(event)
            assert event.accepted, ".fillet must be accepted by drag-enter"
        finally:
            win.close()

    def test_drag_enter_accepts_fltcomp_and_fltmerge(self, tmp_path):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            for ext in (".fltcomp", ".fltmerge"):
                f = tmp_path / f"sample{ext}"
                f.write_bytes(b"x")
                event = self._StubDragEvent([str(f)])
                win.dragEnterEvent(event)
                assert event.accepted, f"{ext} must be accepted by drag-enter"
        finally:
            win.close()

    def test_drop_opens_dot_fillet(self, tmp_path, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            f = tmp_path / "sample.fillet"
            f.write_bytes(b"x")
            opened = []
            monkeypatch.setattr(win, "open_db", lambda p: opened.append(p))
            event = self._StubDragEvent([str(f)])
            win.dropEvent(event)
            assert opened == [str(f)], "dropping a .fillet file must call open_db()"
        finally:
            win.close()


class TestSimulationExplorerGateAndOpen:
    """Item 7 Stage A wiring: the 'Simulation Explorer…' action must be
    enabled only for files with real --simulation ground-truth data, and
    opening it must create the window lazily (once) and cross-link taxon
    clicks back to the main tree."""

    def _make_self(self, *, db=None):
        from unittest.mock import MagicMock
        m = MagicMock()
        m._db = db
        return m

    def test_gate_disables_action_when_no_db(self):
        import fillet.gui.main_window as main_window_mod
        m = self._make_self(db=None)
        main_window_mod.FilletMainWindow._update_simulation_explorer_state(m)
        m._act_sim_explorer.setEnabled.assert_called_once_with(False)

    def test_gate_enables_action_when_db_has_simulation_data(self):
        import fillet.gui.main_window as main_window_mod
        from unittest.mock import MagicMock
        db = MagicMock()
        db.has_simulation_data.return_value = True
        m = self._make_self(db=db)
        main_window_mod.FilletMainWindow._update_simulation_explorer_state(m)
        m._act_sim_explorer.setEnabled.assert_called_once_with(True)

    def test_gate_disables_action_when_db_has_no_simulation_data(self):
        import fillet.gui.main_window as main_window_mod
        from unittest.mock import MagicMock
        db = MagicMock()
        db.has_simulation_data.return_value = False
        m = self._make_self(db=db)
        main_window_mod.FilletMainWindow._update_simulation_explorer_state(m)
        m._act_sim_explorer.setEnabled.assert_called_once_with(False)

    def test_open_does_nothing_without_simulation_data(self, monkeypatch):
        import fillet.gui.main_window as main_window_mod
        from unittest.mock import MagicMock
        fake_cls = MagicMock()
        monkeypatch.setattr("fillet.gui.simulation_explorer.SimulationExplorerWindow", fake_cls)
        m = self._make_self(db=None)
        main_window_mod.FilletMainWindow._open_simulation_explorer(m)
        fake_cls.assert_not_called()  # returns early, never even imports/constructs the window

    def test_open_creates_window_once_and_reuses_it(self, monkeypatch):
        import fillet.gui.main_window as main_window_mod
        from unittest.mock import MagicMock

        db = MagicMock()
        db.has_simulation_data.return_value = True
        m = MagicMock()
        m._db = db
        m._db_path = "/tmp/fake.fillet"
        m._sim_explorer_window = None  # not created yet -- getattr(self, "_sim_explorer_window", None) sees this

        created_windows = []

        class _FakeWindow:
            def __init__(self, parent=None):
                self.taxon_selected = MagicMock()
                self.set_db = MagicMock()
                self.set_user_t6 = MagicMock()
                self.show = MagicMock()
                self.raise_ = MagicMock()
                self.activateWindow = MagicMock()
                created_windows.append(self)

        monkeypatch.setattr(
            "fillet.gui.simulation_explorer.SimulationExplorerWindow", _FakeWindow
        )

        main_window_mod.FilletMainWindow._open_simulation_explorer(m)
        assert len(created_windows) == 1
        created_windows[0].set_db.assert_called_once_with(db, "/tmp/fake.fillet")
        created_windows[0].show.assert_called_once()

        # Second open: must reuse the same window (now stored on m), not create another.
        main_window_mod.FilletMainWindow._open_simulation_explorer(m)
        assert len(created_windows) == 1
        assert created_windows[0].set_db.call_count == 2


class TestExportHtmlReportUsesCanonicalTierColors:
    """2026-10 audit finding: export_html_report()'s own hand-written 3-way
    ternary only distinguished tier 1 (green) and tier 2 (blue), lumping
    every other real tier (0/3/4/5) into the same gold used for tier 3 -- a
    Tier 0 ("Rejected") taxon rendered in the SAME colour as a genuinely
    confident Tier 3/4 one, instead of the canonical red tree_graphics.py's
    _AUTH_TIER_COLORS (and every other tier-colour consumer in the GUI)
    already uses for Tier 0."""

    def _make_tree(self):
        return {
            "name": "root", "rank": "no rank",
            "metrics": {"hard_reads": 1000},
            "children": [
                {"name": "RejectedTaxon", "rank": "species",
                 "metrics": {"hard_reads": 100, "authenticity_tier": 0,
                             "authenticity_badge": "✕"}},
                {"name": "ConfidentTaxon", "rank": "species",
                 "metrics": {"hard_reads": 200, "authenticity_tier": 1,
                             "authenticity_badge": "●"}},
            ],
        }

    def test_light_default_is_white_page_with_legible_tier_red(self, tmp_path, monkeypatch):
        # W28: the HTML report defaults to a white page; tier colours keep their hue but reach >= 4.5:1.
        import re
        import matplotlib.colors as mc
        from fillet.export_theme import contrast
        from fillet.gui.main_window import FilletMainWindow
        monkeypatch.delenv("FILLET_EXPORT_THEME", raising=False)
        monkeypatch.setattr("fillet.export_theme.get_export_theme", lambda settings=None: "light")
        win = FilletMainWindow()
        try:
            win._tree_data = self._make_tree()
            win._samples = ["S1"]
            win._merged_sources = [str(tmp_path / "sample.fillet")]
            out_path = tmp_path / "report.html"
            monkeypatch.setattr("fillet.gui.main_window.QFileDialog.getSaveFileName",
                                lambda *a, **kw: (str(out_path), ""))
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **kw: None)
            win.export_html_report()
            html = out_path.read_text(encoding="utf-8")
            assert "body{background:#ffffff;color:#111111" in html
            m = re.search(r'style="color:(#[0-9a-f]{6});"><svg[^>]*aria-label="tier 0 X"', html)   # painted X symbol
            assert m, "tier 0 cell must still carry a (legible-red) colour"
            assert contrast(mc.to_rgb(m.group(1)), (1, 1, 1)) >= 4.5
            r, g, b = mc.to_rgb(m.group(1))
            assert r > g and r > b            # still red, never gold
        finally:
            win.close()
            win.deleteLater()

    def test_tier_0_renders_canonical_red_not_gold(self, tmp_path, monkeypatch):
        # canonical (undarkened) palette is what the explicit dark export option writes (W28)
        import re
        monkeypatch.setenv("FILLET_EXPORT_THEME", "dark")
        from fillet.gui.main_window import FilletMainWindow
        from fillet.gui.tree_graphics import _AUTH_TIER_COLORS

        win = FilletMainWindow()
        try:
            win._tree_data = self._make_tree()
            win._samples = ["S1"]
            win._merged_sources = [str(tmp_path / "sample.fillet")]
            out_path = tmp_path / "report.html"
            monkeypatch.setattr(
                "fillet.gui.main_window.QFileDialog.getSaveFileName",
                lambda *a, **kw: (str(out_path), ""),
            )
            # export_html_report() ends with a real modal QMessageBox.information()
            # confirming the export -- must be mocked or it blocks waiting for a
            # click that will never come in a headless/offscreen test.
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **kw: None)
            win.export_html_report()

            html = out_path.read_text(encoding="utf-8")
            red = _AUTH_TIER_COLORS[0].name()
            gold = _AUTH_TIER_COLORS[3].name()
            assert red == "#d62728"
            assert re.search(rf'style="color:{red};"><svg[^>]*aria-label="tier 0 X"', html), (
                "Tier 0 (Rejected) must render in the canonical red, not gold"
            )
            # The old bug's symptom: tier 0's cell literally used tier 3's
            # gold colour string. Make sure that specific wrong pairing is gone.
            assert f'style="color:{gold};">✕' not in html
        finally:
            win.close()
            win.deleteLater()


class TestExportFunctionsExcludeVirtualNodes:
    """2026-10 audit finding: export_biom/export_csv/export_html_report all
    included virtual/pseudo-taxon nodes (__unclassified__ etc.) as if real
    -- none of the 3 checked is_virtual_node. BIOM export emitted a real
    observation ID for __unclassified__ with zero data-matrix entries (a
    phantom all-zero taxon for QIIME2/phyloseq consumers, since virtual
    nodes have no by_sample breakdown). Separately (same 3 exporters): all
    summed CUMULATIVE per-ancestor hard_reads with no dedup, so one read
    counted once per taxonomic rank in its lineage (900 exported "reads"
    for 300 real reads measured) -- fixed for BIOM specifically (a strict
    external format whose matrix-sum-equals-total-reads invariant real
    consumers rely on) by using direct_hard_reads instead."""

    def _tree_with_virtual_branch(self):
        return {
            "name": "root", "rank": "no rank", "taxid": "1",
            "metrics": {"hard_reads": 600, "direct_hard_reads": 0},
            "children": [
                {
                    "taxid": "__unclassified__", "name": "Unclassified & Excluded",
                    "rank": "virtual", "is_virtual_node": True,
                    "metrics": {"hard_reads": 500, "weighted_reads": 0.0, "direct_hard_reads": 500},
                    "children": [],
                },
                {
                    "taxid": "9", "name": "Real taxon", "rank": "species",
                    "metrics": {
                        "hard_reads": 100, "direct_hard_reads": 100, "weighted_reads": 90.0,
                        "by_sample": {"S1": {"hard_reads": 100, "direct_hard_reads": 100}},
                    },
                    "children": [],
                },
            ],
        }

    def test_export_biom_excludes_virtual_node_and_uses_direct_reads(self, tmp_path, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._tree_data = self._tree_with_virtual_branch()
            win._samples = ["S1"]
            out_path = tmp_path / "out.biom"
            monkeypatch.setattr(
                "fillet.gui.main_window.QFileDialog.getSaveFileName",
                lambda *a, **kw: (str(out_path), ""),
            )
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **kw: None)
            win.export_biom()

            import json
            biom = json.loads(out_path.read_text(encoding="utf-8"))
            obs_ids = [r["id"] for r in biom["rows"]]
            assert "__unclassified__" not in obs_ids
            assert "9" in obs_ids
            assert biom["shape"] == [1, 1]
            assert biom["data"] == [[0, 0, 100]]
        finally:
            win.close()
            win.deleteLater()

    def test_export_csv_excludes_virtual_node(self, tmp_path, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._tree_data = self._tree_with_virtual_branch()
            win._samples = ["S1"]
            win._rank_combo = SimpleNamespace(currentText=lambda: "all")
            out_path = tmp_path / "out.csv"
            monkeypatch.setattr(
                "fillet.gui.main_window.QFileDialog.getSaveFileName",
                lambda *a, **kw: (str(out_path), ""),
            )
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **kw: None)
            win.export_csv()

            text = out_path.read_text(encoding="utf-8")
            assert "__unclassified__" not in text
            assert "Real taxon" in text
        finally:
            win.close()
            win.deleteLater()

    def test_export_html_report_excludes_virtual_node(self, tmp_path, monkeypatch):
        from fillet.gui.main_window import FilletMainWindow
        win = FilletMainWindow()
        try:
            win._tree_data = self._tree_with_virtual_branch()
            win._samples = ["S1"]
            win._merged_sources = [str(tmp_path / "sample.fillet")]
            out_path = tmp_path / "report.html"
            monkeypatch.setattr(
                "fillet.gui.main_window.QFileDialog.getSaveFileName",
                lambda *a, **kw: (str(out_path), ""),
            )
            monkeypatch.setattr("fillet.gui.main_window.QMessageBox.information", lambda *a, **kw: None)
            win.export_html_report()

            html = out_path.read_text(encoding="utf-8")
            assert "Unclassified" not in html
            assert "Real taxon" in html
        finally:
            win.close()
            win.deleteLater()
