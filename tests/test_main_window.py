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

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.main_window import (  # noqa: E402
    TaxonDetailPanel,
    TaxaDataTable,
    SampleFilterPanel,
    _support_color,
    _open_file_with_path_bar,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestDetailPanelTierZero:
    def test_tier_zero_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "1", "name": "RejectedTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 0, "authenticity_badge": "X", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" in panel._field_labels

    def test_tier_one_still_shows_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "2", "name": "GoodTaxon", "rank": "species",
            "metrics": {"authenticity_tier": 1, "authenticity_badge": "★", "by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" in panel._field_labels

    def test_no_tier_data_and_no_damage_omits_authenticity_row(self):
        panel = TaxonDetailPanel()
        node = {
            "taxid": "3", "name": "Unassessed", "rank": "species",
            "metrics": {"by_sample": {}},
        }
        panel.show_node(node)
        assert "Authenticity" not in panel._field_labels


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
    """

    def test_no_two_distinct_actions_share_a_shortcut(self):
        from qtpy.QtWidgets import QAction

        from fillet.gui.main_window import FilletMainWindow

        win = FilletMainWindow()
        try:
            attr_by_action = {
                val: attr for attr, val in vars(win).items() if isinstance(val, QAction)
            }
            seen: dict = {}
            for action in win.findChildren(QAction):
                seq = action.shortcut()
                if seq.isEmpty():
                    continue
                key = seq.toString()
                if key not in seen:
                    seen[key] = action
                    continue
                prev = seen[key]
                prev_name = attr_by_action.get(prev, prev.text())
                cur_name = attr_by_action.get(action, action.text())
                pytest.fail(
                    f"Ambiguous shortcut {key!r} shared by {prev_name!r} and {cur_name!r}"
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
