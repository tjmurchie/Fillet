"""GUI2B: Legend "Colour tree by" selector, toolbar evidence-tier / minimum-read filter, Metadata tab tied to the launch-wizard
sample sheet, and the Simulation summary / Simulation Explorer help buttons and wording.  Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    # keep every QSettings write of these tests out of the real user settings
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
def win(tmp_path_factory):
    from w41a_fixture import build_fixture
    from fillet.gui.explainer_widgets import ExplainerHub
    from fillet.gui.main_window import FilletMainWindow
    d = tmp_path_factory.mktemp("gui2b")
    fx = build_fixture(d / "gui2b.fillet", 50)
    (d / "Metadata").mkdir()
    (d / "Metadata" / "batch_metadata_copy.tsv").write_text(
        "library_id\tr1_path\tplatform\tsite_name\tsite_country\tage_years_bp\tsample_type\tlatitude\tlongitude\tfunky_col\n"
        "S1\t/x/S1_R1.fq.gz\tMiSeq\tCave A\tNew Zealand\t600\tcoprolite\t-45.0\t169.0\tfoo\n"
        "S2\t/x/S2_R1.fq.gz\tMiSeq\tCave B\tChile\t1200\tbone\t-50.5\t-70.1\t\n", encoding="utf-8")
    ExplainerHub.reset_instance()
    w = FilletMainWindow()
    w.resize(1500, 950)
    w.show()
    _pump(0.3)
    w.open_db(str(fx))
    assert _wait(lambda: getattr(w, "_db", None) is not None)
    _pump(0.8)
    yield w
    ExplainerHub.reset_instance()
    w.hide()
    w.deleteLater()
    _pump(0.3)


# ── 1. Legend "Colour tree by" ──────────────────────────────────────────────────────────────────────────────────────

class TestLegendColourBy:
    def test_selector_lists_the_display_dialog_modes(self, win):
        lp, dc = win._legend_panel._colour_by_combo, win._color_by_combo
        assert [lp.itemData(i) for i in range(lp.count())] == [dc.itemData(i) for i in range(dc.count())]
        assert [lp.itemText(i) for i in range(lp.count())] == [dc.itemText(i) for i in range(dc.count())]

    def test_legend_choice_drives_display_dialog_and_tree(self, win):
        lp = win._legend_panel._colour_by_combo
        idx = lp.findData("damage")
        lp.setCurrentIndex(idx)
        assert win._color_by_combo.currentData() == "damage"
        assert win._tree_widget._color_by == "damage"
        assert win._legend_panel._color_mode == "damage"
        lp.setCurrentIndex(lp.findData("tier"))
        assert win._color_by_combo.currentData() == "tier"

    def test_display_dialog_choice_updates_legend_selector(self, win):
        dc = win._color_by_combo
        dc.setCurrentIndex(dc.findData("posterior"))
        assert win._legend_panel._colour_by_combo.currentData() == "posterior"
        dc.setCurrentIndex(dc.findData("tier"))
        assert win._legend_panel._colour_by_combo.currentData() == "tier"

    def test_disabled_modes_are_mirrored(self, win):
        lp = win._legend_panel._colour_by_combo
        i = lp.findData("simulation")
        assert i >= 0 and not lp.model().item(i).isEnabled()      # the fixture has no simulation truth

    def test_help_button_and_position_beside_show_all(self, win):
        from fillet.gui.explainer_widgets import ExplainerButton
        ids = {b.explainer_id() for b in win._legend_panel.findChildren(ExplainerButton)}
        assert "tree.color_by" in ids
        assert win._legend_panel._colour_by_combo.isVisibleTo(win._legend_panel)


# ── 2. evidence-tier / read filter ──────────────────────────────────────────────────────────────────────────────────

class TestEvidenceRule:
    def test_default_shows_everything(self):
        from fillet.gui.evidence_filter import is_active, node_passes_evidence as ok
        assert not is_active(6, 0)
        assert all(ok(t, 0, 0) for t in (None, 0, 1, 2, 3, 4, 5, 6))

    def test_min_tier_hides_weaker(self):
        from fillet.gui.evidence_filter import node_passes_evidence as ok
        assert [ok(t, 9, 9, max_tier=3) for t in (1, 2, 3, 4, 5, 6)] == [True, True, True, False, False, False]
        assert ok(0, 9, 9, max_tier=3) is False            # tier 0 of older files = flagged = T6
        assert ok(None, 9, 9, max_tier=1) is True          # no tier recorded: never hidden by the tier rule

    def test_min_reads_direct_vs_cumulative(self):
        from fillet.gui.evidence_filter import node_passes_evidence as ok
        assert ok(1, 4, 100, min_reads=5, basis="direct") is False
        assert ok(1, 4, 100, min_reads=5, basis="cumulative") is True
        assert ok(1, 5, 5, min_reads=5) is True

    def test_junk_values_fall_back_to_show_all(self):
        from fillet.gui.evidence_filter import clean_basis, clean_max_tier, clean_min_reads
        assert (clean_max_tier("x"), clean_max_tier(99), clean_max_tier(0)) == (6, 6, 1)
        assert clean_min_reads(-4) == 0 and clean_min_reads(None) == 0 and clean_basis("whatever") == "direct"


def _n(taxid, reads, direct, tier, children=()):
    return {"taxid": str(taxid), "name": f"n{taxid}", "rank": "species",
            "metrics": {"hard_reads": reads, "direct_hard_reads": direct, "authenticity_tier": tier},
            "flags": [], "children": list(children)}


def _tree():
    a1, a2 = _n(11, 50, 50, 1), _n(12, 20, 20, 6)
    A = _n(10, 70, 0, 5, [a1, a2])
    B = _n(20, 30, 30, 4)
    return _n(1, 100, 0, 5, [A, B])


def _taxids(node):
    out = {node.taxid}
    for c in node.children:
        out |= _taxids(c)
    return out


class TestTreeFilter:
    def test_no_filter_keeps_all(self):
        from fillet.gui.tree_graphics import _build_layout_tree
        assert _taxids(_build_layout_tree(_tree())) == {"1", "10", "11", "12", "20"}

    def test_min_tier_prunes_weak_leaves_but_keeps_ancestors(self):
        from fillet.gui.tree_graphics import _build_layout_tree
        root = _build_layout_tree(_tree(), evidence_filter=(2, 0, "direct"))
        assert _taxids(root) == {"1", "10", "11"}          # T5 ancestors kept so the tree stays connected

    def test_min_reads_direct_and_cumulative(self):
        from fillet.gui.tree_graphics import _build_layout_tree
        assert _taxids(_build_layout_tree(_tree(), evidence_filter=(6, 40, "direct"))) == {"1", "10", "11"}
        assert _taxids(_build_layout_tree(_tree(), evidence_filter=(6, 25, "direct"))) == {"1", "10", "11", "20"}

    def test_everything_hidden_still_has_a_root(self):
        from fillet.gui.tree_graphics import _build_layout_tree
        root = _build_layout_tree(_tree(), evidence_filter=(1, 1000, "direct"))
        assert root is not None and _taxids(root) == {"1"}

    def test_virtual_unclassified_branch_is_never_hidden(self):
        from fillet.gui.tree_graphics import _build_layout_tree
        v = _n(0, 9, 9, None)
        v["is_virtual_node"] = True
        t = _n(1, 100, 0, 5, [_n(11, 50, 50, 6), v])
        assert "0" in _taxids(_build_layout_tree(t, evidence_filter=(1, 500, "direct")))


class TestToolbarFilter:
    def test_default_state_and_widgets(self, win):
        assert win.evidence_filter() == (6, 0, "direct")
        assert win._tier_strip.max_tier() == 6 and win._btn_evidence.text() == "Filter…"
        assert not hasattr(win, "_support_combo")

    def test_strip_click_sets_min_tier_and_filters_tree_and_list(self, win):
        win._rank_combo.setCurrentText("all")                # no rank collapse: compare the raw tree sizes
        n_all = len(win._tree_widget._node_items)
        t3 = win._tier_strip.cell_centre(3)
        from qtpy.QtTest import QTest
        QTest.mouseClick(win._tier_strip, Qt.LeftButton, Qt.NoModifier, t3.toPoint())
        assert win.evidence_filter()[0] == 3 and win._evidence_window.state()[0] == 3
        assert win._btn_evidence.text().endswith("●") and "T1 to T3" in win._btn_evidence.toolTip()
        assert len(win._tree_widget._node_items) <= n_all
        assert win._top_table._evidence_filter == (3, 0, "direct")
        win._set_evidence_filter(max_tier=6, min_reads=0)
        assert win.evidence_filter() == (6, 0, "direct") and win._tree_widget._evidence_filter is None
        assert len(win._tree_widget._node_items) == n_all
        win.apply_preset("t1_t3")
        win._preset_reset()                               # Reset all filters also clears the evidence filter
        assert win.evidence_filter() == (6, 0, "direct")

    def test_window_edits_apply_and_persist(self, win):
        w = win._evidence_window
        w.reads_spin.setValue(5000)
        w.basis_combo.setCurrentIndex(w.basis_combo.findData("cumulative"))
        assert win.evidence_filter() == (6, 5000, "cumulative")
        assert win._tree_widget._evidence_filter == (6, 5000, "cumulative")
        s = win._settings
        assert int(s.value("filter/minReads")) == 5000 and s.value("filter/minReadsBasis") == "cumulative"
        # a later session restores it (the saved values are read back by _restore_toolbar_settings)
        win._evidence_state = (6, 0, "direct")
        win._restore_toolbar_settings()
        assert win.evidence_filter() == (6, 5000, "cumulative")
        assert win._evidence_window.state() == (6, 5000, "cumulative") and win._tier_strip.max_tier() == 6
        w.reset_btn.click()
        assert win.evidence_filter()[:2] == (6, 0)

    def test_window_labels_say_direct_or_cumulative(self, win):
        w = win._evidence_window
        w.set_state(6, 3, "direct")
        assert "direct reads" in w.reads_label.text()
        w.set_state(6, 3, "cumulative")
        assert "cumulative reads" in w.reads_label.text()
        assert w.basis_combo.itemText(0) == "direct reads" and w.basis_combo.itemText(1) == "cumulative reads"
        w.set_state(6, 0, "direct")

    def test_help_buttons_and_short_tooltips(self, win):
        from fillet.gui.explainer_widgets import ExplainerButton
        assert win._support_explainer_btn.explainer_id() == "toolbar.evidence_filter"
        assert any(b.explainer_id() == "toolbar.evidence_filter" for b in win._evidence_window.findChildren(ExplainerButton))
        for tip in (win._btn_evidence.toolTip(), win._tier_strip.toolTip(), win._evidence_window.reads_spin.toolTip(),
                    win._evidence_window.basis_combo.toolTip(), win._legend_panel._colour_by_combo.toolTip()):
            assert 0 < len(tip) < 200, tip

    def test_manual_page_exists(self):
        from fillet import manual
        assert manual.has_page("toolbar.evidence_filter") and manual.check() == []


# ── 3. Metadata tab and the wizard sample sheet ─────────────────────────────────────────────────────────────────────

class TestSampleSheet:
    def _sheet(self, tmp_path, text, name="batch_metadata_copy.tsv"):
        (tmp_path / "Metadata").mkdir(exist_ok=True)
        p = tmp_path / "Metadata" / name
        p.write_text(text, encoding="utf-8")
        return p

    def test_finds_sheet_by_walking_up_from_libraries(self, tmp_path):
        from fillet.sample_sheet import find_sheet
        (tmp_path / "Libraries").mkdir()
        f = tmp_path / "Libraries" / "X.fillet"
        f.write_bytes(b"")
        assert find_sheet(f) is None
        p = self._sheet(tmp_path, "library_id\nX\n")
        assert find_sheet(f) == p.resolve()

    def test_reads_wizard_columns_aliases_and_extras(self, tmp_path):
        from fillet.sample_sheet import from_sheet
        p = self._sheet(tmp_path, "library_id\tr1_path\tsite_name\tsite_country\tage_years_bp\tlatitude\tlongitude\tfunky\teco_taxa\n"
                                  "L1\t/a\tCave\tChile\t600.0\t-45\t169\tzz\tbirds\n")
        info = from_sheet(p, ["L1"])
        assert info.kind == "sheet" and info.has_data()
        row = info.rows["L1"]
        assert row["age_BP"] == "600" and row["country"] == "Chile" and row["site_name"] == "Cave"
        assert row["latitude"] == "-45" and row["funky"] == "zz"
        keys = [c[0] for c in info.columns]
        assert "r1_path" not in keys and "eco_taxa" not in keys and keys.index("funky") > keys.index("longitude")

    def test_matching_falls_back_to_sample_id_and_merged_group(self, tmp_path):
        from fillet.sample_sheet import from_sheet
        p = self._sheet(tmp_path, "library_id\tsample_id\tmerged_sample\tage_BP\nL1\tIndA\tGrp\t10\nL2\tIndA\tGrp\t20\n")
        assert from_sheet(p, ["L1"]).rows["L1"]["age_BP"] == "10"
        assert from_sheet(p, ["IndA"]).rows["IndA"]["age_BP"] == "10 | 20"
        assert from_sheet(p, ["Grp"]).rows["Grp"]["age_BP"] == "10 | 20"

    def test_no_match_unreadable_and_missing_fall_back_gracefully(self, tmp_path):
        from fillet.sample_sheet import from_sheet, load_for_samples
        p = self._sheet(tmp_path, "library_id\tage_BP\nL1\t1\n")
        info = from_sheet(p, ["nope"])
        assert not info.has_data() and "none of its library IDs match" in info.problem
        bad = self._sheet(tmp_path, "", name="batch_metadata_copy.csv")
        assert not from_sheet(bad, ["L1"]).has_data()
        (tmp_path / "Libraries").mkdir()
        f = tmp_path / "Libraries" / "Y.fillet"
        f.write_bytes(b"")
        # sheet present but unmatched, no sample_meta table (not even a sqlite file): graceful message, no exception
        r = load_for_samples(f, ["zzz"])
        assert not r.has_data() and r.problem
        assert not load_for_samples(None, ["a"]).has_data()

    def test_walk_up_only_accepts_a_sheet_that_matches_the_open_file(self, tmp_path):
        from fillet.sample_sheet import find_sheet, load_for_samples
        shared = tmp_path / "shared"
        mine = shared / "myrun" / "Libraries"
        mine.mkdir(parents=True)
        f = mine / "L1.fillet"
        f.write_bytes(b"")
        other = self._sheet(shared, "library_id\tage_BP\nOTHER1\t5\n")          # another batch's sheet two folders up
        assert find_sheet(f) == other.resolve()                                  # no samples given: old behaviour
        assert find_sheet(f, ["L1"]) is None                                     # ids do not match: refused
        r = load_for_samples(f, ["L1"])
        assert not r.has_data() and "none of its library IDs match" in r.problem
        own = self._sheet(shared / "myrun", "library_id\tage_BP\nL1\t9\n")      # the run's own sheet, nearer
        assert find_sheet(f, ["L1"]) == own.resolve()
        assert load_for_samples(f, ["L1"]).rows["L1"]["age_BP"] == "9"
        own.unlink()
        shared_with_mine = self._sheet(shared, "library_id\tage_BP\nL1\t7\n")   # the shared sheet now does list L1
        assert find_sheet(f, ["L1"]) == shared_with_mine.resolve()

    def test_sample_meta_table_is_the_fallback(self, tmp_path):
        import sqlite3
        from fillet.sample_sheet import load_for_samples
        f = tmp_path / "t.fillet"
        con = sqlite3.connect(f)
        con.execute("CREATE TABLE sample_meta(sample_id TEXT PRIMARY KEY, age_BP REAL, depth_cm REAL, site_name TEXT, "
                    "latitude REAL, longitude REAL, extra_json TEXT)")
        con.execute("INSERT INTO sample_meta VALUES('S1', 600.0, NULL, 'Cave', -45.0, 169.0, '{\"colour\": \"red\"}')")
        con.commit()
        con.close()
        info = load_for_samples(f, ["S1"])
        assert info.kind == "table" and info.rows["S1"]["age_BP"] == "600" and info.rows["S1"]["colour"] == "red"


class TestMetadataTab:
    def test_shows_wizard_values_for_the_open_files_samples(self, win):
        p = win._metadata_panel
        info = p._sheet_info
        assert info is not None and info.kind == "sheet"
        t = p._sheet_table
        assert t.isVisibleTo(p)
        heads = [t.item(r, 0).text() for r in range(t.rowCount())]
        assert {"Library", "Age (BP)", "Site", "Country", "Latitude", "Longitude"} <= set(heads)
        col = {t.horizontalHeaderItem(c).text(): c for c in range(t.columnCount())}
        assert "S1" in col and "S2" in col
        row = {t.item(r, 0).text(): r for r in range(t.rowCount())}
        assert t.item(row["Age (BP)"], col["S1"]).text() == "600" and t.item(row["Site"], col["S2"]).text() == "Cave B"
        assert t.item(row["Country"], col["S2"]).text() == "Chile" and t.item(row["Funky col"], col["S1"]).text() == "foo"
        assert "launch-wizard sample sheet" in p._sheet_label.text()
        # read-only
        assert not (t.item(0, 1).flags() & Qt.ItemIsEditable)

    def test_own_notes_table_still_editable(self, win):
        t = win._metadata_panel._table
        assert t.rowCount() >= 2 and (t.item(0, 1).flags() & Qt.ItemIsEditable)

    def test_falls_back_when_there_is_no_sheet(self, win):
        p = win._metadata_panel
        from fillet.sample_sheet import SheetInfo
        p.set_sheet(SheetInfo(problem="No sample sheet was found for this file."))
        assert not p._sheet_table.isVisibleTo(p) and "No sample sheet was found" in p._sheet_label.text()
        p.set_sheet(None)
        assert not p._sheet_table.isVisibleTo(p)
        win._populate_metadata_panel()                      # restore
        assert p._sheet_table.isVisibleTo(p)

    def test_help_button_and_manual_page(self, win):
        from fillet import manual
        from fillet.gui.explainer_widgets import ExplainerButton
        assert any(b.explainer_id() == "samples.sheet_metadata" for b in win._metadata_panel.findChildren(ExplainerButton))
        assert manual.has_page("samples.sheet_metadata")


# ── 4. Simulation summary tab and Simulation Explorer ───────────────────────────────────────────────────────────────

SIM_IDS = {"sim.summary", "sim.explorer", "sim.scorecard", "sim.per_taxon", "sim.fp_magnets", "sim.fp_confusion",
           "sim.fp_origin_called", "sim.fp_reads", "sim.severity", "sim.cross_scenario"}


class TestSimulationPages:
    def test_every_simulation_page_is_in_the_manual(self):
        from fillet import explainers as ex
        from fillet import manual
        assert SIM_IDS <= {e.id for e in ex.all_explainers()}
        for i in SIM_IDS:
            assert manual.has_page(i), i
        assert manual.check() == []

    def test_pages_keep_outcome_colours_apart_from_evidence_tiers(self):
        from fillet import explainers as ex
        for i in ("sim.summary", "sim.explorer", "sim.scorecard", "sim.per_taxon"):
            assert "evidence tier" in ex.get(i).all_text().lower(), i
        assert "severity band" in ex.get("sim.severity").all_text().lower()

    def test_old_wording_is_gone(self):
        src = (Path(__file__).resolve().parents[1] / "src" / "fillet" / "gui" / "simulation_panel.py").read_text(encoding="utf-8")
        assert "(later) FP forensics" not in src


class TestSimulationExplorerHelp:
    @pytest.fixture()
    def explorer(self, tmp_path):
        import test_simulation_explorer as T
        from fillet.gui.simulation_explorer import SimulationExplorerWindow
        from fillet.viewer_sqlite import ViewerDB, write_viewer_sqlite
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, T._make_tax(), [T._assignment("2"), T._assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[T._sim_read_row(f"a{i}", "2", "3", category="FP_severe") for i in range(5)],
            simulation_taxon_rows=[T._sim_taxon_row("2", n_simulated=5, n_FP_severe=5, n_unclassified=0, name="TestSpeciesA")])
        w = SimulationExplorerWindow()
        w.set_db(ViewerDB(db_path), str(db_path))
        yield w
        w.deleteLater()

    def test_every_section_has_a_help_button(self, explorer):
        from fillet.gui.explainer_widgets import ExplainerButton
        ids = {b.explainer_id() for b in explorer.findChildren(ExplainerButton)}
        assert {"sim.explorer", "sim.scorecard", "sim.fp_magnets", "sim.fp_confusion", "sim.fp_origin_called", "sim.fp_reads",
                "sim.severity", "sim.cross_scenario", "sim.per_taxon"} <= ids
        # each tab carries at least one button of its own
        for panel in (explorer._scorecard, explorer._per_taxon, explorer._fp_explorer, explorer._severity,
                      explorer._cross_scenario):
            assert panel.findChildren(ExplainerButton), type(panel).__name__

    def test_severity_uses_band_not_tier(self, explorer):
        sev = explorer._severity
        heads = [sev._pairs_table.horizontalHeaderItem(c).text() for c in range(sev._pairs_table.columnCount())]
        assert heads[0] == "Severity band"

    def test_origin_vs_called_shows_evidence_tier_row(self, explorer):
        fp = explorer._fp_explorer
        fp._on_magnet_clicked(0, 0)
        t = fp._compare_table
        labels = [t.item(r, 0).text() for r in range(t.rowCount())]
        assert any(x.startswith("Evidence tier") for x in labels)

    def test_summary_panel_has_help_button_and_theme_colours(self, tmp_path):
        from fillet.gui.explainer_widgets import ExplainerButton
        from fillet.gui.simulation_panel import SimulationSummaryPanel
        p = SimulationSummaryPanel()
        assert any(b.explainer_id() == "sim.summary" for b in p.findChildren(ExplainerButton))
        assert len(p._explorer_btn.toolTip()) < 200 and "later" not in p._explorer_btn.toolTip()
        p.deleteLater()
