"""Called-here simulation colouring: each tree node is coloured by the simulation
category of the simulated reads that were CALLED AT that node (direct calls),
not by the fate of reads truly from that taxon.

Taxonomy used throughout (Cervidae-like):

    1 root
    5 family  "Cervidae"
      10 genus "Rangifer"
        100 species "Rangifer tarandus"
        101 species "Rangifer sister"
      20 genus "Odocoileus"
        200 species "Odocoileus virginianus"
"""
from __future__ import annotations

import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet.simulation import (
    CALLED_PURE_THRESHOLD, called_here_category, called_tally_rows, dominant_called_category,
)
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import (
    ViewerDB, backfill_simulation_called_summary, write_simulation_results_to_db,
    write_viewer_sqlite,
)


def _tax() -> Taxonomy:
    nodes = (
        "1\t|\t1\t|\tno rank\t|\n"
        "5\t|\t1\t|\tfamily\t|\n"
        "10\t|\t5\t|\tgenus\t|\n"
        "100\t|\t10\t|\tspecies\t|\n"
        "101\t|\t10\t|\tspecies\t|\n"
        "20\t|\t5\t|\tgenus\t|\n"
        "200\t|\t20\t|\tspecies\t|\n"
    )
    names = "".join(
        f"{tid}\t|\t{nm}\t|\t\t|\tscientific name\t|\n"
        for tid, nm in (("1", "root"), ("5", "Cervidae"), ("10", "Rangifer"),
                        ("100", "Rangifer tarandus"), ("101", "Rangifer sister"),
                        ("20", "Odocoileus"), ("200", "Odocoileus virginianus"))
    )
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(nodes)
        (Path(d) / "names.dmp").write_text(names)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _assignment(taxid="100", sid="S1", read_id="r1"):
    # Reuse test_viewer_sqlite's own helper so this file does not duplicate
    # ReadAssignment's long constructor.
    import importlib.util
    here = Path(__file__).with_name("test_viewer_sqlite.py")
    spec = importlib.util.spec_from_file_location("_tvs_helpers", here)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod._assignment(taxid, sid=sid, read_id=read_id)


def _row(true, called, category, n=1, prefix="r"):
    """n identical per-read score rows (read_scores_to_rows shape)."""
    return [
        {"read_id": f"{prefix}{true}_{called}_{category}_{i}", "true_taxid": true,
         "called_taxid": called, "category": category, "lineage_recall": 1.0,
         "lineage_divergence": 0.0, "tas": 1.0, "fp_specificity": None,
         "source_key": f"S1::{prefix}{true}_{called}_{category}_{i}"}
        for i in range(n)
    ]


def _taxon_row(taxid, **counts):
    base = dict(
        taxid=taxid, name=f"T{taxid}", n_simulated=0, n_TP_exact=0, n_TP_conservative=0,
        n_near_TP=0, n_pTP=0, n_FP_moderate=0, n_FP_severe=0, n_unclassified=0, n_TN=0,
        recall=1.0, divergence=0.0, mean_tas=1.0,
    )
    base.update(counts)
    if "n_simulated" not in counts:
        base["n_simulated"] = sum(v for k, v in base.items() if k.startswith("n_") and k != "n_simulated")
    return base


def _find(node, tid):
    if node["taxid"] == tid:
        return node
    for c in node["children"]:
        f = _find(c, tid)
        if f:
            return f
    return None


def _payload_metrics(db_path, tid):
    db = ViewerDB(db_path)
    try:
        node = _find(db.payload()["tree"], tid)
        assert node is not None, tid
        return node["metrics"]
    finally:
        db.close()


def _write(tmp_path, read_rows, taxon_rows, name="v.sqlite"):
    p = tmp_path / name
    # One assignment per taxon so every node exists in the tree (as in a real
    # run, where every called taxon has assignments and a lineage row).
    assignments = [_assignment(t, read_id=f"a{t}") for t in ("100", "101", "10", "200", "20", "5")]
    write_viewer_sqlite(
        p, _tax(), assignments, [],
        simulation_sample_id="S1", simulation_read_rows=read_rows, simulation_taxon_rows=taxon_rows,
    )
    return p


# ── pure helpers (simulation.py) ───────────────────────────────────────────

class TestCalledHelpers:
    def test_near_tp_called_at_an_ancestor_is_a_correct_ancestor_call_there(self):
        assert called_here_category("near_TP", True) == "pTP"

    def test_near_tp_sister_call_stays_near_tp(self):
        assert called_here_category("near_TP", False) == "near_TP"

    @pytest.mark.parametrize("cat", ["TP_exact", "TP_conservative", "pTP", "FP_moderate", "FP_severe"])
    def test_other_categories_unchanged(self, cat):
        assert called_here_category(cat, True) == cat
        assert called_here_category(cat, False) == cat

    def test_tally_rows_exclude_tn_unclassified_and_uncalled(self):
        rows = (
            _row("100", "100", "TP_exact", 3)
            + _row("100", "", "TN", 4)
            + _row("100", "", "unclassified", 2)
            + _row("100", "0", "unclassified", 1)
            + _row("100", "x", "unclassified", 5)   # no-hit style rows never colour a node
        )
        out = called_tally_rows(rows)
        assert out == [{"called_taxid": "100", "true_taxid": "100", "category": "TP_exact", "n": 3}]

    def test_dominant_ties_break_best_first_and_empty_is_none(self):
        assert dominant_called_category({}) == (None, 0.0)
        assert dominant_called_category({"FP_moderate": 5, "TP_exact": 5}) == ("TP_exact", 0.5)


# ── payload: called-here colouring ─────────────────────────────────────────

class TestCalledHereColouring:
    def test_rangifer_example_exact_node_is_pure_exact(self, tmp_path):
        """Real-data case: Rangifer tarandus has 1,637 called reads, all exact;
        the other truly-Rangifer reads (pTP/near/FP/TN) were called elsewhere.
        The OLD truth-plurality rule painted this node pTP (2,112 > 1,637)."""
        rows = (
            _row("100", "100", "TP_exact", 1637)
            + _row("100", "10", "near_TP", 2112)     # called at the genus
            + _row("100", "20", "FP_moderate", 87)   # called as Odocoileus
            + _row("100", "101", "near_TP", 115)     # called as the sister species
            + _row("100", "", "TN", 279)
        )
        taxa = [_taxon_row("100", n_TP_exact=1637, n_pTP=2112, n_FP_moderate=87, n_near_TP=115, n_TN=279)]
        p = _write(tmp_path, rows, taxa)
        m = _payload_metrics(p, "100")
        assert m["simulation_called"] == {"TP_exact": 1637}
        assert m["simulation_called_n"] == 1637
        assert m["simulation_category"] == "TP_exact"
        assert m["simulation_mixed"] is False
        assert m["simulation_colour_basis"] == "called"
        # The truth-rollup fields (Details 'truly from this taxon') are untouched...
        assert m["simulation_n_simulated"] == 4230
        assert m["simulation_n_TP_exact"] == 1637
        assert m["simulation_n_pTP"] == 2112
        # ...and the old plurality verdict is still available for reference.
        assert m["simulation_truth_category"] == "pTP"

    def test_ancestor_node_shows_correct_ancestor_for_reads_called_exactly_there(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 10) + _row("100", "10", "near_TP", 40)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=10, n_pTP=40)])
        genus = _payload_metrics(p, "10")
        assert genus["simulation_called"] == {"pTP": 40}
        assert genus["simulation_category"] == "pTP"
        assert genus["simulation_mixed"] is False

    def test_node_with_no_direct_called_reads_is_uncoloured_even_if_truth_rolls_up(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 10)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=10)])
        family = _payload_metrics(p, "5")       # truth rolls up here, but nothing was called here
        assert family["simulation_n_simulated"] == 10
        assert family["simulation_category"] is None
        assert "simulation_called" not in family

    def test_mixed_node_white_tailed_deer_and_rangifer(self, tmp_path):
        """Half the reads called as O. virginianus are truly deer (exact), half
        truly Rangifer (wrong, same family): a mixed node -> pie."""
        rows = (
            _row("200", "200", "TP_exact", 50)
            + _row("100", "200", "FP_moderate", 50)
        )
        taxa = [_taxon_row("200", n_TP_exact=50), _taxon_row("100", n_FP_moderate=50)]
        p = _write(tmp_path, rows, taxa)
        m = _payload_metrics(p, "200")
        assert m["simulation_called"] == {"TP_exact": 50, "FP_moderate": 50}
        assert m["simulation_mixed"] is True
        assert m["simulation_category"] == "TP_exact"          # tie -> best-first
        assert m["simulation_fp_specificity"] == "species"     # called taxon is a species

    def test_pure_threshold_is_95_percent(self, tmp_path):
        assert CALLED_PURE_THRESHOLD == pytest.approx(0.95)
        rows = _row("100", "100", "TP_exact", 95) + _row("101", "100", "near_TP", 5)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=95), _taxon_row("101", n_near_TP=5)])
        assert _payload_metrics(p, "100")["simulation_mixed"] is False   # exactly 95%
        rows = _row("100", "100", "TP_exact", 94) + _row("101", "100", "near_TP", 6)
        p2 = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=94), _taxon_row("101", n_near_TP=6)], "v2.sqlite")
        assert _payload_metrics(p2, "100")["simulation_mixed"] is True

    def test_sister_species_near_tp_stays_near_tp_at_the_called_species(self, tmp_path):
        rows = _row("100", "101", "near_TP", 7)
        p = _write(tmp_path, rows, [_taxon_row("100", n_near_TP=7)])
        m = _payload_metrics(p, "101")
        assert m["simulation_called"] == {"near_TP": 7}
        assert m["simulation_category"] == "near_TP"

    def test_tn_and_unclassified_never_colour_a_node(self, tmp_path):
        rows = _row("100", "", "TN", 9) + _row("100", "", "unclassified", 3) + _row("100", "100", "TP_exact", 1)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=1, n_TN=9, n_unclassified=3)])
        m = _payload_metrics(p, "100")
        assert m["simulation_called"] == {"TP_exact": 1}
        # TN/unclassified stay visible in the truth block only.
        assert m["simulation_n_TN"] == 9 and m["simulation_n_unclassified"] == 3
        con = sqlite3.connect(str(p))
        cats = {r[0] for r in con.execute("SELECT category FROM simulation_called_summary")}
        con.close()
        assert cats == {"TP_exact"}

    def test_all_tn_taxon_has_no_called_node_at_all(self, tmp_path):
        rows = _row("100", "", "TN", 5) + _row("200", "200", "TP_exact", 2)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TN=5), _taxon_row("200", n_TP_exact=2)])
        assert _payload_metrics(p, "100")["simulation_category"] is None

    def test_fp_ancestral_specificity_follows_called_rank(self, tmp_path):
        rows = _row("200", "5", "FP_moderate", 4)     # wrongly called at a family
        p = _write(tmp_path, rows, [_taxon_row("200", n_FP_moderate=4)])
        m = _payload_metrics(p, "5")
        assert m["simulation_category"] == "FP_moderate"
        assert m["simulation_fp_specificity"] == "ancestral"

    def test_samples_are_summed(self, tmp_path):
        p = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            p, _tax(), [_assignment("100")], [],
            simulation_sample_id="S1", simulation_read_rows=_row("100", "100", "TP_exact", 3),
            simulation_taxon_rows=[_taxon_row("100", n_TP_exact=3)],
        )
        write_simulation_results_to_db(
            p, "S2", _row("100", "100", "TP_exact", 4, prefix="q"), [_taxon_row("100", n_TP_exact=4)],
        )
        assert _payload_metrics(p, "100")["simulation_called"] == {"TP_exact": 7}


# ── storage: round trip, rescoring, older files ────────────────────────────

class TestCalledStorage:
    def test_sqlite_round_trip(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 3) + _row("100", "10", "near_TP", 2)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=3, n_pTP=2)])
        db = ViewerDB(p)
        try:
            assert sorted(db.simulation_called_pairs()) == [
                ("10", "100", "near_TP", 2), ("100", "100", "TP_exact", 3),
            ]
            assert db.simulation_called_available() is True
        finally:
            db.close()

    def test_rescoring_a_sample_replaces_its_tallies(self, tmp_path):
        p = _write(tmp_path, _row("100", "100", "TP_exact", 3), [_taxon_row("100", n_TP_exact=3)])
        write_simulation_results_to_db(
            p, "S1", _row("100", "10", "near_TP", 2, prefix="z"), [_taxon_row("100", n_pTP=2)],
        )
        db = ViewerDB(p)
        try:
            assert db.simulation_called_pairs() == [("10", "100", "near_TP", 2)]
        finally:
            db.close()

    def test_old_file_without_called_table_derives_tallies_from_simulation_truth(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 3) + _row("100", "", "TN", 2)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=3, n_TN=2)])
        con = sqlite3.connect(str(p))
        con.execute("DROP TABLE simulation_called_summary")
        con.commit()
        con.close()
        m = _payload_metrics(p, "100")
        assert m["simulation_called"] == {"TP_exact": 3}
        assert m["simulation_colour_basis"] == "called"

    def test_backfill_upgrades_an_old_file_in_place(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 3) + _row("100", "10", "near_TP", 2)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=3, n_pTP=2)])
        con = sqlite3.connect(str(p))
        con.execute("DROP TABLE simulation_called_summary")
        con.commit()
        con.close()
        assert backfill_simulation_called_summary(p) == 2
        con = sqlite3.connect(str(p))
        assert con.execute("SELECT SUM(n) FROM simulation_called_summary").fetchone()[0] == 5
        con.close()

    def test_backfill_on_a_file_without_simulation_truth_is_a_noop(self, tmp_path):
        p = tmp_path / "plain.sqlite"
        write_viewer_sqlite(p, _tax(), [_assignment("100")], [])
        con = sqlite3.connect(str(p))
        con.execute("DROP TABLE simulation_truth")
        con.commit()
        con.close()
        assert backfill_simulation_called_summary(p) == 0

    def test_legacy_file_with_summary_only_falls_back_to_truth_rule(self, tmp_path):
        p = _write(tmp_path, None, [_taxon_row("100", n_TP_exact=2, n_pTP=8)])
        db = ViewerDB(p)
        try:
            assert db.has_simulation_data() is True
            assert db.simulation_called_available() is False
        finally:
            db.close()
        m = _payload_metrics(p, "100")
        assert m["simulation_category"] == "pTP"            # legacy truth plurality
        assert m["simulation_colour_basis"] == "truth"
        assert "simulation_called" not in m
        assert m["simulation_n_pTP"] == 8


# ── GUI: tree node, tooltip, details, legend, offscreen render ─────────────

def _node_data(taxid, name, called, category, mixed, basis="called", hard_reads=10, children=None):
    return {
        "taxid": taxid, "name": name, "rank": "species", "flags": [],
        "metrics": {
            "hard_reads": hard_reads, "direct_hard_reads": hard_reads, "by_sample": {},
            "simulation_called": called, "simulation_category": category,
            "simulation_mixed": mixed, "simulation_colour_basis": basis,
            "simulation_n_simulated": sum(called.values()),
        },
        "children": children or [],
    }


class TestCalledGui:
    @pytest.fixture(autouse=True)
    def _pin_theme(self):
        from qtpy.QtWidgets import QApplication
        self._app = QApplication.instance() or QApplication([])
        from fillet.gui.main_window import apply_theme
        apply_theme("Dark Navy")
        yield
        apply_theme("Dark Navy")

    def test_layout_node_reads_called_fields(self):
        from fillet.gui.tree_graphics import _LayoutNode
        n = _LayoutNode(_node_data("1", "n", {"TP_exact": 3, "FP_moderate": 3}, "TP_exact", True), depth=0)
        assert n.simulation_called == {"TP_exact": 3, "FP_moderate": 3}
        assert n.simulation_mixed is True and n.simulation_colour_basis == "called"

    def test_pure_node_gets_no_pie_mixed_node_does(self):
        from fillet.gui.tree_graphics import _LayoutNode, _sim_pie_slices
        pure = _LayoutNode(_node_data("1", "p", {"TP_exact": 100}, "TP_exact", False), depth=0)
        mixed = _LayoutNode(_node_data("2", "m", {"TP_exact": 60, "FP_moderate": 40}, "TP_exact", True), depth=0)
        assert _sim_pie_slices(pure) == []
        sl = _sim_pie_slices(mixed)
        assert len(sl) == 2
        # slices close the circle exactly (clockwise => negative spans)
        assert sum(s[2] for s in sl) == -360 * 16

    def test_pie_caps_segments_and_drops_slivers(self):
        from fillet.gui.tree_graphics import _LayoutNode, _sim_pie_slices
        called = {"TP_exact": 500, "TP_conservative": 200, "pTP": 150, "near_TP": 100,
                  "FP_moderate": 40, "FP_severe": 1}
        n = _LayoutNode(_node_data("1", "n", called, "TP_exact", True), depth=0)
        sl = _sim_pie_slices(n)
        assert 2 <= len(sl) <= 6
        assert len(sl) == 5       # FP_severe (0.1%) is a sliver and is not drawn
        assert sum(s[2] for s in sl) == -360 * 16

    def test_legacy_basis_never_draws_a_pie(self):
        from fillet.gui.tree_graphics import _LayoutNode, _sim_pie_slices
        n = _LayoutNode(_node_data("1", "n", {"TP_exact": 5, "FP_moderate": 5}, "TP_exact", True, basis="truth"),
                        depth=0)
        assert _sim_pie_slices(n) == []

    def test_flat_mode_has_same_dominant_colour_and_no_pie_item(self):
        from fillet.gui.tree_graphics import _LayoutNode, _NodeItem, _metric_color
        n = _LayoutNode(_node_data("1", "n", {"TP_exact": 5, "FP_moderate": 5}, "TP_exact", True), depth=0)
        assert _metric_color(n, "simulation_flat").name() == _metric_color(n, "simulation").name()
        flat = _NodeItem(n, 10.0, _metric_color(n, "simulation_flat"), {}, color_by="simulation_flat")
        pie = _NodeItem(n, 10.0, _metric_color(n, "simulation"), {}, color_by="simulation")
        assert flat._sim_slices == [] and len(pie._sim_slices) == 2

    def test_tooltip_lists_called_here_outcomes(self):
        from fillet.gui.tree_graphics import TaxonGraphicsTree, _LayoutNode
        n = _LayoutNode(_node_data("1", "n", {"TP_exact": 1637}, "TP_exact", False), depth=0)
        html = TaxonGraphicsTree._build_tooltip(n)
        assert "Sim. reads called here" in html and "1,637" in html and "exact species" in html

    def test_tooltip_shows_legacy_notice(self):
        from fillet.gui.tree_graphics import TaxonGraphicsTree, _LayoutNode
        n = _LayoutNode({
            "taxid": "1", "name": "n", "rank": "species", "flags": [], "children": [],
            "metrics": {"by_sample": {}, "simulation_category": "pTP", "simulation_colour_basis": "truth"},
        }, depth=0)
        assert "legacy truth-based colouring; re-score to enable called-here colouring" in \
            TaxonGraphicsTree._build_tooltip(n).replace("<br>", " ")      # long lines are wrapped with <br> (1.1.1)

    def test_details_panel_shows_both_blocks(self):
        from fillet.gui.main_window import TaxonDetailPanel
        panel = TaxonDetailPanel()
        m = {
            "by_sample": {}, "simulation_called": {"TP_exact": 1637},
            "simulation_n_simulated": 4230, "simulation_n_TP_exact": 1637, "simulation_n_pTP": 2112,
            "simulation_recall": 0.9, "simulation_divergence": 0.0, "simulation_mean_tas": 0.8,
        }
        panel.show_node({"taxid": "100", "name": "Rangifer tarandus", "rank": "species", "metrics": m})
        labels = panel._field_labels
        assert "Reads called here by outcome" in labels
        assert "  called: exact species" in labels
        assert "Simulated reads" in labels and "pTP (ancestor)" in labels

    def test_details_panel_called_only_node_without_truth_rollup(self):
        from fillet.gui.main_window import TaxonDetailPanel
        panel = TaxonDetailPanel()
        m = {"by_sample": {}, "simulation_called": {"FP_moderate": 3}}
        panel.show_node({"taxid": "5", "name": "x", "rank": "species", "metrics": m})
        assert "Reads called here by outcome" in panel._field_labels
        assert "Simulated reads" not in panel._field_labels
        assert "Recall" not in panel._field_labels

    def test_legend_called_vs_legacy_and_node_categories_only(self):
        from fillet.gui.main_window import ColorLegendPanel
        panel = ColorLegendPanel()
        panel.set_color_mode("simulation")
        txt = panel._text.toPlainText()
        assert "CALLED AT this node" in txt and "pie" in txt
        assert "PCR duplicate" not in txt          # TN has no called node
        panel.set_simulation_legacy_basis(True)
        txt = panel._text.toPlainText()
        assert "legacy truth-based colouring" in txt and "re-score" in txt
        assert "PCR duplicate" in txt              # legacy legend keeps all 8

    def test_offscreen_render_of_a_tree_with_a_pie_node(self):
        from qtpy.QtGui import QImage, QPainter
        from qtpy.QtCore import QRectF
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS
        from fillet.gui.tree_graphics import TaxonGraphicsTree
        mixed = _node_data("200", "Odocoileus virginianus", {"TP_exact": 50, "FP_moderate": 50},
                           "TP_exact", True, hard_reads=100)
        pure = _node_data("100", "Rangifer tarandus", {"TP_exact": 1637}, "TP_exact", False, hard_reads=1637)
        root = {"taxid": "1", "name": "root", "rank": "no rank", "flags": [],
                "metrics": {"hard_reads": 0, "by_sample": {}}, "children": [mixed, pure]}
        tree = TaxonGraphicsTree()
        tree.set_color_by("simulation")
        tree.load_tree(root, ["S1"])
        scene = tree._scene
        items = {it.layout_node.taxid: it for it in scene.items() if hasattr(it, "layout_node")}
        assert len(items["200"]._sim_slices) == 2 and items["100"]._sim_slices == []
        rect = scene.itemsBoundingRect().adjusted(-10, -10, 10, 10)
        img = QImage(max(int(rect.width()), 64), max(int(rect.height()), 64), QImage.Format_ARGB32)
        img.fill(0)
        p = QPainter(img)
        scene.render(p, QRectF(img.rect()), rect)
        p.end()
        seen = {img.pixelColor(x, y).name() for y in range(img.height()) for x in range(img.width())}
        exact = _SIM_CATEGORY_COLORS["TP_exact"].name()
        fp = _SIM_CATEGORY_COLORS["FP_moderate_species"].name()
        assert exact in seen and fp in seen     # the pie's FP slice is really painted


# ── review fixes: probe cost, filter rule, stale cache, backfill guard, ────
# ── gate -> legend, collapsed roll-up ───────────────────────────────────────

class TestReviewFixes:
    def test_availability_probe_never_runs_the_group_by(self, tmp_path):
        rows = _row("100", "100", "TP_exact", 3)
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=3)])
        con = sqlite3.connect(str(p))
        con.execute("DROP TABLE simulation_called_summary")   # legacy: no cache
        con.commit()
        con.close()
        db = ViewerDB(p)
        try:
            seen = []
            db.con.set_trace_callback(seen.append)
            assert db.simulation_called_available() is True
            assert seen and not any("GROUP BY" in s.upper() for s in seen)
            assert any("LIMIT 1" in s.upper() for s in seen)
            # identical answer to the full computation
            assert bool(db.simulation_called_pairs()) is True
        finally:
            db.close()

    def test_availability_probe_false_when_nothing_called(self, tmp_path):
        p = _write(tmp_path, _row("100", "", "TN", 2), [_taxon_row("100", n_TN=2)])
        con = sqlite3.connect(str(p))
        con.execute("DROP TABLE simulation_called_summary")
        con.commit()
        con.close()
        db = ViewerDB(p)
        try:
            assert db.simulation_called_available() is False
            assert db.simulation_called_pairs() is None
        finally:
            db.close()

    def test_reads_called_at_a_filter_removed_taxon_do_not_colour_its_node(self, tmp_path):
        from fillet.viewer_sqlite import write_filter_removals
        rows = (_row("100", "100", "TP_exact", 3) + _row("100", "10", "near_TP", 4)
                + _row("100", "5", "near_TP", 2))
        p = _write(tmp_path, rows, [_taxon_row("100", n_TP_exact=3, n_pTP=6)])
        write_filter_removals(p, [{"sample_id": "S1", "taxid": "10", "filter_name": "min_composite"}])
        m10 = _payload_metrics(p, "10")
        assert m10.get("simulation_category") is None and "simulation_called" not in m10
        assert _payload_metrics(p, "100")["simulation_called"] == {"TP_exact": 3}
        assert _payload_metrics(p, "5")["simulation_called"] == {"pTP": 2}
        db = ViewerDB(p)
        try:
            assert sum(n for *_x, n in db.simulation_called_pairs()) == 9
            assert sum(n for *_x, n in db.simulation_called_pairs(exclude_filtered=True)) == 5
        finally:
            db.close()

    def test_filter_removal_is_per_sample(self, tmp_path):
        from fillet.viewer_sqlite import write_filter_removals
        p = _write(tmp_path, _row("100", "10", "near_TP", 4), [_taxon_row("100", n_pTP=4)])
        write_filter_removals(p, [{"sample_id": "OTHER", "taxid": "10", "filter_name": "x"}])
        assert _payload_metrics(p, "10")["simulation_called"] == {"pTP": 4}

    def test_sample_missing_from_the_cache_falls_back_to_truth(self, tmp_path):
        p = _write(tmp_path, _row("100", "100", "TP_exact", 3), [_taxon_row("100", n_TP_exact=3)])
        write_simulation_results_to_db(
            p, "S2", _row("200", "200", "TP_exact", 2, prefix="q"), [_taxon_row("200", n_TP_exact=2)],
        )
        con = sqlite3.connect(str(p))
        con.execute("DELETE FROM simulation_called_summary WHERE sample_id='S2'")
        con.commit()
        con.close()
        db = ViewerDB(p)
        try:
            pairs = sorted(db.simulation_called_pairs())
            assert ("200", "200", "TP_exact", 2) in pairs and ("100", "100", "TP_exact", 3) in pairs
            assert db.simulation_called_pairs("S2") == [("200", "200", "TP_exact", 2)]
        finally:
            db.close()

    def test_backfill_refuses_a_zip_container_without_touching_it(self, tmp_path):
        p = tmp_path / "z.fillet"
        p.write_bytes(b"PK\x03\x04" + b"\x00" * 64)
        before = p.read_bytes()
        with pytest.raises(ValueError, match="not a raw-SQLite"):
            backfill_simulation_called_summary(p)
        assert p.read_bytes() == before

    def test_gate_toggles_the_legends_legacy_notice(self):
        from types import SimpleNamespace
        from qtpy.QtWidgets import QApplication, QComboBox
        from fillet.gui.main_window import ColorLegendPanel, FilletMainWindow
        QApplication.instance() or QApplication([])
        combo = QComboBox()
        combo.addItem("Sim", "simulation")
        combo.addItem("Sim flat", "simulation_flat")
        legend = ColorLegendPanel()
        legend.set_color_mode("simulation")

        class _Db:
            def __init__(self, has, called):
                self.has, self.called = has, called
            def has_simulation_data(self):
                return self.has
            def simulation_called_available(self):
                return self.called

        ns = SimpleNamespace(_color_by_combo=combo, _legend_panel=legend, _db=_Db(True, False))
        FilletMainWindow._update_simulation_color_mode_gate(ns)
        assert legend._sim_legacy_basis is True
        assert "legacy truth-based colouring" in legend._text.toPlainText()
        ns._db = _Db(True, True)
        FilletMainWindow._update_simulation_color_mode_gate(ns)
        assert legend._sim_legacy_basis is False
        assert "legacy truth-based colouring" not in legend._text.toPlainText()

    def test_collapsed_node_rolls_up_hidden_descendants_called_tallies(self):
        from qtpy.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        from fillet.gui.tree_graphics import _LayoutNode, _metric_color, _sim_pie_slices
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS
        kid_a = _node_data("100", "a", {"TP_exact": 90}, "TP_exact", False)
        kid_b = _node_data("101", "b", {"FP_moderate": 10}, "FP_moderate", False)
        parent = _node_data("10", "g", {"pTP": 0}, None, False, children=[kid_a, kid_b])
        parent["metrics"]["simulation_called"] = {}
        parent["metrics"]["simulation_called_n"] = 0
        n = _LayoutNode(parent, depth=0)
        n.children = [_LayoutNode(kid_a, depth=1), _LayoutNode(kid_b, depth=1)]
        # expanded: direct-only => grey, no pie
        assert n.sim_effective()[0] is None
        assert _metric_color(n, "simulation").name() == _metric_color(
            _LayoutNode(_node_data("9", "x", {}, None, False), depth=0), "simulation").name()
        # collapsed: hidden descendants' called reads colour the node (mixed => pie)
        n.collapsed = True
        cat, spec, called, mixed = n.sim_effective()
        assert cat == "TP_exact" and called == {"TP_exact": 90, "FP_moderate": 10} and mixed is True
        assert len(_sim_pie_slices(n)) == 2
        assert _metric_color(n, "simulation").name() == _SIM_CATEGORY_COLORS["TP_exact"].name()
        # re-expanding restores direct-only (cached roll-up is not mutated)
        n.collapsed = False
        assert n.sim_effective()[0] is None
        # legacy basis never rolls up
        leg = _LayoutNode(_node_data("1", "n", {"TP_exact": 5}, "TP_exact", False, basis="truth"), depth=0)
        leg.children = [_LayoutNode(_node_data("2", "k", {"TP_exact": 7}, "TP_exact", False,
                                               basis="truth"), depth=1)]
        leg.collapsed = True
        assert leg.sim_effective()[2] == {"TP_exact": 5}

    def test_collapsed_off_lineage_node_with_basis_empty_rolls_up_fp_child(self):
        from qtpy.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        from fillet.gui.tree_graphics import _LayoutNode, _metric_color, _sim_pie_slices
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS
        parent = _node_data("77021", "Cylindrospermopsis", {}, None, False, basis="")
        kid = _node_data("77022", "C. raciborskii", {"near_TP": 2899}, "near_TP", False)
        kid_mixed = _node_data("77023", "C. x", {"FP_moderate": 3000}, "FP_moderate", False)
        n = _LayoutNode(parent, depth=0)
        n.children = [_LayoutNode(kid, depth=1)]
        assert n.sim_effective()[0] is None            # expanded: no direct calls
        n.collapsed = True
        cat, _spec, called, mixed = n.sim_effective()
        assert cat == "near_TP" and called == {"near_TP": 2899} and mixed is False
        assert _metric_color(n, "simulation").name() == _SIM_CATEGORY_COLORS["near_TP"].name()
        n.children = [_LayoutNode(kid, depth=1), _LayoutNode(kid_mixed, depth=1)]
        n._cache_sim_subtree = None
        n.__dict__.pop("_cache_sim_subtree")
        assert len(_sim_pie_slices(n)) >= 2
        # a legacy-truth parent with the same child still never rolls up or draws a pie
        leg = _LayoutNode(_node_data("1", "p", {}, None, False, basis="truth"), depth=0)
        leg.children = [_LayoutNode(kid, depth=1)]
        leg.collapsed = True
        assert leg.sim_effective()[2] == {} and _sim_pie_slices(leg) == []
