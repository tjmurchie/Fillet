"""1.1.1 audit tickets SI1-SI3 (Simulation Explorer): the Recall-vs-Divergence axes match the TAS contours, never-aligned
reads are shown, severity bands follow categorize_call, denominators and wording. Each test fails on the 1.1.0 code."""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui import simulation_explorer as sx  # noqa: E402
from fillet.gui.simulation_explorer import (  # noqa: E402
    CrossScenarioPanel, ScorecardPanel, SeverityBreakdownPanel, _severity_tier, _worst_evidence_tier,
)
from fillet.gui import simulation_panel as _sp  # noqa: E402
from fillet.gui.simulation_panel import _COLUMN_TOOLTIPS, SimulationSummaryPanel, aggregate_simulation_summary  # noqa: E402


def _missing(*_a, **_k):
    raise AssertionError("helper does not exist (1.1.0 code)")


# looked up by name so that these tests can also be run against the 1.1.0 code, where they must FAIL (not error on import)
scorecard_summary_text = getattr(sx, "scorecard_summary_text", _missing)
lineage_recall_of = getattr(_sp, "lineage_recall_of", _missing)
from fillet.simulation import (  # noqa: E402
    categorize_call, score_reads, summarize_by_true_taxon, taxon_summaries_to_rows,
)
from fillet.taxonomy import Taxon, Taxonomy  # noqa: E402
from fillet.viewer_sqlite import ViewerDB  # noqa: E402

from test_simulation_explorer import _sim_taxon_row, _write_sim_db  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


_MAX_ROWS = getattr(sx, "_MAX_PAIR_ROWS", 100)


def _tax():
    T = {
        "1": Taxon("1", "1", "no rank", "root"),
        "10": Taxon("10", "1", "phylum", "PhA"),
        "100": Taxon("100", "10", "class", "ClsA1"),
        "f1": Taxon("f1", "100", "clade", "F1"), "f2": Taxon("f2", "f1", "clade", "F2"),
        "f3": Taxon("f3", "f2", "clade", "F3"), "f4": Taxon("f4", "f3", "clade", "F4"),
        "2002": Taxon("2002", "f4", "clade", "CladeX"),
        "20020": Taxon("20020", "2002", "order", "O1"), "20021": Taxon("20021", "2002", "order", "O2"),
        "200200": Taxon("200200", "20020", "family", "Fam1"), "200210": Taxon("200210", "20021", "family", "Fam2"),
        "2002000": Taxon("2002000", "200200", "genus", "G1"), "2002100": Taxon("2002100", "200210", "genus", "G2"),
        "2002001": Taxon("2002001", "2002000", "species", "S1"), "2002101": Taxon("2002101", "2002100", "species", "S2"),
    }
    return Taxonomy(T)


def _points(ax):
    """The taxon scatter: the first PathCollection (the fill_between zone is a PolyCollection)."""
    from matplotlib.collections import PathCollection
    return [c for c in ax.collections if isinstance(c, PathCollection)][0]


class _FakeDB:
    """Just the ViewerDB methods the Scorecard / Severity panels call."""

    def __init__(self, summary, confusion=None, ranks=None):
        self._summary, self._confusion, self._ranks = summary, confusion or [], ranks or {}

    def has_simulation_data(self):
        return True

    def simulation_summary(self, sample_id=None):
        return self._summary

    def simulation_sample_ids(self):
        return []

    def fp_confusion_summary(self, *a, **k):
        return self._confusion

    def lca_ranks_bulk(self, pairs):
        return {p: self._ranks.get(p) for p in pairs}


def _sister_summary():
    """The audit probe: 10 reads of species S1, every one called as the sister species S2 of another order."""
    tx = _tax()
    gt = {f"r{i}": "2002001" for i in range(10)}
    called = {f"r{i}": "2002101" for i in range(10)}
    sm = summarize_by_true_taxon(score_reads(gt, called, tx), tx)
    rows = taxon_summaries_to_rows(sm)
    return {r["taxid"]: {k: (float(v) if k in ("recall", "divergence", "mean_tas") else v) for k, v in r.items()}
            for r in rows}


# ---- SI1 ----------------------------------------------------------------------------------------------------------

class TestSI1RecallDivergence:
    def test_lineage_recall_is_mean_tas_plus_divergence(self):
        row = _sister_summary()["2002001"]
        assert row["recall"] == 1.0                                  # the classification rate (every read got a call)
        assert lineage_recall_of(row) == pytest.approx(row["mean_tas"] + row["divergence"])
        assert lineage_recall_of(row) < 0.9                          # but the calls are wrong

    def test_point_sits_on_its_own_tas_contour(self):
        row = _sister_summary()["2002001"]
        panel = ScorecardPanel()
        panel.set_db(_FakeDB({"2002001": row}), "")
        ax = panel._figs["recall_divergence"].axes[0]
        scatter = _points(ax)
        x, y = scatter.get_offsets()[0]
        assert x == pytest.approx(lineage_recall_of(row))           # was 1.0 (the classification rate)
        assert x - y == pytest.approx(row["mean_tas"])              # the TAS contour through the point is its true TAS
        assert ax.get_xlabel() == "Mean lineage recall"

    def test_mean_recall_in_the_aggregate(self):
        agg = aggregate_simulation_summary(_sister_summary())
        assert agg["mean_recall"] == pytest.approx(agg["mean_tas"] + agg["mean_div"])


# ---- SI2 ----------------------------------------------------------------------------------------------------------

def _with_input(row, n_input=20):
    d = dict(row)
    d.update({"n_input_reads": n_input, "n_never_aligned": n_input - int(d["n_simulated"]),
              "recall_of_input": 0.5, "mean_tas_of_input": 0.2})
    return d


class TestSI2NeverAligned:
    def test_aggregate_carries_the_never_aligned_reads(self):
        agg = aggregate_simulation_summary({"2002001": _with_input(_sister_summary()["2002001"])})
        assert agg["has_input"] and agg["n_input"] == 20 and agg["n_never_aligned"] == 10
        assert agg["recall_of_input"] == pytest.approx(0.5) and agg["mean_tas_of_input"] == pytest.approx(0.2)

    def test_no_input_counts_means_no_never_aligned_claim(self):
        agg = aggregate_simulation_summary(_sister_summary())
        assert not agg["has_input"]
        assert "NEVER ALIGNED" not in scorecard_summary_text(agg)

    def test_scorecard_line_states_never_aligned_reads_and_denominators(self):
        agg = aggregate_simulation_summary({"2002001": _with_input(_sister_summary()["2002001"])})
        text = scorecard_summary_text(agg)
        assert "NEVER ALIGNED 10 of 20 input reads (50.0%)" in text
        assert "aligned, eligible" in text
        assert "TAS of input 0.200" in text
        # same wording as the Analysis Simulation tab / dock rows ("Classification rate of input", "TAS of input")
        assert "Classification rate of input 0.500" in text and "Recall of input" not in text

    def test_scorecard_widget_shows_it_and_rings_the_taxon(self):
        panel = ScorecardPanel()
        panel.set_db(_FakeDB({"2002001": _with_input(_sister_summary()["2002001"])}), "")
        assert "NEVER ALIGNED" in panel._summary_lbl.text()
        ax = panel._figs["recall_divergence"].axes[0]
        assert any(c.get_label().startswith("has never-aligned") for c in ax.collections)

    def test_dock_summary_has_never_aligned_rows(self):
        panel = SimulationSummaryPanel()
        captured = []
        panel._text.setHtml = captured.append
        panel._render({"2002001": _with_input(_sister_summary()["2002001"])})
        assert ">Never aligned<" in captured[0] and ">Classification rate of input<" in captured[0]
        captured.clear()
        panel._render(_sister_summary())
        assert "Never aligned" not in captured[0]


# ---- SI3 ----------------------------------------------------------------------------------------------------------

class TestSI3Severity:
    def test_clade_lca_graded_fp_moderate_is_not_called_severe(self):
        tx = _tax()
        cat, _r, _d, tas = categorize_call("2002001", "2002101", tx)
        assert cat.value == "FP_moderate"                              # LCA is the unranked clade "CladeX"
        assert _severity_tier("clade") == "phylum+ (severe)"           # rank name alone cannot know (old behaviour)
        assert _severity_tier("clade", cat.value) == "family/order/class"
        assert _severity_tier("no rank", "FP_moderate") == "family/order/class"
        assert _severity_tier("phylum", "FP_severe") == "phylum+ (severe)"
        assert _severity_tier(None, "FP_severe") == "no shared rank"

    def test_panel_uses_the_stored_grade(self):
        conf = [{"true_taxid": "a", "called_taxid": "b", "category": "FP_moderate", "n": 7, "true_name": "A",
                 "called_name": "B"},
                {"true_taxid": "a", "called_taxid": "c", "category": "FP_severe", "n": 3, "true_name": "A",
                 "called_name": "C"}]
        db = _FakeDB({}, conf, {("a", "b"): "clade", ("a", "c"): "superkingdom"})
        panel = SeverityBreakdownPanel()
        panel.set_db(db)
        tiers = {p["called_taxid"]: p["tier"] for p in panel._pairs}
        assert tiers == {"b": "family/order/class", "c": "phylum+ (severe)"}

    def test_table_cap_is_disclosed(self):
        conf = [{"true_taxid": "a", "called_taxid": f"c{i}", "category": "FP_severe", "n": 1 + i, "true_name": "A",
                 "called_name": f"C{i}"} for i in range(_MAX_ROWS + 5)]
        panel = SeverityBreakdownPanel()
        panel.set_db(_FakeDB({}, conf, {}))
        assert panel._pairs_table.rowCount() == _MAX_ROWS
        assert f"top {_MAX_ROWS} of {_MAX_ROWS + 5}" in panel._summary_lbl.text()

    def test_near_tp_wording_covers_correct_but_coarser_genus_calls(self):
        tx = _tax()
        # a correct call that stopped at the genus is graded near_TP by categorize_call ...
        assert categorize_call("2002001", "2002000", tx)[0].value == "near_TP"
        # ... so the tooltip must not say "wrong species" only
        tip = _COLUMN_TOOLTIPS["Near TP"]
        assert "stopped at the genus" in tip and "sister" in tip

    def test_fp_fraction_denominator_is_eligible_reads(self):
        # 20 simulated, 10 are TN duplicates, 5 FP -> 5/10, not 5/20
        row = _sim_taxon_row("2", n_simulated=20, n_TN=10, n_FP_moderate=5, n_unclassified=0, n_TP_exact=5,
                             recall=1.0, divergence=0.2, mean_tas=0.5)
        panel = ScorecardPanel()
        panel.set_db(_FakeDB({"2": row}), "")
        ax = panel._figs["recall_vs_fp"].axes[0]
        scatter = _points(ax)
        assert scatter.get_offsets()[0][1] == pytest.approx(0.5)
        assert "aligned, eligible" in ax.get_ylabel()

    def test_cross_scenario_fp_fraction_and_negative_tas(self, tmp_path):
        row = _sim_taxon_row("2", n_simulated=20, n_TN=10, n_FP_moderate=5, n_unclassified=0, n_TP_exact=5,
                             recall=1.0, divergence=0.9, mean_tas=-0.4)
        path = _write_sim_db(tmp_path, taxon_rows=[row])
        db = ViewerDB(path)
        panel = CrossScenarioPanel()
        panel.set_db(db, str(path))
        assert panel._scenarios[0]["agg"]["fp_fraction"] == pytest.approx(0.5)
        assert panel._fig.axes[0].get_ylim()[0] < 0                     # the negative mean TAS is visible (was cut at 0)
        assert panel._table.horizontalHeaderItem(3).toolTip().startswith("Classification rate")

    def test_fp_explorer_evidence_tier_honours_user_t6(self):
        class _Con:
            def execute(self, *a, **k):
                class _R:
                    def fetchall(self_inner):
                        return [{"metrics_json": '{"authenticity_tier": 2}'}]
                return _R()

        class _Db:
            con = _Con()

        assert _worst_evidence_tier(_Db(), "9606") == 2
        assert _worst_evidence_tier(_Db(), "9606", {"9606"}) == 6
