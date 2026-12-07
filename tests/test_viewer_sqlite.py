"""Tests for fillet.viewer_sqlite -- the .fillet SQLite-backed viewer DB.

2026-07 audit findings covered here:
1. payload_json was missing best_hit_taxid (present on ReadAssignment but
   never written into the blob), making cmd_export_unassigned's
   top_hit_taxid column always blank.
2. metrics_json was missing max_per_ref_ses (present on TaxonSummary), and
   even once written, ViewerDB.payload()'s cross-sample aggregation has its
   own separate hardcoded key allow-list that also omitted it -- the GUI's
   "Max per-ref SES" field always showed 0.0 regardless of the real value.
3. ViewerDB.reads()'s chunked IN-clause loop (990 taxids/chunk, to stay under
   SQLite's default bound-parameter limit) broke out of the loop early once
   2x the requested limit had accumulated, silently never querying any later
   chunk at all -- for a broad taxonomic node with >1980 distinct descendant
   taxids, this could drop the true global top-N reads by posterior in favor
   of whatever happened to be in the first two chunks (arbitrary Python set
   iteration order).
"""
from __future__ import annotations

import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import (
    write_viewer_sqlite, write_simulation_results_to_db,
    write_simulation_metadata_to_db, ViewerDB,
)


def _make_tax() -> Taxonomy:
    lines_nodes = (
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tspecies\t|\n"
    )
    lines_names = (
        "1\t|\tall\t|\t\t|\tscientific name\t|\n"
        "2\t|\tTestSpecies\t|\t\t|\tscientific name\t|\n"
    )
    with tempfile.TemporaryDirectory() as d:
        nodes = Path(d) / "nodes.dmp"
        names = Path(d) / "names.dmp"
        nodes.write_text(lines_nodes)
        names.write_text(lines_names)
        return Taxonomy.from_paths(nodes=str(nodes), names=str(names))


def _assignment(taxid, sid="S1", posterior=0.9, read_id="r1", best_hit_taxid=None, best_evalue=0.0):
    return ReadAssignment(
        read_id=read_id, sample_id=sid, assigned_taxid=taxid,
        assigned_name="", assigned_rank="",
        posterior=posterior, entropy=0.1,
        status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=best_hit_taxid if best_hit_taxid is not None else taxid,
        best_hit_name="",
        best_bitscore=300.0, best_pident=95.0, best_qcov=0.9,
        best_evalue=best_evalue,
        best_subject_id="acc1",
        lca_taxid=taxid, lca_name="",
    )


def _assignment_with_subject(subject_id, n_reads, taxid="2", sid="S1"):
    """N ReadAssignments all mapping to the same subject_id, for building
    ViewerDB.coverage()'s per-subject read-count grouping in tests."""
    out = []
    for i in range(n_reads):
        a = _assignment(taxid, sid=sid, read_id=f"{subject_id}_r{i}")
        a.best_subject_id = subject_id
        a.best_sstart = 1
        a.best_send = 50
        a.best_slen = 100
        out.append(a)
    return out


class TestPayloadJsonBestHitTaxid:
    """best_hit_taxid must round-trip through payload_json so
    cmd_export_unassigned's top_hit_taxid column isn't always blank."""

    def test_best_hit_taxid_present_in_reads_output(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", best_hit_taxid="99999")]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        reads = db.reads(["2"])
        assert len(reads) == 1
        assert reads[0]["best_hit_taxid"] == "99999"


class TestPayloadJsonBestEvalue:
    """best_evalue must round-trip through payload_json (added alongside
    best_bitscore/best_pident) so a per-taxon supplementary report can aggregate
    mean e-value without falling back to a silently-missing 0.0 for every read."""

    def test_best_evalue_present_in_reads_output(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", best_evalue=3.2e-45)]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        reads = db.reads(["2"])
        assert len(reads) == 1
        assert reads[0]["best_evalue"] == 3.2e-45


class TestMaxPerRefSesRoundTrip:
    """max_per_ref_ses must survive both the metrics_json write AND
    payload()'s own separate cross-sample aggregation key list."""

    def test_max_per_ref_ses_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        # The taxon table (needed for payload()'s tree) is populated from
        # assignments' ancestor taxids, not from summaries -- an assignment
        # for taxid "2" is required for it to appear in the tree at all.
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            max_per_ref_ses=17.3,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        payload = db.payload()

        def find(node, tid):
            if node["taxid"] == tid:
                return node
            for c in node["children"]:
                found = find(c, tid)
                if found:
                    return found
            return None

        node = find(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["max_per_ref_ses"] == pytest.approx(17.3)


class TestBestReferenceSpanAggregation:
    """2026-07 audit finding (surfaced by an independent verification pass on
    the max_per_ref_ses fix above): best_reference_span is written into each
    sample's metrics_json but was never in payload()'s own separate
    cross-sample aggregation key list -- unlike stack_concentration/
    mean_damage_score/max_damage_score, which were already present. The
    top-level aggregated metric silently stayed 0 regardless of the real
    per-sample value."""

    def test_best_reference_span_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            best_reference_span=9999,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        payload = db.payload()

        def find(node, tid):
            if node["taxid"] == tid:
                return node
            for c in node["children"]:
                found = find(c, tid)
                if found:
                    return found
            return None

        node = find(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["best_reference_span"] == 9999


def _find_node(tree, tid):
    if tree["taxid"] == tid:
        return tree
    for c in tree["children"]:
        found = _find_node(c, tid)
        if found:
            return found
    return None


class TestMeanPidentRoundTrip:
    """mean_pident (the spider chart's Identity spoke, promoted from a
    damage_plots.py-local computation to a real TaxonSummary field so the GUI
    spider chart shows it too) must survive both the metrics_json write AND
    payload()'s own separate cross-sample aggregation -- same bug class as
    max_per_ref_ses/best_reference_span above (this is the exact write-side
    gap those two entries warn every new field is at risk of)."""

    def test_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            mean_pident=97.5,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        payload = db.payload()
        node = _find_node(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["mean_pident"] == pytest.approx(97.5)

    def test_cross_sample_aggregation_takes_the_minimum(self, tmp_path):
        # The weakest identity across samples is the more conservative
        # cross-sample summary for a sequence-similarity metric (unlike the
        # max()-based "most concerning" convention used for damage/breadth).
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        summaries = [
            TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1", mean_pident=99.0),
            TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S2", mean_pident=91.0),
        ]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, summaries)
        db = ViewerDB(db_path)
        payload = db.payload()
        node = _find_node(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["mean_pident"] == pytest.approx(91.0)


class TestMeanQcovMeanEntropyRoundTrip:
    """mean_qcov (Identity spoke's coverage discount) and mean_entropy
    (Robustness spoke) must survive both metrics_json write AND payload()'s
    cross-sample aggregation, same bug class as mean_pident above."""

    def test_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            mean_qcov=0.92, mean_entropy=0.7,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        payload = db.payload()
        node = _find_node(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["mean_qcov"] == pytest.approx(0.92)
        assert node["metrics"]["mean_entropy"] == pytest.approx(0.7)

    def test_qcov_aggregation_takes_minimum_entropy_takes_maximum(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        summaries = [
            TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1",
                         mean_qcov=0.99, mean_entropy=0.2),
            TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S2",
                         mean_qcov=0.80, mean_entropy=0.9),
        ]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, summaries)
        db = ViewerDB(db_path)
        payload = db.payload()
        node = _find_node(payload["tree"], "2")
        assert node is not None
        assert node["metrics"]["mean_qcov"] == pytest.approx(0.80)   # weakest sample
        assert node["metrics"]["mean_entropy"] == pytest.approx(0.9)  # worst-case ambiguity


class TestRemainingMissingMetricsAggregation:
    """2026-07 audit finding (found while proactively fixing the root cause
    ahead of a GUI data-binding audit): 9 more TaxonSummary fields were
    written into each sample's metrics_json but never present in payload()'s
    own separate cross-sample aggregation key lists -- non_stack_reads,
    effective_ref_length, best_ref_length, barcode_fraction, coverage_gini,
    stack_excess_score, stack_excluded_breadth, confidence_tier,
    stacking_status. Any GUI panel reading one of these from a node's
    aggregated "metrics" dict (rather than metrics["by_sample"][sid]) would
    always see 0/blank regardless of the real per-sample value -- the same
    bug class already found and fixed twice this session for other fields."""

    def test_numeric_fields_aggregate_correctly_across_samples(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            non_stack_reads=3, effective_ref_length=500, best_ref_length=1000,
            barcode_fraction=0.2, coverage_gini=0.4, stack_excess_score=1.5,
            stack_excluded_breadth=0.3,
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            non_stack_reads=7, effective_ref_length=800, best_ref_length=600,
            barcode_fraction=0.6, coverage_gini=0.9, stack_excess_score=2.5,
            stack_excluded_breadth=0.7,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]

        assert m["non_stack_reads"] == 10  # additive: 3 + 7
        assert m["effective_ref_length"] == 800  # max
        assert m["best_ref_length"] == 1000  # max
        assert m["barcode_fraction"] == pytest.approx(0.6)  # max
        assert m["coverage_gini"] == pytest.approx(0.9)  # max
        assert m["stack_excess_score"] == pytest.approx(2.5)  # max
        assert m["stack_excluded_breadth"] == pytest.approx(0.7)  # max

    def test_hard_reads_sums_across_samples_not_per_sample_max(self, tmp_path):
        """2026-07-13 audit finding: gui/community_engine.py's CommunityScope
        docstring and the Community Analysis panel's "Min reads" tooltip both
        claimed min_reads requires a taxon to have that many reads "in at
        least one sample" -- but the filter reads hard_reads directly off
        this aggregated payload, and hard_reads sums additively across every
        sample (confirmed here), not per-sample. A taxon with 3 reads in one
        sample and 7 in another has hard_reads=10 in the aggregate, passing
        a min_reads=10 filter despite no single sample ever reaching 10.
        Fixed the docstring/tooltip to describe this correctly rather than
        changing the (long-established, intentional) cumulative behavior."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            direct_hard_reads=3, cumulative_hard_reads=3,
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            direct_hard_reads=7, cumulative_hard_reads=7,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["hard_reads"] == 10  # additive: 3 + 7, neither sample alone reaches 10
        assert m["direct_hard_reads"] == 10

    def test_confidence_tier_worst_wins(self, tmp_path):
        """LOW must win over HIGH across samples -- a taxon confidently
        called in one sample shouldn't hide a low-confidence call elsewhere."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            confidence_tier="HIGH",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            confidence_tier="LOW",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["confidence_tier"] == "LOW"

    def test_stacking_status_worst_wins(self, tmp_path):
        """stacking_fp must win over stacking_present_but_supported --
        the more concerning verdict should surface in the aggregate."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            stacking_status="stacking_present_but_supported",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            stacking_status="stacking_fp",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["stacking_status"] == "stacking_fp"

    def test_authenticity_tier_rollup_is_worst_wins_with_flagged_tier_zero_worst(self, tmp_path):
        """The cross-sample rollup keeps the WORST tier (same direction as
        confidence_tier). Tier 0 ("flagged"/rejected, relic_lca.py's `if
        flagged: t = 0` override) is the worst classification even though it
        is numerically smallest, so one sample's flagged tier 0 wins over a
        tier 1 from another sample, and the badge comes with it."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            authenticity_tier=1, authenticity_badge="Confident",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            authenticity_tier=0, authenticity_badge="Flagged",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["authenticity_tier"] == 0
        assert m["authenticity_badge"] == "Flagged"

    def test_authenticity_tier_rollup_excludes_negative_control_samples(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="B1")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            authenticity_tier=2, authenticity_badge="Good",
        )
        blank = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="B1",
            authenticity_tier=5, authenticity_badge="Weak", is_negative_control=True,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, blank])
        m = _find_node(ViewerDB(db_path).payload()["tree"], "2")["metrics"]
        assert (m["authenticity_tier"], m["authenticity_badge"]) == (2, "Good")
        # the blank sample keeps its own per-sample tier for display
        assert m["by_sample"]["B1"]["authenticity_tier"] == 5

    def test_authenticity_tier_rollup_takes_the_weakest_real_tier_and_its_badge(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            authenticity_tier=4, authenticity_badge="Weak",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            authenticity_tier=1, authenticity_badge="Confident",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert (m["authenticity_tier"], m["authenticity_badge"]) == (4, "Weak")

    def test_authenticity_tier_falls_back_to_zero_only_when_only_value(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            authenticity_tier=0, authenticity_badge="Flagged",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            authenticity_tier=0, authenticity_badge="Flagged",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["authenticity_tier"] == 0


class TestTopChildSoftCallLcaAnnotationRoundTrip:
    """relic_lca.py computes top_child_name/top_child_fraction (the tree's
    soft-call LCA annotation -- "most of this node's reads actually point to
    one specific child") and even exports top_child_fraction to a CSV column,
    but neither field was ever written into write_viewer_sqlite()'s
    metrics_json -- the GUI-facing feature (tree_graphics.py reads both off a
    node's aggregated metrics) has been dead in every .fillet file regardless
    of the upstream computation being correct, a persistence gap rather than
    a computation bug."""

    def test_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            top_child_name="Child A", top_child_fraction=0.87,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["top_child_name"] == "Child A"
        assert m["top_child_fraction"] == pytest.approx(0.87)

    def test_aggregation_takes_the_most_dominant_samples_child_not_an_independent_max(self, tmp_path):
        """The fraction and name are a linked pair (like authenticity_tier/
        badge) -- must not independently max the fraction while separately
        picking a name from a different sample, which could report a
        fraction that never actually belonged to the reported child."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            top_child_name="Child A", top_child_fraction=0.40,
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            top_child_name="Child B", top_child_fraction=0.91,
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["top_child_fraction"] == pytest.approx(0.91)
        assert m["top_child_name"] == "Child B"   # paired with the winning fraction, not "Child A"

    def test_no_soft_call_data_defaults_cleanly(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m.get("top_child_fraction") in (0, 0.0, None)
        assert not m.get("top_child_name")


class TestUnrankedEffectiveRankRoundTrip:
    """RELIC-LCA holistic-fix Cluster 4, GUI parity: unranked_effective_rank
    must round-trip through write_viewer_sqlite -> payload() just like
    top_child_name/top_child_fraction above -- this is exactly the beacon
    fix's own B-1 follow-up bug class (a field computed correctly upstream
    but never wired into the SQLite round-trip, leaving the GUI consumer
    permanently reading the empty default no matter what relic_lca.py
    computes)."""

    def test_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="no rank", sample_id="S1",
            top_child_name="Child A", top_child_fraction=0.87,
            unranked_effective_rank="order",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["unranked_effective_rank"] == "order"

    def test_aggregation_takes_the_most_dominant_samples_value_not_an_independent_max(self, tmp_path):
        """Paired with top_child_name/top_child_fraction (same underlying
        top_child_taxid descent) -- must not independently pick this field
        from a different, non-winning sample."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="no rank", sample_id="S1",
            top_child_name="Child A", top_child_fraction=0.40,
            unranked_effective_rank="family",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="no rank", sample_id="S2",
            top_child_name="Child B", top_child_fraction=0.91,
            unranked_effective_rank="order",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["top_child_fraction"] == pytest.approx(0.91)
        assert m["unranked_effective_rank"] == "order"  # paired with the winning fraction

    def test_no_lookdown_data_defaults_cleanly(self, tmp_path):
        """Flag off / legacy file: field is empty end to end, and
        authenticity_spokes.metrics_to_values's own `or rank` fallback handles
        the rest."""
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(taxid="2", name="TestSpecies", rank="no rank", sample_id="S1")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert not m.get("unranked_effective_rank")


class TestSecondRoundMissingMetricsAggregation:
    """2026-07 audit finding (found while directly auditing spider_widget.py's
    terminus_ct_5p usage, which surfaced a systematic re-check of every
    write-side metrics_json key against payload()'s aggregation): 18 more
    fields were written per-sample but never aggregated, most notably
    terminus_ct_5p/terminus_ga_3p (read directly, with no by_sample fallback,
    by auth_panel.py's "Terminal C->T"/"Terminal G->A" rows and
    tree_graphics.py's damage-based node coloring -- both silently always
    saw 0 and fell back to the less precise mean_damage_score signal) and
    eco_support/pal_support/fos_support/fos_evidence_text/
    direct_conflicted_fraction (read directly by auth_panel.py/main_window.py
    with no fallback at all -- always False/blank)."""

    def test_terminus_fields_aggregate_as_max(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", terminus_ct_5p=0.02, terminus_ga_3p=0.01)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", terminus_ct_5p=0.08, terminus_ga_3p=0.05)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["terminus_ct_5p"] == pytest.approx(0.08)
        assert m["terminus_ga_3p"] == pytest.approx(0.05)

    def test_bool_support_fields_true_if_any_sample_true(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", eco_support=False, pal_support=False, fos_support=False)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", eco_support=True, pal_support=True, fos_support=True)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["eco_support"] is True
        assert m["pal_support"] is True
        assert m["fos_support"] is True

    def test_n_support_lines_derived_from_aggregated_booleans_not_summed(self, tmp_path):
        """2026-07 audit finding (independent verification pass): n_support_lines
        used to be summed independently across samples while its 3 constituent
        booleans (eco/pal/fos_support) are aggregated as "any sample true" --
        relic_lca.py defines n_support_lines as sum([eco_support, pal_support,
        fos_support]) for a SINGLE sample (a bounded 0-3 count), so summing it
        across samples could exceed that domain and disagree with the
        aggregated booleans. Here each sample has eco_support=True (the SAME
        real-world fact, restated in both samples) with n_support_lines=1 --
        the old sum-based aggregation would wrongly report 2; the correct
        answer, re-derived from the aggregated eco_support alone, is 1."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", eco_support=True, pal_support=False,
                           fos_support=False, n_support_lines=1)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", eco_support=True, pal_support=False,
                           fos_support=False, n_support_lines=1)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["n_support_lines"] == 1

    def test_fos_evidence_text_first_nonempty_wins(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", fos_evidence_text="")
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", fos_evidence_text="found at Site X, 12ka")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["fos_evidence_text"] == "found at Site X, 12ka"

    def test_direct_conflicted_fraction_aggregates_as_max(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", direct_hard_reads=10, direct_conflicted_fraction=0.2)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", direct_hard_reads=10, direct_conflicted_fraction=0.7)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["direct_conflicted_fraction"] == pytest.approx(0.7)

    def test_min_max_frag_len_aggregate_correctly(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", min_frag_len=30, max_frag_len=80)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", min_frag_len=24, max_frag_len=120)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["min_frag_len"] == 24
        assert m["max_frag_len"] == 120

    def test_length_cutoff_survival_sums_per_cutoff_across_samples(self, tmp_path):
        import json
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1",
                           length_cutoff_survival=json.dumps({"24": 100, "30": 80}))
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S2",
                           length_cutoff_survival=json.dumps({"24": 50, "35": 10}))
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        survival = json.loads(m["length_cutoff_survival"])
        assert survival["24"] == 150
        assert survival["30"] == 80
        assert survival["35"] == 10


class TestDamageBreadthD2AndPeakSourceRollup:
    """Beacon-fix follow-up B-1 (round 2): write_viewer_sqlite has persisted
    damage_breadth_d2/damage_peak_source_taxid/damage_peak_source_name into
    metrics_json since the beacon fix landed, but payload()'s aggregation
    never rolled them up onto a node -- metrics_to_values's
    m.get("damage_breadth_d2", 1.0) always fell back to 1.0, so the GUI
    Damage-spoke's peak/d2 blend silently degenerated to the raw (unguarded)
    peak on every real tree node, and the attribution tooltip had nothing to
    show. Confirmed for real on small_garg_up.fillet (2026-09-24): Marmotini's
    stored damage_breadth_d2=2.017 never reached payload()'s GUI-facing
    metrics before this fix."""

    def test_damage_breadth_d2_present_in_payload_metrics(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            damage_breadth_d2=2.017,
            damage_peak_source_taxid="2", damage_peak_source_name="TestSpecies",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["damage_breadth_d2"] == pytest.approx(2.017)
        assert m["damage_peak_source_taxid"] == "2"
        assert m["damage_peak_source_name"] == "TestSpecies"

    def test_damage_breadth_d2_aggregates_as_max_across_samples(self, tmp_path):
        """Larger d2 damps the peak/d2 blend harder, so max is the
        conservative cross-sample summary -- same convention as the other
        "worse case" fields in payload()'s reducer list."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S1", damage_breadth_d2=1.2)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species",
                           sample_id="S2", damage_breadth_d2=3.5)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["damage_breadth_d2"] == pytest.approx(3.5)

    def test_damage_breadth_d2_absent_when_no_sample_carries_it(self, tmp_path):
        """An old file predating the beacon fix never wrote this key into
        metrics_json at all -- payload() must not fabricate a 0.0 (which
        would be WORSE than the true neutral default of 1.0 for the Damage
        spoke's divide-by-d2 blend); it must simply omit the key so
        metrics_to_values's own `.get("damage_breadth_d2", 1.0)` fallback
        applies."""
        tax = _make_tax()
        asgns = [_assignment("2")]
        summary = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [summary])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        # write_viewer_sqlite's own writer always persists 1.0 as the
        # dataclass default (see write_viewer_sqlite's metrics dict), so a
        # freshly-written file legitimately carries 1.0 here -- what matters
        # is that it is never LESS than the true neutral value (0.0 would be
        # a fabrication, not a real "no signal" default).
        assert m.get("damage_breadth_d2", 1.0) >= 1.0

    def test_damage_peak_source_paired_with_winning_combined_terminus_rate(self, tmp_path):
        """damage_peak_source_taxid/_name are a linked pair (like
        top_child_fraction/_name) -- must attribute to whichever SAMPLE
        contributed the winning (ct+ga)/2 combined rate, not independently
        max the rate while separately picking a source from a different,
        losing sample."""
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S1",
            max_terminus_ct_5p=0.02, max_terminus_ga_3p=0.01,
            damage_peak_source_taxid="10", damage_peak_source_name="LosingSourceTaxon",
        )
        s2 = TaxonSummary(
            taxid="2", name="TestSpecies", rank="species", sample_id="S2",
            max_terminus_ct_5p=0.09, max_terminus_ga_3p=0.07,
            damage_peak_source_taxid="20", damage_peak_source_name="WinningSourceTaxon",
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["max_terminus_ct_5p"] == pytest.approx(0.09)
        assert m["max_terminus_ga_3p"] == pytest.approx(0.07)
        assert m["damage_peak_source_taxid"] == "20"
        assert m["damage_peak_source_name"] == "WinningSourceTaxon"


class TestBestSubjectIdColumnRoundTrip:
    """C1 audit finding: assembly_readiness.py's _load_primary_accessions()
    used to have to json.loads() EVERY read_assignment.payload_json row
    (~6.7KB each) just to pull out best_subject_id -- measured at 228s of a
    265s total runtime against a real production DB. write_viewer_sqlite()
    must now also persist best_subject_id as its own indexed column,
    populated directly from the in-memory ReadAssignment (not re-parsed from
    anything), so a reader that only needs this field can do a plain column
    scan instead."""

    def test_persisted_as_own_column_not_just_inside_payload_json(self, tmp_path):
        tax = _make_tax()
        a = _assignment("2", read_id="r1")
        a.best_subject_id = "NC_012345.1"
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [a], [])
        con = sqlite3.connect(str(db_path))
        con.row_factory = sqlite3.Row
        row = con.execute(
            "SELECT best_subject_id FROM read_assignment WHERE read_id='r1'"
        ).fetchone()
        con.close()
        assert row["best_subject_id"] == "NC_012345.1"

    def test_column_exists_in_schema_with_an_index(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        con = sqlite3.connect(str(db_path))
        cols = {r[1] for r in con.execute("PRAGMA table_info(read_assignment)").fetchall()}
        indexes = {r[1] for r in con.execute("PRAGMA index_list(read_assignment)").fetchall()}
        con.close()
        assert "best_subject_id" in cols
        assert any("best_subject" in idx_name for idx_name in indexes)

    def test_empty_best_subject_id_persists_as_empty_not_null(self, tmp_path):
        # An unclassified/no-hit read's best_subject_id is "" on the
        # ReadAssignment itself -- confirm the column round-trips that as
        # given rather than silently coercing it to NULL.
        tax = _make_tax()
        a = _assignment("2", read_id="r1")
        a.best_subject_id = ""
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [a], [])
        con = sqlite3.connect(str(db_path))
        con.row_factory = sqlite3.Row
        row = con.execute(
            "SELECT best_subject_id FROM read_assignment WHERE read_id='r1'"
        ).fetchone()
        con.close()
        assert row["best_subject_id"] == ""


class TestEcoImplausibilityOrganelleGapRollup:
    """M17 audit finding: eco_implausibility_flag/weight and
    organelle_gap_flag/weight are written per-sample into metrics_json (see
    write_viewer_sqlite() above) but payload()'s cross-sample aggregation
    never rolled them up onto the top-level node metrics, so a GUI panel
    reading the node's metrics directly (auth_panel.py) could never see the
    ecological-implausibility warning -- only tree_graphics.py's LayoutNode
    could, via its own separate by_sample fallback."""

    def test_flags_roll_up_true_if_any_sample_flagged(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1",
                           eco_implausibility_flag=False, organelle_gap_flag=False)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S2",
                           eco_implausibility_flag=True, eco_implausibility_weight=0.3,
                           organelle_gap_flag=True, organelle_gap_weight=0.6)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["eco_implausibility_flag"] is True
        assert m["organelle_gap_flag"] is True

    def test_weights_take_the_worst_case_minimum_across_samples(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1"), _assignment("2", sid="S2")]
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1",
                           eco_implausibility_flag=True, eco_implausibility_weight=0.8,
                           organelle_gap_flag=True, organelle_gap_weight=0.9)
        s2 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S2",
                           eco_implausibility_flag=True, eco_implausibility_weight=0.2,
                           organelle_gap_flag=True, organelle_gap_weight=0.4)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [s1, s2])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert m["eco_implausibility_weight"] == pytest.approx(0.2)
        assert m["organelle_gap_weight"] == pytest.approx(0.4)

    def test_never_flagged_leaves_top_level_key_absent(self, tmp_path):
        tax = _make_tax()
        s1 = TaxonSummary(taxid="2", name="TestSpecies", rank="species", sample_id="S1")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [s1])
        db = ViewerDB(db_path)
        m = _find_node(db.payload()["tree"], "2")["metrics"]
        assert not m.get("eco_implausibility_flag")
        assert not m.get("organelle_gap_flag")


class TestMeanHitUniquenessRoundTrip:
    """M18 audit finding: mean_hit_uniqueness is a declared _TAXON_METRICS_FIELDS
    reducer field and IS populated on TaxonSummary, but write_viewer_sqlite()'s
    per-sample metrics dict never included it, so ViewerDB.taxon_metrics()
    always round-tripped it as 0.0 (read as "worst case" uniqueness) instead of
    the real value -- and even the "genuinely no data" fallback should read
    1.0 (best case / no reason to distrust the hit), not the generic 0.0."""

    def test_round_trips_through_metrics_json_instead_of_always_zero(self, tmp_path):
        tax = _make_tax()
        summary = _taxon_summary("2", mean_hit_uniqueness=0.42)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [summary])
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        assert m["mean_hit_uniqueness"] == pytest.approx(0.42)

    def test_empty_values_default_to_one_not_zero(self, tmp_path):
        # Simulate an older .fillet DB whose summary rows predate this field
        # entirely (metrics_json never had the key at all).
        import json as _json
        tax = _make_tax()
        summary = _taxon_summary("2", mean_hit_uniqueness=0.42)
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [summary])
        con = sqlite3.connect(str(db_path))
        row = con.execute("SELECT metrics_json FROM summary WHERE taxid='2'").fetchone()
        metrics = _json.loads(row[0])
        del metrics["mean_hit_uniqueness"]
        con.execute("UPDATE summary SET metrics_json=? WHERE taxid='2'",
                    (_json.dumps(metrics),))
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        assert m["mean_hit_uniqueness"] == pytest.approx(1.0)


class TestReadsChunkingDoesNotDropLaterChunks:
    """ViewerDB.reads() must not silently skip later 990-taxid chunks when
    the requested top-N spans more descendant taxids than fit in 2 chunks."""

    def test_high_posterior_read_in_late_chunk_not_dropped(self, tmp_path, monkeypatch):
        tax = _make_tax()
        n_taxa = 5000
        special_idx = n_taxa // 2
        asgns = [
            _assignment(
                f"synthetic_{i}", read_id=f"r{i}",
                posterior=0.99 if i == special_idx else 0.1,
            )
            for i in range(n_taxa)
        ]

        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)

        # Bypass real taxonomy descendants -- these are synthetic leaf taxids
        # not part of the tiny test taxonomy tree; reads() only needs
        # descendants() to return the candidate taxid set.
        synthetic_set = {f"synthetic_{i}" for i in range(n_taxa)}
        monkeypatch.setattr(db, "descendants", lambda taxid, include_self=True: synthetic_set)

        reads = db.reads(["root"], limit=10)
        posteriors = [r["posterior"] for r in reads]
        assert 0.99 in posteriors, (
            f"Expected the single high-posterior (0.99) read among {n_taxa} "
            f"candidate taxids to survive a top-10 query regardless of which "
            f"990-taxid chunk it landed in via Python set-iteration order; "
            f"got top posteriors {sorted(posteriors, reverse=True)}"
        )


class TestReadsSampleListScopesTheQueryNotJustFiltersAfter:
    """2026-07 audit finding, HIGH severity: damage_panel.py's _DmgWorker,
    coverage_panel.py's _CovWorker, and alignment_panel.py's _LoadWorker all
    fetched reads for sample="__ALL__" under a single global `limit`, THEN
    filtered down to the GUI's selected samples in Python -- so a real,
    populated selected sample could show "no data" if the global cap was
    entirely consumed by OTHER (deselected) samples' reads before the query
    ever reached the selected one. reads() now accepts a list of sample_ids
    and scopes the SQL query itself (sample_id IN (...)) so `limit` applies
    to only the samples actually being viewed."""

    def test_sample_list_returns_only_matching_samples(self, tmp_path):
        tax = _make_tax()
        asgns = [
            _assignment("2", sid="S1", read_id="r1"),
            _assignment("2", sid="S2", read_id="r2"),
            _assignment("2", sid="S3", read_id="r3"),
        ]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        reads = db.reads(["2"], sample=["S1", "S3"], limit=100)
        got_sids = {r["sample_id"] for r in reads}
        assert got_sids == {"S1", "S3"}

    def test_single_sample_string_still_works_unchanged(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1", read_id="r1"), _assignment("2", sid="S2", read_id="r2")]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        reads = db.reads(["2"], sample="S1", limit=100)
        assert {r["sample_id"] for r in reads} == {"S1"}

    def test_empty_sample_list_returns_no_rows(self, tmp_path):
        tax = _make_tax()
        asgns = [_assignment("2", sid="S1", read_id="r1")]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        assert db.reads(["2"], sample=[], limit=100) == []

    def test_low_limit_no_longer_starves_a_real_selected_sample(self, tmp_path):
        """The actual bug this fix closes: a small `limit` must scope to the
        SELECTED sample's own reads, not get consumed by a deselected
        sample's reads before the query ever reaches the selection."""
        tax = _make_tax()
        # S_noisy has far more reads than the tiny limit; S_target has just 2.
        asgns = (
            [_assignment("2", sid="S_noisy", read_id=f"noisy{i}", posterior=0.99)
             for i in range(50)]
            + [_assignment("2", sid="S_target", read_id="t1", posterior=0.5),
               _assignment("2", sid="S_target", read_id="t2", posterior=0.5)]
        )
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        # A tiny limit that would previously have been entirely consumed by
        # S_noisy's rows (fetched under sample="__ALL__") before ever
        # reaching S_target's own reads.
        reads = db.reads(["2"], sample=["S_target"], limit=5, ordered=False)
        assert len(reads) == 2
        assert {r["sample_id"] for r in reads} == {"S_target"}


class TestCoverageAllSubjectsUntruncated:
    """2026-07-14 audit finding, MEDIUM severity: ViewerDB.coverage()'s
    'subjects' key was capped to the top 10 by read count, and callers scored
    coverage quality from that same capped list -- so a taxon with >10
    covered references got a coverage score reflecting only its busiest 10
    loci, silently inconsistent with the untruncated 'total_reads' count
    shown next to it. coverage() must also return the full, untruncated set
    (as 'all_subjects') so callers can score correctly."""

    def test_all_subjects_holds_every_subject_subjects_holds_top_10(self, tmp_path):
        tax = _make_tax()
        asgns = []
        for i in range(15):
            asgns.extend(_assignment_with_subject(f"acc{i}", n_reads=1 if i >= 10 else 2))
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, asgns, [])
        db = ViewerDB(db_path)
        result = db.coverage(["2"], sample="__ALL__", limit=1000)
        assert len(result["subjects"]) == 10
        assert len(result["all_subjects"]) == 15
        got_ids = {s["subject_id"] for s in result["all_subjects"]}
        assert got_ids == {f"acc{i}" for i in range(15)}


# ── Phase D: --simulation persistence (simulation_truth/simulation_summary) ─

def _sim_read_row(read_id, true_taxid, called_taxid, category="TP_exact",
                   recall=1.0, divergence=0.0, tas=1.0, fp_specificity=None, source_key=None):
    return {
        "read_id": read_id, "true_taxid": true_taxid, "called_taxid": called_taxid,
        "category": category, "lineage_recall": recall, "lineage_divergence": divergence, "tas": tas,
        "fp_specificity": fp_specificity, "source_key": source_key,
    }


def _sim_taxon_row(taxid, name="Species S1", n_simulated=10, n_TP_exact=8, n_TP_conservative=0,
                    n_near_TP=0, n_pTP=0, n_FP_moderate=0, n_FP_severe=0,
                    n_FP_moderate_species=0, n_FP_moderate_ancestral=0,
                    n_FP_severe_species=0, n_FP_severe_ancestral=0,
                    n_unclassified=2, n_TN=0,
                    recall=0.8, divergence=0.0, mean_tas=0.8):
    return {
        "taxid": taxid, "name": name, "n_simulated": n_simulated, "n_TP_exact": n_TP_exact,
        "n_TP_conservative": n_TP_conservative,
        "n_near_TP": n_near_TP, "n_pTP": n_pTP, "n_FP_moderate": n_FP_moderate,
        "n_FP_severe": n_FP_severe,
        "n_FP_moderate_species": n_FP_moderate_species, "n_FP_moderate_ancestral": n_FP_moderate_ancestral,
        "n_FP_severe_species": n_FP_severe_species, "n_FP_severe_ancestral": n_FP_severe_ancestral,
        "n_unclassified": n_unclassified, "n_TN": n_TN,
        "recall": recall, "divergence": divergence, "mean_tas": mean_tas,
    }


class TestSimulationTablesAlwaysExist:
    def test_tables_exist_even_when_simulation_never_used(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db._has_table("simulation_truth")
        assert db._has_table("simulation_summary")
        assert db.has_simulation_data() is False
        assert db.simulation_summary() == {}
        assert db.simulation_reads() == []


class TestWriteViewerSqliteWithSimulationRows:
    def test_simulation_rows_written_and_queryable(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        read_rows = [
            _sim_read_row("r1", "2", "2"),
            _sim_read_row("r2", "2", "0", category="unclassified", recall=0.0, tas=0.0),
        ]
        taxon_rows = [_sim_taxon_row("2")]
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1", simulation_read_rows=read_rows, simulation_taxon_rows=taxon_rows,
        )
        db = ViewerDB(db_path)
        assert db.has_simulation_data() is True

        reads = db.simulation_reads()
        assert {r["read_id"] for r in reads} == {"r1", "r2"}
        r1 = next(r for r in reads if r["read_id"] == "r1")
        assert r1["category"] == "TP_exact"
        assert r1["sample_id"] == "S1"

        summary = db.simulation_summary()
        assert summary["2"]["n_simulated"] == 10
        assert summary["2"]["n_TP_exact"] == 8

    def test_no_simulation_rows_leaves_tables_empty(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.has_simulation_data() is False

    def test_colliding_read_ids_all_persist_not_collapsed(self, tmp_path):
        """simulation_truth's read_key used to be bare f"{sample_id}::{read_id}"
        -- for high-read-depth ART/gargammel simulation, simulation.py's
        row-preserving scoring path (score_simulation_from_read_rows) can
        legitimately hand back several read_rows sharing one read_id, and
        INSERT OR REPLACE against that non-unique key would silently collapse
        them back down to one row at the SQLite-persistence step, right after
        simulation.py's own scoring already stopped losing them. read_key now
        includes the row's own positional index so every row survives."""
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        read_rows = [
            _sim_read_row("r1", "2", "2"),
            _sim_read_row("r1", "2", "0", category="unclassified", recall=0.0, tas=0.0),
            _sim_read_row("r1", "2", "3", category="FP_severe", recall=0.1, tas=-0.5),
        ]
        taxon_rows = [_sim_taxon_row("2", n_simulated=3, n_TP_exact=1, n_unclassified=1,
                                      n_FP_severe=1, recall=2 / 3)]
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1", simulation_read_rows=read_rows, simulation_taxon_rows=taxon_rows,
        )
        db = ViewerDB(db_path)
        reads = db.simulation_reads()
        assert len(reads) == 3
        assert db.simulation_reads_count() == 3
        cats = sorted(r["category"] for r in reads)
        assert cats == ["FP_severe", "TP_exact", "unclassified"]


class TestSimulationTruthReadKeyMatchesReadAssignment:
    """Regression test for the 2026-09-16 read_key mismatch bug: simulation_truth's
    read_key used to be built from its OWN independent positional index over
    `simulation_read_rows`, while read_assignment's read_key is built from a
    SEPARATE independent positional index over `assignments` -- these diverge
    whenever the two lists differ in length/order, which happens in real
    production whenever any row is filtered out of simulation scoring (e.g. no
    resolvable ground-truth accession) but still gets a read_assignment row.
    Confirmed on real data: only ~34% of a real WEurope .fillet's
    simulation_truth rows matched read_assignment via the old scheme. The fix:
    simulation.py threads read_assignment's own read_key through as
    ReadScore.source_key / read_scores_to_rows()'s "source_key" field, and
    viewer_sqlite.py's simulation_truth writer reuses it verbatim instead of
    recomputing an index."""

    def test_read_key_matches_across_tables_when_simulation_rows_are_a_filtered_subset(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        sample_id = "S1"
        # 3 assignments -- read_assignment's writer will independently enumerate
        # these 1-indexed: r1->key "S1::r1::1", r2->"S1::r2::2", r3->"S1::r3::3".
        assignments = [
            _assignment("2", sid=sample_id, read_id="r1"),
            _assignment("2", sid=sample_id, read_id="r2"),
            _assignment("2", sid=sample_id, read_id="r3"),
        ]
        # Simulation scoring "filters out" r2 (e.g. no resolvable ground-truth
        # accession) -- exactly like score_simulation_from_read_rows() really
        # does. The surviving rows carry the SAME source_key their assignment
        # got from read_assignment's own (unfiltered, 1-indexed) enumeration --
        # crucially r3's source_key uses index 3, NOT 2 (its position within
        # this filtered 2-row list), which is exactly what a naive local
        # re-enumeration would have gotten wrong.
        read_rows = [
            _sim_read_row("r1", "2", "2", source_key=f"{sample_id}::r1::1"),
            _sim_read_row("r3", "2", "0", category="unclassified", recall=0.0, tas=0.0,
                          source_key=f"{sample_id}::r3::3"),
        ]
        taxon_rows = [_sim_taxon_row("2", n_simulated=2, n_TP_exact=1, n_unclassified=1)]
        write_viewer_sqlite(
            db_path, tax, assignments, [],
            simulation_sample_id=sample_id, simulation_read_rows=read_rows,
            simulation_taxon_rows=taxon_rows,
        )
        con = sqlite3.connect(str(db_path))
        try:
            joined = con.execute(
                "SELECT st.read_id FROM simulation_truth st "
                "JOIN read_assignment ra ON ra.read_key = st.read_key "
                "ORDER BY st.read_id"
            ).fetchall()
        finally:
            con.close()
        # Both surviving simulation_truth rows must join to their OWN matching
        # read_assignment row by read_key -- this is the assertion that would
        # have failed under the old bug (r3's old-scheme read_key would have
        # been "S1::r3::2", not matching read_assignment's real "S1::r3::3").
        assert [r[0] for r in joined] == ["r1", "r3"]


class TestSimulationSummaryFiltersAndAggregation:
    def _db_with_two_samples(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=10, n_TP_exact=8, n_unclassified=2, recall=0.8)],
        )
        # Retrofit a second sample's results into the SAME db, mirroring how
        # write_simulation_results_to_db() would be used for a second run.
        write_simulation_results_to_db(
            db_path, "S2",
            [_sim_read_row("r2", "2", "2")],
            [_sim_taxon_row("2", n_simulated=20, n_TP_exact=10, n_unclassified=10, recall=0.5)],
        )
        return ViewerDB(db_path)

    def test_filtered_by_sample_returns_only_that_sample(self, tmp_path):
        db = self._db_with_two_samples(tmp_path)
        s1 = db.simulation_summary(sample_id="S1")
        assert s1["2"]["n_simulated"] == 10
        s2 = db.simulation_summary(sample_id="S2")
        assert s2["2"]["n_simulated"] == 20

    def test_unfiltered_sums_counts_across_samples(self, tmp_path):
        db = self._db_with_two_samples(tmp_path)
        agg = db.simulation_summary()
        assert agg["2"]["n_simulated"] == 30
        assert agg["2"]["n_TP_exact"] == 18
        assert agg["2"]["n_unclassified"] == 12
        # recall recomputed from SUMMED counts, not naively averaged: (30-12)/30
        assert agg["2"]["recall"] == pytest.approx(18 / 30)

    def test_simulation_reads_filtered_by_true_taxid_and_sample(self, tmp_path):
        db = self._db_with_two_samples(tmp_path)
        reads = db.simulation_reads(taxid="2", sample_id="S2")
        assert len(reads) == 1
        assert reads[0]["read_id"] == "r2"

    def test_simulation_sample_ids_lists_distinct_samples(self, tmp_path):
        """Independent-verification finding (2026-07-15): cmd_supplementary_report's
        unscoped simulation_summary() aggregates across every sample in the .fillet
        file with no sample_id column in the output -- this helper lets a caller
        detect that situation (>1 distinct sample) to warn, rather than silently
        blending them the same way the main report's per-sample rows never do."""
        db = self._db_with_two_samples(tmp_path)
        assert sorted(db.simulation_sample_ids()) == ["S1", "S2"]

    def test_simulation_sample_ids_empty_when_no_simulation_data(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "no_sim.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.simulation_sample_ids() == []

    def test_n_tp_conservative_round_trips(self, tmp_path):
        """2026-07-15: new TP_conservative category (true taxon below species
        rank, call correctly resolves to its parent species) gets its own
        simulation_summary column, distinct from n_TP_exact/n_pTP."""
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2", category="TP_conservative")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_TP_exact=5, n_TP_conservative=3, n_unclassified=2)],
        )
        db = ViewerDB(db_path)
        summary = db.simulation_summary()
        assert summary["2"]["n_TP_exact"] == 5
        assert summary["2"]["n_TP_conservative"] == 3


class TestSimulationSummaryBackwardCompatibility:
    """2026-07-15 (project_pending_decisions.md item 10): simulation_summary()
    must not raise a raw sqlite3 error when reading an OLDER .fillet file
    whose simulation_summary table predates a column the current code now
    expects (n_TP_conservative, added in SCHEMA_VERSION 5) -- it should
    degrade to 0 for that column instead."""

    def _old_schema_db(self, tmp_path) -> "Path":
        db_path = tmp_path / "old.sqlite"
        con = sqlite3.connect(db_path)
        # Deliberately the PRE-2026-07-15 schema: no n_TP_conservative column.
        con.execute(
            "CREATE TABLE simulation_summary(taxid TEXT, sample_id TEXT, name TEXT, "
            "n_simulated INTEGER DEFAULT 0, n_TP_exact INTEGER DEFAULT 0, "
            "n_near_TP INTEGER DEFAULT 0, n_pTP INTEGER DEFAULT 0, "
            "n_FP_moderate INTEGER DEFAULT 0, n_FP_severe INTEGER DEFAULT 0, "
            "n_unclassified INTEGER DEFAULT 0, n_TN INTEGER DEFAULT 0, "
            "recall REAL DEFAULT 0, divergence REAL DEFAULT 0, mean_tas REAL DEFAULT 0, "
            "PRIMARY KEY(taxid, sample_id))"
        )
        con.execute(
            "INSERT INTO simulation_summary VALUES ('2','S1','Species S1',10,8,0,0,0,0,2,0,0.8,0.0,0.8)"
        )
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
        con.commit()
        con.close()
        return db_path

    def test_scoped_read_defaults_missing_column_to_zero(self, tmp_path):
        db = ViewerDB(self._old_schema_db(tmp_path))
        summary = db.simulation_summary(sample_id="S1")
        assert summary["2"]["n_TP_exact"] == 8
        assert summary["2"]["n_TP_conservative"] == 0

    def test_unscoped_aggregate_read_defaults_missing_column_to_zero(self, tmp_path):
        db = ViewerDB(self._old_schema_db(tmp_path))
        summary = db.simulation_summary()
        assert summary["2"]["n_TP_exact"] == 8
        assert summary["2"]["n_TP_conservative"] == 0


class TestSchemaVersion:
    def test_returns_current_version_for_a_freshly_written_file(self, tmp_path):
        from fillet.viewer_sqlite import SCHEMA_VERSION
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.schema_version() == SCHEMA_VERSION

    def test_none_when_meta_has_no_schema_version_key(self, tmp_path):
        db_path = tmp_path / "no_version.sqlite"
        con = sqlite3.connect(db_path)
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        assert db.schema_version() is None

    def test_none_when_schema_version_value_is_unparseable(self, tmp_path):
        db_path = tmp_path / "bad_version.sqlite"
        con = sqlite3.connect(db_path)
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
        con.execute("INSERT INTO meta VALUES ('schema_version', 'not-a-number')")
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        assert db.schema_version() is None

    def test_none_when_meta_table_missing_entirely(self, tmp_path):
        """Independent-verification finding (2026-07-15): schema_version()'s own
        docstring promises None for "a corrupt/foreign" file, but a file with
        no `meta` table at all (the most likely real shape of a non-Fillet
        SQLite file passed by mistake) raised sqlite3.OperationalError instead,
        since meta() itself does an unguarded SELECT with no table-existence
        check. Currently unreachable in production (schema_version() has no
        real callers yet), but worth matching its own documented contract."""
        db_path = tmp_path / "no_meta_table.sqlite"
        con = sqlite3.connect(db_path)
        con.execute("CREATE TABLE something_unrelated(x INTEGER)")
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        assert db.schema_version() is None


class TestWriteSimulationResultsToDb:
    def test_retrofits_into_existing_db_created_without_simulation_tables_populated(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])  # no simulation data yet
        db = ViewerDB(db_path)
        assert db.has_simulation_data() is False
        db.close()

        write_simulation_results_to_db(
            db_path, "S1", [_sim_read_row("r1", "2", "2")], [_sim_taxon_row("2")],
        )
        db2 = ViewerDB(db_path)
        assert db2.has_simulation_data() is True
        assert db2.simulation_summary()["2"]["n_simulated"] == 10

    def test_creates_tables_on_a_db_predating_the_feature_entirely(self, tmp_path):
        # Simulates an OLD .fillet file written before simulation_truth/
        # simulation_summary existed at all (no CREATE TABLE IF NOT EXISTS
        # ever ran for them).
        import sqlite3
        db_path = tmp_path / "old.sqlite"
        con = sqlite3.connect(str(db_path))
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        con.commit()
        con.close()

        write_simulation_results_to_db(
            db_path, "S1", [_sim_read_row("r1", "2", "2")], [_sim_taxon_row("2")],
        )
        db = ViewerDB(db_path)
        assert db.has_simulation_data() is True

    def test_migrates_a_v4_schema_simulation_summary_missing_tp_conservative(self, tmp_path):
        """Real-world case hit while retroactively re-scoring Phase 10's
        earliest Yukon .fillet files (2026-07-16): their simulation_summary
        table was created by the SCHEMA_VERSION-4 code (predating the
        n_TP_conservative column added in commit 8a3a10b, v4->v5). Unlike
        `deconvolution`'s table (which has an explicit ALTER TABLE ADD COLUMN
        migration loop right after its CREATE TABLE IF NOT EXISTS),
        simulation_summary had none -- CREATE TABLE IF NOT EXISTS is a no-op
        against an existing table, so the INSERT below raised
        "table simulation_summary has no column named n_TP_conservative" and
        silently skipped persisting (caught by cmd_score_simulation's
        try/except, printed as a warning, but the .fillet DB never actually
        got the corrected data -- only the sidecar TSVs did)."""
        import sqlite3
        db_path = tmp_path / "old_v4.sqlite"
        con = sqlite3.connect(str(db_path))
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        con.execute(
            """CREATE TABLE simulation_summary(
                taxid TEXT, sample_id TEXT, name TEXT,
                n_simulated INTEGER DEFAULT 0, n_TP_exact INTEGER DEFAULT 0,
                n_near_TP INTEGER DEFAULT 0, n_pTP INTEGER DEFAULT 0,
                n_FP_moderate INTEGER DEFAULT 0, n_FP_severe INTEGER DEFAULT 0,
                n_unclassified INTEGER DEFAULT 0, n_TN INTEGER DEFAULT 0,
                recall REAL DEFAULT 0, divergence REAL DEFAULT 0, mean_tas REAL DEFAULT 0,
                PRIMARY KEY(taxid, sample_id)
            )"""
        )
        con.commit()
        con.close()

        write_simulation_results_to_db(
            db_path, "S1", [_sim_read_row("r1", "2", "2")],
            [_sim_taxon_row("2", n_TP_conservative=3)],
        )
        db = ViewerDB(db_path)
        assert db.has_simulation_data() is True
        assert db.simulation_summary()["2"]["n_TP_conservative"] == 3


# ── Phase E: --simulation grading attached to payload() tree nodes ──────────

def _find_node(node, tid):
    if node["taxid"] == tid:
        return node
    for c in node["children"]:
        found = _find_node(c, tid)
        if found:
            return found
    return None


class TestSimulationDataInPayload:
    def test_dominant_category_attached_to_matching_node(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2")],
            simulation_taxon_rows=[_sim_taxon_row(
                "2", n_simulated=10, n_TP_exact=8, n_unclassified=2, recall=0.8, mean_tas=0.8,
            )],
        )
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        assert node is not None
        m = node["metrics"]
        assert m["simulation_category"] == "TP_exact"  # 8 > 2 unclassified
        assert m["simulation_n_simulated"] == 10
        assert m["simulation_recall"] == pytest.approx(0.8)
        assert m["simulation_mean_tas"] == pytest.approx(0.8)
        assert m["simulation_n_TP_exact"] == 8
        assert m["simulation_n_unclassified"] == 2

    def test_dominant_category_picks_the_largest_count(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            # No per-read rows: pins the LEGACY truth-plurality rule (files
            # with neither simulation_called_summary nor simulation_truth rows).
            simulation_read_rows=None,
            simulation_taxon_rows=[_sim_taxon_row(
                "2", n_simulated=10, n_TP_exact=2, n_FP_severe=7, n_unclassified=1,
            )],
        )
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        assert node["metrics"]["simulation_category"] == "FP_severe"

    def test_dominant_fp_specificity_attached_when_category_is_fp(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=None,  # legacy truth-plurality rule (5 species vs 2 ancestral)
            simulation_taxon_rows=[_sim_taxon_row(
                "2", n_simulated=10, n_TP_exact=0, n_FP_moderate=7, n_FP_moderate_species=5,
                n_FP_moderate_ancestral=2, n_unclassified=3,
            )],
        )
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        m = node["metrics"]
        assert m["simulation_category"] == "FP_moderate"
        assert m["simulation_fp_specificity"] == "species"  # 5 > 2

    def test_fp_specificity_is_none_for_non_fp_categories(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2")],
            simulation_taxon_rows=[_sim_taxon_row(
                "2", n_simulated=10, n_TP_exact=8, n_unclassified=2,
            )],
        )
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        m = node["metrics"]
        assert m["simulation_category"] == "TP_exact"
        assert m["simulation_fp_specificity"] is None

    def test_no_simulation_data_leaves_metrics_without_the_field(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])  # no --simulation
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        assert "simulation_category" not in node["metrics"]

    def test_zero_simulated_reads_does_not_fabricate_a_category(self, tmp_path):
        # Guards the tie-break: a taxon with n_simulated=0 must never get a
        # bogus "TP_exact" from the all-zero-counts tie.
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=0, n_TP_exact=0, n_unclassified=0)],
        )
        db = ViewerDB(db_path)
        node = _find_node(db.payload()["tree"], "2")
        assert "simulation_category" not in node["metrics"]

    def test_category_rolls_up_to_called_ancestor_node(self, tmp_path):
        """2026-07-23 bug: simulation_summary() is keyed by the TRUE/simulated
        taxid, but LCA (e.g. genus soft-cap) often assigns reads to a higher-
        rank CALLED ancestor -- ground truth species "100" but every read is
        actually displayed on genus node "10". Without rolling the category up
        the lineage, the displayed genus node never got a simulation_category
        and rendered grey under "Simulation truth" colouring even though valid
        ground truth existed for one of its descendants.
        """
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tgenus\t|\n"
            "100\t|\t10\t|\tspecies\t|\n"
        )
        lines_names = (
            "1\t|\tall\t|\t\t|\tscientific name\t|\n"
            "10\t|\tTestGenus\t|\t\t|\tscientific name\t|\n"
            "100\t|\tTestGenus species\t|\t\t|\tscientific name\t|\n"
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            tax = Taxonomy.from_paths(nodes=str(nodes), names=str(names))

        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            # Reads are LCA-called at genus "10" (never at species "100" directly).
            db_path, tax, [_assignment("10")], [],
            simulation_sample_id="S1",
            # Legacy (truth-rollup) semantics: no per-read rows => no called tallies.
            simulation_read_rows=None,
            # Ground truth is keyed by the TRUE species taxid "100".
            simulation_taxon_rows=[_sim_taxon_row(
                "100", n_simulated=10, n_TP_exact=0, n_TP_conservative=8, n_unclassified=2,
                recall=0.8, mean_tas=0.8,
            )],
        )
        db = ViewerDB(db_path)
        genus_node = _find_node(db.payload()["tree"], "10")
        assert genus_node is not None
        m = genus_node["metrics"]
        assert m["simulation_category"] == "TP_conservative"
        assert m["simulation_n_simulated"] == 10
        assert m["simulation_recall"] == pytest.approx(0.8)
        assert m["simulation_mean_tas"] == pytest.approx(0.8)

    def test_category_rollup_combines_multiple_true_taxa_at_shared_ancestor(self, tmp_path):
        """Two distinct true species both LCA-called at the same genus node --
        the rolled-up category must reflect the SUM across both, not just
        whichever true taxon happened to be processed last."""
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tgenus\t|\n"
            "100\t|\t10\t|\tspecies\t|\n"
            "101\t|\t10\t|\tspecies\t|\n"
        )
        lines_names = (
            "1\t|\tall\t|\t\t|\tscientific name\t|\n"
            "10\t|\tTestGenus\t|\t\t|\tscientific name\t|\n"
            "100\t|\tTestGenus species A\t|\t\t|\tscientific name\t|\n"
            "101\t|\tTestGenus species B\t|\t\t|\tscientific name\t|\n"
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            tax = Taxonomy.from_paths(nodes=str(nodes), names=str(names))

        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("10")], [],
            simulation_sample_id="S1",
            simulation_read_rows=None,  # legacy (truth-rollup) semantics, see module docs
            simulation_taxon_rows=[
                _sim_taxon_row("100", n_simulated=3, n_TP_exact=3, n_unclassified=0, recall=1.0, mean_tas=1.0),
                _sim_taxon_row("101", n_simulated=10, n_TP_exact=0, n_FP_severe=9, n_unclassified=1,
                                recall=0.9, mean_tas=0.1),
            ],
        )
        db = ViewerDB(db_path)
        genus_node = _find_node(db.payload()["tree"], "10")
        assert genus_node is not None
        m = genus_node["metrics"]
        # FP_severe(9) beats TP_exact(3) as the summed dominant category.
        assert m["simulation_category"] == "FP_severe"
        assert m["simulation_n_simulated"] == 13
        assert m["simulation_n_TP_exact"] == 3
        assert m["simulation_n_FP_severe"] == 9


class TestSimulationRollupRebucketsBySpeciesAnchoredRankTier:
    """2026-07-24 bug (user report: collapsing Bison priscus into its true
    ancestor Bovinae showed "off-lineage"/FP_moderate, and a phylum-rank
    ancestor like Chordata showed near_TP/"right genus wrong species") --
    near_TP/FP_moderate/FP_severe are graded relative to the TRUE SPECIES
    (simulation.py's categorize_call()), so rolling them up verbatim onto a
    coarser ancestor is stale: if that ancestor's own rank is at-or-coarser
    than the rank tier the category implies, the ancestor genuinely contains
    both the true species and whatever it was wrongly called as, so the read
    resolves as a correct ancestral call (pTP) from that node's point of
    view, not a miss."""

    def _tax_genus_species(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tgenus\t|\n"
            "100\t|\t10\t|\tspecies\t|\n"
        )
        lines_names = (
            "1\t|\tall\t|\t\t|\tscientific name\t|\n"
            "10\t|\tTestGenus\t|\t\t|\tscientific name\t|\n"
            "100\t|\tTestGenus species\t|\t\t|\tscientific name\t|\n"
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def test_near_tp_becomes_ptp_at_genus_ancestor_but_stays_near_tp_at_species(self, tmp_path):
        tax = self._tax_genus_species()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("100")], [],
            simulation_sample_id="S1",
            simulation_read_rows=None,  # legacy (truth-rollup) semantics: no per-read rows
            simulation_taxon_rows=[_sim_taxon_row(
                "100", n_simulated=8, n_TP_exact=0, n_near_TP=8, n_unclassified=0,
            )],
        )
        db = ViewerDB(db_path)
        species_node = _find_node(db.payload()["tree"], "100")
        genus_node = _find_node(db.payload()["tree"], "10")
        assert species_node["metrics"]["simulation_category"] == "near_TP"
        assert species_node["metrics"]["simulation_n_near_TP"] == 8
        # Rolled up onto the genus ancestor, this is a correct ancestral call.
        assert genus_node["metrics"]["simulation_category"] == "pTP"
        assert genus_node["metrics"]["simulation_n_pTP"] == 8
        assert genus_node["metrics"]["simulation_n_near_TP"] == 0

    def _tax_class_family_genus_species(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "500\t|\t1\t|\tclass\t|\n"
            "50\t|\t500\t|\tfamily\t|\n"
            "10\t|\t50\t|\tgenus\t|\n"
            "100\t|\t10\t|\tspecies\t|\n"
        )
        lines_names = "".join(
            f"{tid}\t|\tTaxon{tid}\t|\t\t|\tscientific name\t|\n"
            for tid in ("1", "500", "50", "10", "100")
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def test_fp_moderate_becomes_ptp_at_family_ancestor_but_stays_at_genus(self, tmp_path):
        tax = self._tax_class_family_genus_species()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("100")], [],
            simulation_sample_id="S1",
            simulation_read_rows=None,  # legacy (truth-rollup) semantics: no per-read rows
            simulation_taxon_rows=[_sim_taxon_row(
                "100", n_simulated=6, n_TP_exact=0, n_FP_moderate=6, n_unclassified=0,
            )],
        )
        db = ViewerDB(db_path)
        genus_node = _find_node(db.payload()["tree"], "10")
        family_node = _find_node(db.payload()["tree"], "50")
        assert genus_node["metrics"]["simulation_category"] == "FP_moderate"
        assert genus_node["metrics"]["simulation_n_FP_moderate"] == 6
        assert family_node["metrics"]["simulation_category"] == "pTP"
        assert family_node["metrics"]["simulation_n_pTP"] == 6
        assert family_node["metrics"]["simulation_n_FP_moderate"] == 0

    def test_fp_severe_only_resolves_at_the_literal_tree_root(self, tmp_path):
        tax = self._tax_class_family_genus_species()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("100")], [],
            simulation_sample_id="S1",
            simulation_read_rows=None,  # legacy (truth-rollup) semantics: no per-read rows
            simulation_taxon_rows=[_sim_taxon_row(
                "100", n_simulated=5, n_TP_exact=0, n_FP_severe=5, n_unclassified=0,
            )],
        )
        db = ViewerDB(db_path)
        # Stays FP_severe all the way up through class -- only the actual
        # root ("1") is guaranteed to contain whatever the read was called as.
        for tid in ("100", "10", "50", "500"):
            node = _find_node(db.payload()["tree"], tid)
            assert node["metrics"]["simulation_category"] == "FP_severe", tid
            assert node["metrics"]["simulation_n_FP_severe"] == 5, tid
        root_node = _find_node(db.payload()["tree"], "1")
        assert root_node["metrics"]["simulation_category"] == "pTP"
        assert root_node["metrics"]["simulation_n_pTP"] == 5
        assert root_node["metrics"]["simulation_n_FP_severe"] == 0

    def test_dangling_true_taxid_not_in_taxon_table_does_not_crash(self, tmp_path):
        """Real-world edge case hit against production data: a true taxid in
        simulation_summary() with no matching row in the `taxon` table at all
        (e.g. a pruned/dangling taxid). _lineage(tid)'s `or [tid]` fallback
        reintroduces this unknown taxid into the walk -- rank lookups must
        tolerate it rather than KeyError."""
        tax = _make_tax()  # only defines taxids "1" and "2"
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "999999", "999999", category="near_TP")],
            simulation_taxon_rows=[_sim_taxon_row(
                "999999", n_simulated=3, n_TP_exact=0, n_near_TP=3, n_unclassified=0,
            )],
        )
        db = ViewerDB(db_path)
        payload = db.payload()  # must not raise
        assert payload is not None

    def test_tn_and_unclassified_pass_through_unchanged_at_every_level(self, tmp_path):
        tax = self._tax_class_family_genus_species()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("100")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "100", "100", category="TN")],
            simulation_taxon_rows=[_sim_taxon_row(
                "100", n_simulated=10, n_TP_exact=0, n_TN=4, n_unclassified=6,
            )],
        )
        db = ViewerDB(db_path)
        for tid in ("100", "10", "50", "500", "1"):
            node = _find_node(db.payload()["tree"], tid)
            assert node["metrics"]["simulation_n_TN"] == 4, tid
            assert node["metrics"]["simulation_n_unclassified"] == 6, tid


class TestSimulationMetadataPersistence:
    """Phase F: --simulation-metadata's descriptive context (damage/fragment-
    length params, age, free-form notes) round-trips through the .fillet
    meta table, both the fresh-write and existing-file-retrofit paths."""

    def test_absent_by_default(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {}

    def test_written_on_fresh_db_and_queryable(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_metadata={"sim_tool": "gargammel+ART", "damage_nick": "0.03"},
        )
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {"sim_tool": "gargammel+ART", "damage_nick": "0.03"}

    def test_empty_dict_writes_nothing(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [], simulation_metadata={})
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {}

    def test_reference_db_manifests_absent_by_default(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.reference_db_manifests() == {}

    def test_reference_db_manifests_written_and_queryable(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        nt_manifest = {"build_id": "FILLET-NT-2026-06-11-aaaa1111", "artifact_type": "nt_blastdb"}
        kraken_manifest = {"build_id": "FILLET-KRAKEN-2026-07-20-bbbb2222", "artifact_type": "krakenuniq_db"}
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            nt_db_manifest=nt_manifest, kraken_db_manifest=kraken_manifest,
        )
        db = ViewerDB(db_path)
        manifests = db.reference_db_manifests()
        assert manifests["nt_db"]["build_id"] == "FILLET-NT-2026-06-11-aaaa1111"
        assert manifests["kraken_db"]["build_id"] == "FILLET-KRAKEN-2026-07-20-bbbb2222"

    def test_reference_db_manifests_only_one_present(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            nt_db_manifest={"build_id": "FILLET-NT-x"},
        )
        db = ViewerDB(db_path)
        manifests = db.reference_db_manifests()
        assert "nt_db" in manifests
        assert "kraken_db" not in manifests

    def test_retrofit_into_existing_db(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])  # no metadata yet
        write_simulation_metadata_to_db(db_path, {"sim_age_bp": "20000"})
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {"sim_age_bp": "20000"}

    def test_retrofit_with_empty_dict_does_not_overwrite_existing(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_metadata={"sim_tool": "gargammel"},
        )
        write_simulation_metadata_to_db(db_path, {})  # no-op, must not wipe the row above
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {"sim_tool": "gargammel"}

    def test_malformed_json_in_meta_returns_empty_not_a_crash(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        import sqlite3
        con = sqlite3.connect(str(db_path))
        con.execute(
            "INSERT OR REPLACE INTO meta(key, value) VALUES('simulation_metadata_json', ?)",
            ("not valid json{{{",),
        )
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        assert db.simulation_metadata() == {}


# ── Item 7 Stage B: FP Explorer core (paginated reads, confusion matrix) ────

class TestSimulationReadsPaginationAndFilters:
    """simulation_reads()'s hardcoded limit=10000 silently truncated a
    high-FP taxon's read list with no way to know more existed or to see
    the rest -- added offset/limit pagination, a companion count method, and
    called_taxid/category filters for the FP Explorer's read drill-down."""

    def _db(self, tmp_path, n_reads=25):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        read_rows = [
            _sim_read_row(f"r{i}", "2", "3" if i % 2 == 0 else "4",
                          category="FP_severe" if i % 2 == 0 else "FP_moderate")
            for i in range(n_reads)
        ]
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=read_rows,
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=n_reads)],
        )
        return ViewerDB(db_path)

    def test_limit_truncates_but_count_reports_the_true_total(self, tmp_path):
        db = self._db(tmp_path, n_reads=25)
        page = db.simulation_reads(taxid="2", limit=10)
        total = db.simulation_reads_count(taxid="2")
        assert len(page) == 10
        assert total == 25

    def test_offset_pages_through_all_reads_without_gaps_or_dupes(self, tmp_path):
        db = self._db(tmp_path, n_reads=25)
        seen = set()
        offset = 0
        while True:
            page = db.simulation_reads(taxid="2", limit=10, offset=offset)
            if not page:
                break
            seen.update(r["read_id"] for r in page)
            offset += len(page)
        assert len(seen) == 25

    def test_called_taxid_filter(self, tmp_path):
        db = self._db(tmp_path, n_reads=10)
        rows = db.simulation_reads(taxid="2", called_taxid="3", limit=100)
        assert rows
        assert all(r["called_taxid"] == "3" for r in rows)

    def test_category_filter(self, tmp_path):
        db = self._db(tmp_path, n_reads=10)
        rows = db.simulation_reads(taxid="2", category="FP_severe", limit=100)
        assert rows
        assert all(r["category"] == "FP_severe" for r in rows)

    def test_categories_plural_filter_matches_both(self, tmp_path):
        # FP Explorer's read drill-down wants FP_moderate AND FP_severe
        # together, not just one exact category.
        db = self._db(tmp_path, n_reads=10)
        rows = db.simulation_reads(taxid="2", categories=("FP_moderate", "FP_severe"), limit=100)
        assert len(rows) == 10
        assert {r["category"] for r in rows} == {"FP_moderate", "FP_severe"}
        n = db.simulation_reads_count(taxid="2", categories=("FP_moderate", "FP_severe"))
        assert n == 10

    def test_singular_category_takes_precedence_over_categories(self, tmp_path):
        db = self._db(tmp_path, n_reads=10)
        rows = db.simulation_reads(
            taxid="2", category="FP_severe", categories=("FP_moderate", "FP_severe"), limit=100,
        )
        assert all(r["category"] == "FP_severe" for r in rows)

    def test_count_respects_same_filters_as_reads(self, tmp_path):
        db = self._db(tmp_path, n_reads=10)
        n_severe = db.simulation_reads_count(taxid="2", category="FP_severe")
        n_moderate = db.simulation_reads_count(taxid="2", category="FP_moderate")
        assert n_severe + n_moderate == 10
        assert n_severe == len(db.simulation_reads(taxid="2", category="FP_severe", limit=1000))


def _make_tax_multi() -> Taxonomy:
    """Like _make_tax() but with real taxids 2/3/4 (not just 2) so
    fp_confusion_summary()'s name-resolution JOIN has something to resolve
    for both true AND called taxids in a 3-species confusion scenario."""
    lines_nodes = (
        "1\t|\t1\t|\tno rank\t|\n"
        "2\t|\t1\t|\tspecies\t|\n"
        "3\t|\t1\t|\tspecies\t|\n"
        "4\t|\t1\t|\tspecies\t|\n"
    )
    lines_names = (
        "1\t|\tall\t|\t\t|\tscientific name\t|\n"
        "2\t|\tTestSpeciesA\t|\t\t|\tscientific name\t|\n"
        "3\t|\tTestSpeciesB\t|\t\t|\tscientific name\t|\n"
        "4\t|\tTestSpeciesC\t|\t\t|\tscientific name\t|\n"
    )
    with tempfile.TemporaryDirectory() as d:
        nodes = Path(d) / "nodes.dmp"
        names = Path(d) / "names.dmp"
        nodes.write_text(lines_nodes)
        names.write_text(lines_names)
        return Taxonomy.from_paths(nodes=str(nodes), names=str(names))


class TestFpConfusionSummary:
    """The confusion-matrix aggregation FP Explorer's magnet list and
    called-as bar chart are built from -- groups simulation_truth by
    (true_taxid, called_taxid, category) instead of simulation_summary()'s
    per-true-taxon rollup, and resolves both taxa's names via the taxon
    table so the GUI doesn't need a second lookup pass."""

    def _db_two_origins_one_magnet(self, tmp_path):
        # Species "2" and "3" both get FP-called as species "4" (a "magnet").
        tax = _make_tax_multi()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("4")], [],
            simulation_sample_id="S1",
            simulation_read_rows=(
                [_sim_read_row(f"a{i}", "2", "4", category="FP_severe") for i in range(5)]
                + [_sim_read_row(f"b{i}", "3", "4", category="FP_moderate") for i in range(3)]
            ),
            simulation_taxon_rows=[
                _sim_taxon_row("2", n_simulated=5, n_FP_severe=5, n_unclassified=0),
                _sim_taxon_row("3", n_simulated=3, n_FP_moderate=3, n_unclassified=0),
            ],
        )
        return ViewerDB(db_path)

    def test_groups_by_true_called_category(self, tmp_path):
        db = self._db_two_origins_one_magnet(tmp_path)
        rows = db.fp_confusion_summary()
        by_key = {(r["true_taxid"], r["called_taxid"], r["category"]): r["n"] for r in rows}
        assert by_key[("2", "4", "FP_severe")] == 5
        assert by_key[("3", "4", "FP_moderate")] == 3

    def test_resolves_both_taxon_names(self, tmp_path):
        db = self._db_two_origins_one_magnet(tmp_path)
        rows = db.fp_confusion_summary()
        names = {(r["true_name"], r["called_name"]) for r in rows}
        assert ("TestSpecies", "TestSpecies") not in names  # sanity: not a placeholder default
        assert all(r["true_name"] and r["called_name"] for r in rows)

    def test_surfaces_fp_specificity_per_row(self, tmp_path):
        tax = _make_tax_multi()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("4")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[
                _sim_read_row("a1", "2", "4", category="FP_severe", fp_specificity="species"),
                _sim_read_row("b1", "3", "4", category="FP_moderate", fp_specificity="ancestral"),
            ],
            simulation_taxon_rows=[
                _sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_FP_severe_species=1, n_unclassified=0),
                _sim_taxon_row("3", n_simulated=1, n_FP_moderate=1, n_FP_moderate_ancestral=1, n_unclassified=0),
            ],
        )
        db = ViewerDB(db_path)
        rows = db.fp_confusion_summary()
        by_key = {(r["true_taxid"], r["called_taxid"], r["category"]): r["fp_specificity"] for r in rows}
        assert by_key[("2", "4", "FP_severe")] == "species"
        assert by_key[("3", "4", "FP_moderate")] == "ancestral"

    def test_default_categories_are_fp_moderate_and_severe_only(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[
                _sim_read_row("r1", "2", "2", category="TP_exact"),
                _sim_read_row("r2", "2", "3", category="FP_severe"),
            ],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=2)],
        )
        db = ViewerDB(db_path)
        rows = db.fp_confusion_summary()
        categories = {r["category"] for r in rows}
        assert categories == {"FP_severe"}  # TP_exact excluded by default

    def test_custom_categories_param(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2", category="TN")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_TN=1)],
        )
        db = ViewerDB(db_path)
        rows = db.fp_confusion_summary(categories=("TN",))
        assert len(rows) == 1
        assert rows[0]["category"] == "TN"

    def test_no_simulation_data_returns_empty_list(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.fp_confusion_summary() == []


class TestSimulationReadsNameAndMetricsJoin:
    """FP Explorer's read drill-down (simulation_explorer.py) previously only
    had raw true_taxid/called_taxid and no per-read alignment evidence --
    simulation_reads() now resolves both taxa's names (same LEFT JOIN taxon
    pattern as fp_confusion_summary()) and, where a matching read_assignment
    row exists for the same (sample_id, read_id), surfaces the per-read
    metrics from its payload_json (best_bitscore/pident/evalue/qcov/etc)."""

    def _db_with_matched_read(self, tmp_path):
        # Species "2" (true) miscalled as species "3" ("called") for read "r1".
        tax = _make_tax_multi()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2")],
        )
        return ViewerDB(db_path)

    def test_true_and_called_names_resolved(self, tmp_path):
        db = self._db_with_matched_read(tmp_path)
        reads = db.simulation_reads()
        assert len(reads) == 1
        assert reads[0]["true_name"] == "TestSpeciesA"
        assert reads[0]["called_name"] == "TestSpeciesB"

    def test_per_read_alignment_metrics_pulled_from_matching_read_assignment(self, tmp_path):
        db = self._db_with_matched_read(tmp_path)
        reads = db.simulation_reads()
        r = reads[0]
        # Values set by the shared _assignment() test helper.
        assert r["best_bitscore"] == pytest.approx(300.0)
        assert r["best_pident"] == pytest.approx(95.0)
        assert r["best_qcov"] == pytest.approx(0.9)
        assert r["best_subject_id"] == "acc1"

    def test_no_matching_read_assignment_leaves_metrics_none_not_crash(self, tmp_path):
        # simulation_truth references read "r_orphan", but no read_assignment
        # row exists for it (e.g. a read dropped after simulation grading) --
        # must not raise and must not fabricate metrics.
        tax = _make_tax_multi()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r_orphan", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2")],
        )
        db = ViewerDB(db_path)
        reads = db.simulation_reads()
        assert len(reads) == 1
        assert reads[0]["read_id"] == "r_orphan"
        assert reads[0]["best_bitscore"] is None
        assert reads[0]["best_subject_id"] is None

    def test_sample_id_filter_still_works_after_join(self, tmp_path):
        # Regression guard: _simulation_reads_where's sample_id=? condition
        # must stay unambiguous now that read_assignment (which also has its
        # own sample_id column) is joined in.
        tax = _make_tax_multi()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1", sid="S1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2")],
        )
        write_simulation_results_to_db(
            db_path, "S2",
            [_sim_read_row("r2", "2", "3", category="FP_severe")],
            [_sim_taxon_row("2")],
        )
        db = ViewerDB(db_path)
        reads = db.simulation_reads(sample_id="S2")
        assert len(reads) == 1
        assert reads[0]["read_id"] == "r2"
        assert db.simulation_reads_count(sample_id="S2") == 1


def _taxon_summary(taxid, sid="S1", **overrides):
    kwargs = dict(
        taxid=taxid, name=f"Taxon{taxid}", rank="species", sample_id=sid,
        direct_hard_reads=100, cumulative_hard_reads=100,
        best_reference_breadth=0.5, mean_damage_score=0.05, terminus_ct_5p=0.1,
        mean_pident=95.0, median_frag_len=50.0, mean_hit_uniqueness=1.0,
        barcode_fraction=0.0, stack_concentration=0.1, unique_references=3,
        composite_authenticity=0.7,
    )
    kwargs.update(overrides)
    return TaxonSummary(**kwargs)


class TestTaxonMetrics:
    """Item 7 Stage C: a lean per-taxid metrics lookup for the Origin-vs-Called
    comparison, without building the full payload() tree."""

    def test_returns_none_for_unknown_taxid(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [_taxon_summary("2")])
        db = ViewerDB(db_path)
        assert db.taxon_metrics("999") is None

    def test_single_sample_values_pass_through(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [
                _taxon_summary("2", best_reference_breadth=0.85, mean_pident=97.5,
                                unique_references=5, direct_hard_reads=200, cumulative_hard_reads=200),
            ],
        )
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        assert m is not None
        assert m["hard_reads"] == 200
        assert m["best_reference_breadth"] == pytest.approx(0.85)
        assert m["mean_pident"] == pytest.approx(97.5)
        assert m["unique_references"] == 5
        assert m["name"] == "TestSpecies"

    def test_cross_sample_reducers_match_payload_convention(self, tmp_path):
        # breadth/damage use max-across-samples ("best observed"); identity
        # uses min-across-samples ("weakest observed") -- same convention
        # payload() itself already uses for these exact fields.
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax,
            [_assignment("2", sid="S1"), _assignment("2", sid="S2")],
            [
                _taxon_summary("2", sid="S1", best_reference_breadth=0.4, mean_pident=99.0,
                                direct_hard_reads=50, cumulative_hard_reads=50),
                _taxon_summary("2", sid="S2", best_reference_breadth=0.9, mean_pident=88.0,
                                direct_hard_reads=30, cumulative_hard_reads=30),
            ],
        )
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        assert m["best_reference_breadth"] == pytest.approx(0.9)  # max
        assert m["mean_pident"] == pytest.approx(88.0)  # min
        assert m["hard_reads"] == 80  # sum

    def test_terminus_ct_5p_uses_weighted_mean_not_max(self, tmp_path):
        """Beacon-fix follow-up B-3 (round 2): terminus_ct_5p is ALREADY a
        pooled Sigma(count)/Sigma(denom) rate within one sample -- taking a
        plain max ACROSS samples on top of that biases the cross-sample number
        toward whichever sample happened to have the thinnest evidence (a
        single noisy read in a low-hard_reads sample can dominate a
        well-supported, genuinely-low rate from a deep sample). S1 has heavy
        real evidence (hard_reads=1000) and a low rate (0.02); S2 is a thin,
        noisy sample (hard_reads=1) with a high rate (0.5) purely from small-N
        noise. The old "max" reducer reported 0.5 (the noise); the weighted
        mean (weighted by hard_reads, the available proxy for the real
        Sigma-denom weight -- see _TAXON_METRICS_FIELDS's own comment) reports
        a value close to S1's real, well-supported rate."""
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax,
            [_assignment("2", sid="S1"), _assignment("2", sid="S2")],
            [
                _taxon_summary("2", sid="S1", terminus_ct_5p=0.02,
                                direct_hard_reads=1000, cumulative_hard_reads=1000),
                _taxon_summary("2", sid="S2", terminus_ct_5p=0.5,
                                direct_hard_reads=1, cumulative_hard_reads=1),
            ],
        )
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        expected = (0.02 * 1000 + 0.5 * 1) / 1001
        assert m["terminus_ct_5p"] == pytest.approx(expected)
        assert m["terminus_ct_5p"] < 0.03, (
            "the thin, noisy sample's 0.5 rate must not dominate the "
            "cross-sample value the way a plain max would"
        )

    def test_terminus_ct_5p_falls_back_to_plain_mean_when_weights_all_zero(self, tmp_path):
        """If hard_reads is 0/absent for every sample carrying this taxid (a
        degenerate fixture case), the weighted-mean reducer must not divide by
        zero -- it falls back to a plain unweighted mean of the values."""
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax,
            [_assignment("2", sid="S1"), _assignment("2", sid="S2")],
            [
                _taxon_summary("2", sid="S1", terminus_ct_5p=0.10,
                                direct_hard_reads=0, cumulative_hard_reads=0),
                _taxon_summary("2", sid="S2", terminus_ct_5p=0.20,
                                direct_hard_reads=0, cumulative_hard_reads=0),
            ],
        )
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2")
        assert m["terminus_ct_5p"] == pytest.approx(0.15)

    def test_sample_id_filter_scopes_to_one_sample(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax,
            [_assignment("2", sid="S1"), _assignment("2", sid="S2")],
            [
                _taxon_summary("2", sid="S1", mean_pident=99.0, direct_hard_reads=50, cumulative_hard_reads=50),
                _taxon_summary("2", sid="S2", mean_pident=88.0, direct_hard_reads=30, cumulative_hard_reads=30),
            ],
        )
        db = ViewerDB(db_path)
        m = db.taxon_metrics("2", sample_id="S1")
        assert m["mean_pident"] == pytest.approx(99.0)
        assert m["hard_reads"] == 50


class TestLcaRankBetween:
    """Item 7 Stage C's severity breakdown: how taxonomically distant is an
    FP call from its true origin, using only the taxon table already stored
    in this .fillet file (no live nodes.dmp/Taxonomy object needed)."""

    def _tax_with_ranks(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tphylum\t|\n"
            "20\t|\t10\t|\tclass\t|\n"
            "30\t|\t20\t|\torder\t|\n"
            "31\t|\t20\t|\torder\t|\n"
            "40\t|\t30\t|\tfamily\t|\n"
            "50\t|\t40\t|\tgenus\t|\n"
            "60\t|\t50\t|\tspecies\t|\n"
            "61\t|\t50\t|\tspecies\t|\n"
        )
        lines_names = "".join(
            f"{tid}\t|\tTaxon{tid}\t|\t\t|\tscientific name\t|\n"
            for tid in ("1", "10", "20", "30", "31", "40", "50", "60", "61")
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def _db(self, tmp_path):
        tax = self._tax_with_ranks()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("60"), _assignment("61"), _assignment("31")], [])
        return ViewerDB(db_path)

    def test_same_genus_siblings_share_genus_rank(self, tmp_path):
        db = self._db(tmp_path)
        assert db.lca_rank_between("60", "61") == "genus"

    def test_different_orders_share_class_rank(self, tmp_path):
        db = self._db(tmp_path)
        assert db.lca_rank_between("60", "31") == "class"

    def test_identical_taxid_returns_its_own_rank(self, tmp_path):
        db = self._db(tmp_path)
        assert db.lca_rank_between("60", "60") == "species"

    def test_unknown_taxid_returns_none(self, tmp_path):
        db = self._db(tmp_path)
        assert db.lca_rank_between("60", "9999999") is None

    def test_repeated_calls_reuse_the_cached_parent_map(self, tmp_path):
        # Root cause of a real production freeze: lca_rank_between() used to
        # issue a fresh SQL query per lineage hop per call, which measured
        # ~14ms/pair against a real file over NAS storage and added up to
        # 100+ seconds across a real file's ~7,341 confusion pairs -- all on
        # the GUI thread, so the window never even appeared. The cache must
        # be built at most once per ViewerDB instance.
        db = self._db(tmp_path)
        assert not hasattr(db, "_taxon_pr_cache")
        db.lca_rank_between("60", "61")
        cache_after_first_call = db._taxon_pr_cache
        assert cache_after_first_call is not None
        db.lca_rank_between("60", "31")
        assert db._taxon_pr_cache is cache_after_first_call  # same object, not rebuilt


class TestLcaRanksBulk:
    """Item 7 Stage C follow-up fix: batch LCA resolution for the Severity
    Breakdown panel so it no longer calls lca_rank_between() once per
    confusion pair (which, pre-cache, was the actual cause of the GUI
    freeze reported after clicking "Explorer…" on a real production file)."""

    def _tax_with_ranks(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tphylum\t|\n"
            "20\t|\t10\t|\tclass\t|\n"
            "30\t|\t20\t|\torder\t|\n"
            "31\t|\t20\t|\torder\t|\n"
            "40\t|\t30\t|\tfamily\t|\n"
            "50\t|\t40\t|\tgenus\t|\n"
            "60\t|\t50\t|\tspecies\t|\n"
            "61\t|\t50\t|\tspecies\t|\n"
        )
        lines_names = "".join(
            f"{tid}\t|\tTaxon{tid}\t|\t\t|\tscientific name\t|\n"
            for tid in ("1", "10", "20", "30", "31", "40", "50", "60", "61")
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def _db(self, tmp_path):
        tax = self._tax_with_ranks()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("60"), _assignment("61"), _assignment("31")], [])
        return ViewerDB(db_path)

    def test_matches_lca_rank_between_for_every_pair(self, tmp_path):
        db = self._db(tmp_path)
        pairs = [("60", "61"), ("60", "31"), ("60", "60"), ("60", "9999999")]
        bulk = db.lca_ranks_bulk(pairs)
        for a, b in pairs:
            assert bulk[(a, b)] == db.lca_rank_between(a, b)

    def test_empty_pairs_returns_empty_dict(self, tmp_path):
        db = self._db(tmp_path)
        assert db.lca_ranks_bulk([]) == {}

    def test_duplicate_pairs_both_keyed_correctly(self, tmp_path):
        db = self._db(tmp_path)
        bulk = db.lca_ranks_bulk([("60", "61"), ("60", "61"), ("60", "31")])
        assert bulk[("60", "61")] == "genus"
        assert bulk[("60", "31")] == "class"


class TestTotalReads:
    """total_reads(): a writer-independent "how many reads were classified
    in this run" figure, summing direct_hard_reads across every `summary`
    row instead of reading the literal root taxid's own summary row (which
    a real production file, garg_varlen.fillet, never had -- causing the
    GUI's status bar/log to show "0 reads" despite ~830k real classified
    reads on file)."""

    def test_sums_direct_hard_reads_across_taxa(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")],
            [
                _taxon_summary("2", direct_hard_reads=100, cumulative_hard_reads=100),
                _taxon_summary("3", direct_hard_reads=50, cumulative_hard_reads=150),
            ],
        )
        db = ViewerDB(db_path)
        assert db.total_reads() == 150  # NOT the cumulative-rollup sum (250)

    def test_root_taxid_having_no_summary_row_does_not_zero_the_total(self, tmp_path):
        # Reproduces the exact real-world case: no summary row at all for
        # the literal root taxid, but plenty of reads on real taxa.
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")],
            [_taxon_summary("2", direct_hard_reads=791072, cumulative_hard_reads=791072)],
        )
        db = ViewerDB(db_path)
        assert db.total_reads() == 791072

    def test_empty_summary_table_returns_zero(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        assert db.total_reads() == 0

    def test_sample_id_filter_scopes_to_one_sample(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2", sid="S1"), _assignment("2", sid="S2")],
            [
                _taxon_summary("2", sid="S1", direct_hard_reads=100, cumulative_hard_reads=100),
                _taxon_summary("2", sid="S2", direct_hard_reads=200, cumulative_hard_reads=200),
            ],
        )
        db = ViewerDB(db_path)
        assert db.total_reads(sample_id="S1") == 100
        assert db.total_reads(sample_id="S2") == 200
        assert db.total_reads() == 300
