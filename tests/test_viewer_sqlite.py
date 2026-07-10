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

import tempfile
from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB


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


def _assignment(taxid, sid="S1", posterior=0.9, read_id="r1", best_hit_taxid=None):
    return ReadAssignment(
        read_id=read_id, sample_id=sid, assigned_taxid=taxid,
        assigned_name="", assigned_rank="",
        posterior=posterior, entropy=0.1,
        status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=best_hit_taxid if best_hit_taxid is not None else taxid,
        best_hit_name="",
        best_bitscore=300.0, best_pident=95.0, best_qcov=0.9,
        best_subject_id="acc1",
        lca_taxid=taxid, lca_name="",
    )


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
