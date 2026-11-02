"""Tests for supplementary_report.py -- the publication-ready per-taxon table."""

from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import write_viewer_sqlite
from fillet.supplementary_report import (
    SUPPLEMENTARY_REPORT_FIELDS,
    SIMULATION_SUMMARY_FIELDS,
    FIELD_NOTES,
    aggregate_read_stats_by_taxon,
    build_supplementary_rows,
    write_supplementary_report,
    load_read_stats_from_fillet_db,
    load_summaries_from_fillet_db,
    simulation_summary_dict_to_rows,
)


def _ra(taxid, sample_id="s1", pident=95.0, bitscore=100.0, evalue=1e-30, read_id="r1"):
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id, assigned_taxid=taxid,
        assigned_name="", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="",
        best_bitscore=bitscore, best_pident=pident, best_evalue=evalue, best_qcov=1.0,
    )


def _summary(taxid, sample_id="s1", name="Bison bison", rank="species", cum_hard=10):
    return TaxonSummary(
        taxid=taxid, name=name, rank=rank, sample_id=sample_id,
        direct_hard_reads=cum_hard, cumulative_hard_reads=cum_hard,
    )


class TestAggregateReadStatsByTaxon:
    def test_mean_min_max_computed_correctly(self):
        assignments = [
            _ra("9", pident=90.0, bitscore=100.0, evalue=1e-20, read_id="r1"),
            _ra("9", pident=98.0, bitscore=200.0, evalue=1e-40, read_id="r2"),
            _ra("9", pident=94.0, bitscore=150.0, evalue=1e-30, read_id="r3"),
        ]
        stats = aggregate_read_stats_by_taxon(assignments)
        s = stats[("s1", "9")]
        assert s["min_pident"] == 90.0
        assert s["max_pident"] == 98.0
        assert s["mean_pident"] == pytest.approx((90.0 + 98.0 + 94.0) / 3)
        assert s["mean_bitscore"] == pytest.approx((100.0 + 200.0 + 150.0) / 3)
        assert s["mean_evalue"] == pytest.approx((1e-20 + 1e-40 + 1e-30) / 3)
        assert s["n_reads_with_hit_stats"] == 3

    def test_unclassified_reads_excluded(self):
        assignments = [
            _ra("9", pident=90.0, read_id="r1"),
            ReadAssignment(
                read_id="r2", sample_id="s1", assigned_taxid="0",
                assigned_name="unclassified", assigned_rank="no rank",
                posterior=0.0, entropy=0.0, status="unclassified:no_candidate_hits",
                reason="", n_hits_raw=1, n_hits_used=0,
                best_hit_taxid="9", best_hit_name="",
                best_bitscore=500.0, best_pident=99.0, best_evalue=1e-99, best_qcov=None,
            ),
        ]
        stats = aggregate_read_stats_by_taxon(assignments)
        assert ("s1", "0") not in stats
        assert stats[("s1", "9")]["n_reads_with_hit_stats"] == 1

    def test_separate_samples_and_taxa_kept_independent(self):
        assignments = [
            _ra("9", sample_id="s1", pident=90.0, read_id="r1"),
            _ra("9", sample_id="s2", pident=99.0, read_id="r1"),
            _ra("10", sample_id="s1", pident=50.0, read_id="r2"),
        ]
        stats = aggregate_read_stats_by_taxon(assignments)
        assert stats[("s1", "9")]["mean_pident"] == 90.0
        assert stats[("s2", "9")]["mean_pident"] == 99.0
        assert stats[("s1", "10")]["mean_pident"] == 50.0

    def test_empty_input_returns_empty_dict(self):
        assert aggregate_read_stats_by_taxon([]) == {}


class TestBuildSupplementaryRows:
    def test_merges_read_stats_with_summary_fields(self):
        summaries = [_summary("9")]
        read_stats = {("s1", "9"): {
            "mean_pident": 95.0, "min_pident": 90.0, "max_pident": 98.0,
            "mean_bitscore": 150.0, "mean_evalue": 1e-30, "n_reads_with_hit_stats": 3,
        }}
        rows = build_supplementary_rows(summaries, read_stats)
        assert len(rows) == 1
        row = rows[0]
        assert row["taxid"] == "9"
        assert row["direct_hard_reads"] == 10
        assert row["mean_pident"] == 95.0
        assert row["n_reads_with_hit_stats"] == 3

    def test_missing_read_stats_zero_filled_not_a_crash(self):
        # An ancestor-only node (no directly-assigned reads) has no entry in read_stats.
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries, read_stats=None)
        row = rows[0]
        assert row["mean_pident"] == 0.0
        assert row["n_reads_with_hit_stats"] == 0

    def test_root_taxid_zero_excluded(self):
        summaries = [_summary("0", name="unclassified"), _summary("9")]
        rows = build_supplementary_rows(summaries)
        assert len(rows) == 1
        assert rows[0]["taxid"] == "9"

    def test_all_declared_fields_present_on_every_row(self):
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        for field in SUPPLEMENTARY_REPORT_FIELDS:
            assert field in rows[0], f"missing field: {field}"

    def test_damage_breadth_d2_and_peak_source_fields_carried_through(self):
        """Beacon-fix follow-up B-4 (round 2): damage_breadth_d2/
        damage_peak_source_taxid/damage_peak_source_name were computed and
        stored on TaxonSummary from day one but never added to
        _SUMMARY_FIELDS, so they never reached the supplementary report at
        all despite being real, already-computed beacon-fix output."""
        summary = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            direct_hard_reads=10, cumulative_hard_reads=10,
            damage_breadth_d2=2.017,
            damage_peak_source_taxid="9", damage_peak_source_name="Bison bison",
        )
        rows = build_supplementary_rows([summary])
        row = rows[0]
        assert row["damage_breadth_d2"] == pytest.approx(2.017)
        assert row["damage_peak_source_taxid"] == "9"
        assert row["damage_peak_source_name"] == "Bison bison"
        assert "damage_breadth_d2" in FIELD_NOTES
        assert "damage_peak_source_taxid" in FIELD_NOTES
        assert "damage_peak_source_name" in FIELD_NOTES


class TestWriteSupplementaryReport:
    def test_writes_tsv_with_field_note_comments_and_header(self, tmp_path):
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=False)
        tsv_path = Path(written["tsv"])
        assert tsv_path.exists()
        text = tsv_path.read_text()
        lines = text.splitlines()
        comment_lines = [l for l in lines if l.startswith("#")]
        assert len(comment_lines) == len(FIELD_NOTES)
        header_line = [l for l in lines if not l.startswith("#")][0]
        assert header_line.split("\t") == list(SUPPLEMENTARY_REPORT_FIELDS)

    def test_data_row_written_correctly(self, tmp_path):
        summaries = [_summary("9", name="Bison bison")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=False)
        tsv_path = Path(written["tsv"])
        lines = [l for l in tsv_path.read_text().splitlines() if not l.startswith("#")]
        header = lines[0].split("\t")
        data = lines[1].split("\t")
        row = dict(zip(header, data))
        assert row["name"] == "Bison bison"

    def test_xlsx_not_written_when_write_xlsx_false(self, tmp_path):
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=False)
        assert "xlsx" not in written

    def test_xlsx_written_when_openpyxl_available(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        summaries = [_summary("9", name="Bison bison")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=True)
        assert "xlsx" in written
        xlsx_path = Path(written["xlsx"])
        assert xlsx_path.exists()
        wb = openpyxl.load_workbook(str(xlsx_path))
        assert "Supplementary Report" in wb.sheetnames
        assert "Field Notes" in wb.sheetnames
        ws = wb["Supplementary Report"]
        header = [c.value for c in ws[1]]
        assert header == list(SUPPLEMENTARY_REPORT_FIELDS)


class TestSimulationSummaryDictToRows:
    """simulation_summary_dict_to_rows() flattens ViewerDB.simulation_summary()'s
    {taxid: {...}} shape (taxid as the dict KEY, not a field) into row dicts
    with taxid promoted to a real column, matching taxon_summaries_to_rows()'s
    existing shape from a fresh --simulation run."""

    def test_taxid_promoted_to_a_real_column(self):
        sim_summary = {
            "9": {"name": "Bison bison", "n_simulated": 100, "n_TP_exact": 90,
                  "n_near_TP": 5, "n_pTP": 0, "n_FP_moderate": 3, "n_FP_severe": 2,
                  "n_unclassified": 0, "n_TN": 0, "recall": 0.95,
                  "divergence": 0.1, "mean_tas": 0.92},
        }
        rows = simulation_summary_dict_to_rows(sim_summary)
        assert len(rows) == 1
        assert rows[0]["taxid"] == "9"
        assert rows[0]["name"] == "Bison bison"
        assert rows[0]["n_TP_exact"] == 90

    def test_multiple_taxa_produce_multiple_rows(self):
        sim_summary = {
            "9": {"name": "A", "n_simulated": 10},
            "10": {"name": "B", "n_simulated": 20},
        }
        rows = simulation_summary_dict_to_rows(sim_summary)
        assert {r["taxid"] for r in rows} == {"9", "10"}

    def test_empty_dict_gives_empty_list(self):
        assert simulation_summary_dict_to_rows({}) == []

    def test_recall_divergence_mean_tas_formatted_to_match_fresh_run_rows(self):
        """Independent-verification finding (2026-07-15): ViewerDB.simulation_summary()
        returns raw SQLite floats for these 3 fields, but taxon_summaries_to_rows()
        (the fresh-run path) formats them as f"{x:.6g}" strings -- the module's own
        docstring claims rows from either source are interchangeable, which was false
        before this fix (a value like 0.36666666666666664 would render at full
        double precision from a regenerated .fillet file but as "0.366667" from a
        fresh run)."""
        sim_summary = {
            "9": {"name": "A", "n_simulated": 3, "recall": 11 / 30,
                  "divergence": 1 / 3, "mean_tas": 0.9533333333333334},
        }
        rows = simulation_summary_dict_to_rows(sim_summary)
        assert rows[0]["recall"] == f"{11 / 30:.6g}"
        assert rows[0]["divergence"] == f"{1 / 3:.6g}"
        assert rows[0]["mean_tas"] == "0.953333"

    def test_non_numeric_recall_left_untouched(self):
        """Already-formatted strings (e.g. a caller pre-formatting itself)
        must not be reprocessed or raise."""
        sim_summary = {"9": {"name": "A", "recall": "0.95"}}
        rows = simulation_summary_dict_to_rows(sim_summary)
        assert rows[0]["recall"] == "0.95"


class TestWriteSupplementaryReportSimulationSection:
    """write_supplementary_report()'s optional simulation_rows param -- folding
    a Simulation Mode summary section/sheet into the report (Phase B follow-up,
    deferred when Simulation Mode Phase B shipped, see
    feature_simulation_and_benchmark_mode.md)."""

    def _sim_row(self, taxid="9"):
        return {
            "taxid": taxid, "name": "Bison bison", "n_simulated": 100,
            "n_TP_exact": 90, "n_near_TP": 5, "n_pTP": 0, "n_FP_moderate": 3,
            "n_FP_severe": 2, "n_unclassified": 0, "n_TN": 0,
            "recall": 0.95, "divergence": 0.1, "mean_tas": 0.92,
        }

    def test_no_simulation_tsv_written_when_simulation_rows_omitted(self, tmp_path):
        """A non-simulation run must not get an empty simulation file at all --
        matches this project's "absence means not run" convention."""
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=False)
        assert "simulation_tsv" not in written
        assert not (tmp_path / "MySample.supplementary_report_simulation.tsv").exists()

    def test_no_simulation_tsv_written_when_simulation_rows_empty_list(self, tmp_path):
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(
            rows, tmp_path / "MySample", write_xlsx=False, simulation_rows=[],
        )
        assert "simulation_tsv" not in written

    def test_simulation_tsv_written_with_correct_fields_and_data(self, tmp_path):
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(
            rows, tmp_path / "MySample", write_xlsx=False,
            simulation_rows=[self._sim_row()],
        )
        assert "simulation_tsv" in written
        sim_path = Path(written["simulation_tsv"])
        assert sim_path.exists()
        lines = sim_path.read_text().splitlines()
        assert lines[0].split("\t") == list(SIMULATION_SUMMARY_FIELDS)
        data = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        assert data["name"] == "Bison bison"
        assert data["n_TP_exact"] == "90"

    def test_xlsx_gets_simulation_summary_sheet_when_rows_given(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(
            rows, tmp_path / "MySample", write_xlsx=True,
            simulation_rows=[self._sim_row()],
        )
        wb = openpyxl.load_workbook(str(Path(written["xlsx"])))
        assert "Simulation Summary" in wb.sheetnames
        ws = wb["Simulation Summary"]
        header = [c.value for c in ws[1]]
        assert header == list(SIMULATION_SUMMARY_FIELDS)
        data_row = [c.value for c in ws[2]]
        assert data_row[header.index("name")] == "Bison bison"

    def test_xlsx_has_no_simulation_sheet_when_rows_omitted(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        summaries = [_summary("9")]
        rows = build_supplementary_rows(summaries)
        written = write_supplementary_report(rows, tmp_path / "MySample", write_xlsx=True)
        wb = openpyxl.load_workbook(str(Path(written["xlsx"])))
        assert "Simulation Summary" not in wb.sheetnames


def _make_tax() -> Taxonomy:
    lines_nodes = (
        "1\t|\t1\t|\tno rank\t|\n"
        "9\t|\t1\t|\tspecies\t|\n"
    )
    lines_names = (
        "1\t|\tall\t|\t\t|\tscientific name\t|\n"
        "9\t|\tBison bison\t|\t\t|\tscientific name\t|\n"
    )
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        nodes = Path(d) / "nodes.dmp"
        names = Path(d) / "names.dmp"
        nodes.write_text(lines_nodes)
        names.write_text(lines_names)
        return Taxonomy.from_paths(nodes=str(nodes), names=str(names))


class TestLoadFromFilletDb:
    """Round-trip aggregation + summary reconstruction directly from a real
    .fillet SQLite file, exercising the metrics_json rename quirk
    (hard_reads/weighted_reads -> cumulative_hard_reads/cumulative_weighted_reads)
    documented in _METRICS_JSON_RENAMES."""

    def test_load_read_stats_matches_in_memory_aggregation(self, tmp_path):
        tax = _make_tax()
        assignments = [
            _ra("9", pident=90.0, bitscore=100.0, evalue=1e-20, read_id="r1"),
            _ra("9", pident=98.0, bitscore=200.0, evalue=1e-40, read_id="r2"),
        ]
        summaries = [_summary("9", cum_hard=2)]
        db_path = tmp_path / "sample.fillet"
        write_viewer_sqlite(db_path, tax, assignments, summaries)

        expected = aggregate_read_stats_by_taxon(assignments)
        loaded = load_read_stats_from_fillet_db(db_path)
        assert loaded[("s1", "9")]["mean_pident"] == pytest.approx(expected[("s1", "9")]["mean_pident"])
        assert loaded[("s1", "9")]["mean_bitscore"] == pytest.approx(expected[("s1", "9")]["mean_bitscore"])
        assert loaded[("s1", "9")]["mean_evalue"] == pytest.approx(expected[("s1", "9")]["mean_evalue"])
        assert loaded[("s1", "9")]["n_reads_with_hit_stats"] == 2

    def test_load_summaries_reverses_metrics_json_renames(self, tmp_path):
        tax = _make_tax()
        summaries = [_summary("9", cum_hard=42)]
        db_path = tmp_path / "sample.fillet"
        write_viewer_sqlite(db_path, tax, [], summaries)

        loaded = load_summaries_from_fillet_db(db_path)
        assert len(loaded) == 1
        s = loaded[0]
        # metrics_json stores this under the renamed key "hard_reads" --
        # confirm it round-trips back onto the real dataclass field.
        assert s.cumulative_hard_reads == 42
        assert s.taxid == "9"
        assert s.name == "Bison bison"
        assert s.rank == "species"

    def test_load_summaries_end_to_end_into_supplementary_rows(self, tmp_path):
        tax = _make_tax()
        assignments = [_ra("9", pident=95.0, bitscore=150.0, evalue=1e-30, read_id="r1")]
        summaries = [_summary("9", cum_hard=1)]
        db_path = tmp_path / "sample.fillet"
        write_viewer_sqlite(db_path, tax, assignments, summaries)

        loaded_summaries = load_summaries_from_fillet_db(db_path)
        loaded_stats = load_read_stats_from_fillet_db(db_path)
        rows = build_supplementary_rows(loaded_summaries, loaded_stats)
        assert len(rows) == 1
        assert rows[0]["mean_pident"] == pytest.approx(95.0)
        assert rows[0]["cumulative_hard_reads"] == 1
