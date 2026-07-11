"""Tests for supplementary_report.py -- the publication-ready per-taxon table."""

from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxonomy
from fillet.viewer_sqlite import write_viewer_sqlite
from fillet.supplementary_report import (
    SUPPLEMENTARY_REPORT_FIELDS,
    FIELD_NOTES,
    aggregate_read_stats_by_taxon,
    build_supplementary_rows,
    write_supplementary_report,
    load_read_stats_from_fillet_db,
    load_summaries_from_fillet_db,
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
