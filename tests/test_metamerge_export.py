"""Tests for MetaMerge-compatible export functions."""

import csv
from pathlib import Path

import pytest

from fillet.config import load_config
from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.taxonomy import Taxon, Taxonomy
from fillet.report import write_megan_wide, write_holi_compat, write_read2tax, write_krona_like, write_metamerge_tables

BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def _make_summary(taxid, name, rank, sample_id, cum_hard=10, cum_weighted=9.0,
                  evidence=8, damage=0.0, flags=""):
    return TaxonSummary(
        taxid=taxid,
        name=name,
        rank=rank,
        sample_id=sample_id,
        direct_hard_reads=cum_hard,
        direct_weighted_reads=cum_weighted,
        cumulative_hard_reads=cum_hard,
        cumulative_weighted_reads=cum_weighted,
        mean_posterior=cum_weighted / max(cum_hard, 1),
        evidence_reads=evidence,
        mean_damage_score=damage,
        max_damage_score=damage,
        flags=flags,
    )


# ---------------------------------------------------------------------------
# write_megan_wide
# ---------------------------------------------------------------------------

class TestMeganWide:
    def test_header_contains_taxon_and_sample_columns(self, tmp_path):
        summaries = [
            _make_summary("9", "Bison bison", "species", "s1"),
            _make_summary("9", "Bison bison", "species", "s2"),
        ]
        write_megan_wide(tmp_path, summaries)
        out = tmp_path / "fillet_megan_counts.tsv"
        assert out.exists()
        with out.open() as fh:
            header = fh.readline().strip().split("\t")
        assert header[:3] == ["tax_id", "tax_name", "tax_rank"]
        assert "s1" in header
        assert "s2" in header

    def test_counts_correct_for_two_samples(self, tmp_path):
        summaries = [
            _make_summary("9", "Bison bison", "species", "s1", cum_hard=15),
            _make_summary("9", "Bison bison", "species", "s2", cum_hard=7),
        ]
        write_megan_wide(tmp_path, summaries)
        with (tmp_path / "fillet_megan_counts.tsv").open() as fh:
            reader = list(csv.DictReader(fh, delimiter="\t"))
        assert len(reader) == 1
        row = reader[0]
        assert row["tax_id"] == "9"
        assert int(row["s1"]) == 15
        assert int(row["s2"]) == 7

    def test_missing_sample_gets_zero(self, tmp_path):
        """Taxon present in s1 but not s2 should have 0 for s2."""
        summaries = [
            _make_summary("9",  "Bison bison",  "species", "s1", cum_hard=5),
            _make_summary("10", "Other species", "species", "s2", cum_hard=3),
        ]
        write_megan_wide(tmp_path, summaries)
        with (tmp_path / "fillet_megan_counts.tsv").open() as fh:
            reader = {r["tax_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        assert int(reader["9"]["s2"]) == 0
        assert int(reader["10"]["s1"]) == 0

    def test_unclassified_taxid_zero_excluded(self, tmp_path):
        summaries = [
            _make_summary("0", "unclassified", "no rank", "s1", cum_hard=5),
            _make_summary("9", "Bison bison",  "species", "s1", cum_hard=3),
        ]
        write_megan_wide(tmp_path, summaries)
        with (tmp_path / "fillet_megan_counts.tsv").open() as fh:
            reader = list(csv.DictReader(fh, delimiter="\t"))
        taxids = [r["tax_id"] for r in reader]
        assert "0" not in taxids
        assert "9" in taxids

    def test_empty_summaries_produces_no_file(self, tmp_path):
        """write_megan_wide should not create a file if there are no taxon rows."""
        write_megan_wide(tmp_path, [])
        assert not (tmp_path / "fillet_megan_counts.tsv").exists()

    def test_multiple_taxa_multiple_samples(self, tmp_path):
        summaries = [
            _make_summary("9",  "Bison bison",  "species", "s1", cum_hard=10),
            _make_summary("9",  "Bison bison",  "species", "s2", cum_hard=2),
            _make_summary("10", "Bos taurus",   "species", "s1", cum_hard=4),
            _make_summary("10", "Bos taurus",   "species", "s2", cum_hard=6),
        ]
        write_megan_wide(tmp_path, summaries)
        with (tmp_path / "fillet_megan_counts.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 2
        by_tax = {r["tax_id"]: r for r in rows}
        assert int(by_tax["9"]["s1"]) == 10
        assert int(by_tax["10"]["s2"]) == 6


# ---------------------------------------------------------------------------
# write_holi_compat
# ---------------------------------------------------------------------------

class TestHoliCompat:
    def test_header_matches_metadmg_required_columns(self, tmp_path):
        summaries = [_make_summary("9", "Bison bison", "species", "s1")]
        write_holi_compat(tmp_path, summaries)
        out = tmp_path / "fillet_damage.csv"
        assert out.exists()
        with out.open() as fh:
            header = fh.readline().strip().split(",")
        required = ["sample", "tax_id", "tax_name", "tax_rank", "tax_path",
                    "N_reads", "N_alignments", "damage", "significance", "rho_Ac", "MAP_valid"]
        for col in required:
            assert col in header, f"Missing column: {col}"

    def test_values_populated_correctly(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1",
                          cum_hard=20, evidence=15, damage=0.12)
        write_holi_compat(tmp_path, [s])
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        assert row["sample"] == "s1"
        assert row["tax_id"] == "9"
        assert int(row["N_reads"]) == 20
        assert int(row["N_alignments"]) == 15
        assert float(row["damage"]) == pytest.approx(0.12)
        # W23: MAP_valid = the significance-gated damage peak is non-zero (damage > 0 alone is not
        # validity); this summary carries no peak, so it is False
        assert row["MAP_valid"] == "False"

    def test_map_valid_true_when_gated_peak_nonzero(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1", cum_hard=20, evidence=15, damage=0.12)
        s.max_terminus_ct_5p = 0.19
        write_holi_compat(tmp_path, [s])
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        assert row["MAP_valid"] == "True"

    def test_no_damage_map_valid_false(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1", damage=0.0)
        write_holi_compat(tmp_path, [s])
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        assert row["MAP_valid"] == "False"

    def test_unclassified_excluded(self, tmp_path):
        summaries = [
            _make_summary("0", "unclassified", "no rank", "s1"),
            _make_summary("9", "Bison bison",  "species", "s1"),
        ]
        write_holi_compat(tmp_path, summaries)
        with (tmp_path / "fillet_damage.csv").open() as fh:
            rows = list(csv.DictReader(fh))
        assert all(r["tax_id"] != "0" for r in rows)
        assert len(rows) == 1

    def test_taxonomy_populates_tax_path(self, tmp_path):
        tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
        summaries = [_make_summary("9", "Bison bison", "species", "s1")]
        write_holi_compat(tmp_path, summaries, taxonomy=tax)
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        # Lineage path should be non-empty and contain the taxon name
        assert row["tax_path"] != ""
        assert "Bison bison" in row["tax_path"]

    def test_without_taxonomy_tax_path_empty(self, tmp_path):
        summaries = [_make_summary("9", "Bison bison", "species", "s1")]
        write_holi_compat(tmp_path, summaries, taxonomy=None)
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        assert row["tax_path"] == ""

    def test_significance_and_rho_ac_are_empty_without_counts(self, tmp_path):
        """W23: no stored terminal counts -> significance not measurable (empty), rho_Ac never computed (empty);
        they used to be constant 0.0."""
        summaries = [_make_summary("9", "Bison bison", "species", "s1", damage=0.3)]
        write_holi_compat(tmp_path, summaries)
        with (tmp_path / "fillet_damage.csv").open() as fh:
            row = list(csv.DictReader(fh))[0]
        assert row["significance"] == ""
        assert row["rho_Ac"] == ""


# ---------------------------------------------------------------------------
# write_read2tax
# ---------------------------------------------------------------------------

def _make_read(read_id, taxid, name, rank, sample_id="s1", posterior=1.0, status="assigned"):
    return ReadAssignment(
        read_id=read_id,
        sample_id=sample_id,
        assigned_taxid=taxid,
        assigned_name=name,
        assigned_rank=rank,
        posterior=posterior,
        entropy=0.0,
        status=status,
        reason="",
        n_hits_raw=1,
        n_hits_used=1,
        best_hit_taxid=taxid,
        best_hit_name=name,
        best_bitscore=100.0,
        best_pident=99.0,
        best_qcov=1.0,
    )


class TestRead2Tax:
    def test_header_contains_required_columns(self, tmp_path):
        write_read2tax(tmp_path, [_make_read("r1", "9", "Bison bison", "species")])
        with (tmp_path / "fillet_read2tax.tsv").open() as fh:
            header = fh.readline().strip().split("\t")
        for col in ["read_id", "sample_id", "taxid", "scientific_name", "rank", "posterior", "status"]:
            assert col in header, f"Missing column: {col}"

    def test_classified_reads_are_written(self, tmp_path):
        reads = [
            _make_read("r1", "9",  "Bison bison", "species", posterior=0.9),
            _make_read("r2", "10", "Bos taurus",  "species", posterior=0.7),
        ]
        write_read2tax(tmp_path, reads)
        with (tmp_path / "fillet_read2tax.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 2
        assert rows[0]["read_id"] == "r1"
        assert rows[0]["taxid"] == "9"
        assert float(rows[0]["posterior"]) == pytest.approx(0.9)

    def test_unclassified_taxid_zero_excluded(self, tmp_path):
        reads = [
            _make_read("r1", "0", "unclassified", "no rank"),
            _make_read("r2", "9", "Bison bison",  "species"),
        ]
        write_read2tax(tmp_path, reads)
        with (tmp_path / "fillet_read2tax.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 1
        assert rows[0]["read_id"] == "r2"

    def test_posterior_written_with_precision(self, tmp_path):
        write_read2tax(tmp_path, [_make_read("r1", "9", "Bison bison", "species", posterior=0.123456789)])
        with (tmp_path / "fillet_read2tax.tsv").open() as fh:
            row = list(csv.DictReader(fh, delimiter="\t"))[0]
        assert float(row["posterior"]) == pytest.approx(0.123457, rel=1e-4)

    def test_empty_assignments_writes_header_only(self, tmp_path):
        write_read2tax(tmp_path, [])
        out = tmp_path / "fillet_read2tax.tsv"
        assert out.exists()
        with out.open() as fh:
            lines = fh.readlines()
        assert len(lines) == 1  # header only

    def test_creates_nonexistent_outdir(self, tmp_path):
        """write_read2tax must create outdir itself, matching its siblings
        (write_metamerge_tables/write_megan_wide/write_holi_compat) -- it used
        to assume the directory already existed and crashed with
        FileNotFoundError when called standalone against a fresh path."""
        outdir = tmp_path / "fresh" / "nested"
        assert not outdir.exists()
        write_read2tax(outdir, [_make_read("r1", "9", "Bison bison", "species")])
        assert (outdir / "fillet_read2tax.tsv").exists()


# ---------------------------------------------------------------------------
# write_krona_like
# ---------------------------------------------------------------------------

def _make_krona_taxonomy():
    taxa = {
        "1":    Taxon("1",    "1",   "no rank",      "root"),
        "2":    Taxon("2",    "1",   "superkingdom", "Bacteria"),
        "1224": Taxon("1224", "2",   "phylum",       "Proteobacteria"),
        "9":    Taxon("9",    "1224","species",       "Bison bison"),
        "10":   Taxon("10",   "1224","species",       "Bos taurus"),
    }
    return Taxonomy(taxa)


class TestKronaLike:
    def test_header_contains_required_columns(self, tmp_path):
        tax = _make_krona_taxonomy()
        write_krona_like(tmp_path, [_make_read("r1", "9", "Bison bison", "species")], tax)
        with (tmp_path / "fillet_lineage_counts.tsv").open() as fh:
            header = fh.readline().strip().split("\t")
        assert header == ["sample_id", "weighted_reads", "lineage"]

    def test_aggregates_by_lineage(self, tmp_path):
        tax = _make_krona_taxonomy()
        reads = [
            _make_read("r1", "9", "Bison bison", "species", posterior=0.8),
            _make_read("r2", "9", "Bison bison", "species", posterior=0.6),
        ]
        write_krona_like(tmp_path, reads, tax)
        with (tmp_path / "fillet_lineage_counts.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 1
        assert float(rows[0]["weighted_reads"]) == pytest.approx(1.4)

    def test_unclassified_excluded(self, tmp_path):
        tax = _make_krona_taxonomy()
        reads = [
            _make_read("r1", "0", "unclassified", "no rank"),
            _make_read("r2", "9", "Bison bison",  "species"),
        ]
        write_krona_like(tmp_path, reads, tax)
        with (tmp_path / "fillet_lineage_counts.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 1

    def test_lineage_contains_ancestor_names(self, tmp_path):
        tax = _make_krona_taxonomy()
        write_krona_like(tmp_path, [_make_read("r1", "9", "Bison bison", "species")], tax)
        with (tmp_path / "fillet_lineage_counts.tsv").open() as fh:
            row = list(csv.DictReader(fh, delimiter="\t"))[0]
        assert "Bison bison" in row["lineage"]
        assert "Proteobacteria" in row["lineage"]

    def test_multiple_samples_written_separately(self, tmp_path):
        tax = _make_krona_taxonomy()
        reads = [
            _make_read("r1", "9",  "Bison bison", "species", sample_id="s1", posterior=1.0),
            _make_read("r2", "10", "Bos taurus",  "species", sample_id="s2", posterior=1.0),
        ]
        write_krona_like(tmp_path, reads, tax)
        with (tmp_path / "fillet_lineage_counts.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        samples = {r["sample_id"] for r in rows}
        assert samples == {"s1", "s2"}

    def test_creates_nonexistent_outdir(self, tmp_path):
        """write_krona_like must create outdir itself, matching its siblings
        (write_metamerge_tables/write_megan_wide/write_holi_compat) -- it used
        to assume the directory already existed and crashed with
        FileNotFoundError when called standalone against a fresh path."""
        tax = _make_krona_taxonomy()
        outdir = tmp_path / "fresh" / "nested"
        assert not outdir.exists()
        write_krona_like(outdir, [_make_read("r1", "9", "Bison bison", "species")], tax)
        assert (outdir / "fillet_lineage_counts.tsv").exists()


# ---------------------------------------------------------------------------
# write_metamerge_tables
# ---------------------------------------------------------------------------

class TestWriteMetamergeTables:
    def test_creates_output_file(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1")
        write_metamerge_tables(tmp_path, [s])
        assert (tmp_path / "fillet_metamerge_input.tsv").exists()

    def test_header_contains_required_columns(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1")
        write_metamerge_tables(tmp_path, [s])
        with (tmp_path / "fillet_metamerge_input.tsv").open() as fh:
            header = fh.readline().strip().split("\t")
        for col in ("sample_id", "taxid", "name", "cumulative_weighted_reads", "blank_fraction", "flags"):
            assert col in header, f"Missing column: {col}"

    def test_values_written_correctly(self, tmp_path):
        s = _make_summary("9", "Bison bison", "species", "s1", cum_hard=5, cum_weighted=4.5)
        write_metamerge_tables(tmp_path, [s])
        with (tmp_path / "fillet_metamerge_input.tsv").open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(rows) == 1
        assert rows[0]["taxid"] == "9"
        assert rows[0]["name"] == "Bison bison"
        assert float(rows[0]["cumulative_weighted_reads"]) == pytest.approx(4.5)

    def test_empty_summaries_writes_header_only(self, tmp_path):
        write_metamerge_tables(tmp_path, [])
        with (tmp_path / "fillet_metamerge_input.tsv").open() as fh:
            lines = fh.readlines()
        assert len(lines) == 1  # header only


# ---------------------------------------------------------------------------
# summaries_to_rows
# ---------------------------------------------------------------------------

class TestSummariesToRows:
    def test_returns_list_of_dicts(self):
        from fillet.relic_lca import summaries_to_rows
        s = _make_summary("9", "Bison bison", "species", "s1")
        rows = summaries_to_rows([s])
        assert isinstance(rows, list)
        assert len(rows) == 1
        assert isinstance(rows[0], dict)

    def test_fields_present(self):
        from fillet.relic_lca import summaries_to_rows
        s = _make_summary("9", "Bison bison", "species", "s1", cum_hard=7)
        row = summaries_to_rows([s])[0]
        assert row["taxid"] == "9"
        assert row["name"] == "Bison bison"
        assert row["cumulative_hard_reads"] == 7

    def test_empty_list_returns_empty(self):
        from fillet.relic_lca import summaries_to_rows
        assert summaries_to_rows([]) == []


# ---------------------------------------------------------------------------
# viewer.build_viewer_payload / write_viewer_json
# ---------------------------------------------------------------------------

def _make_minimal_taxonomy():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "7": Taxon("7", "1", "family",  "Bovidae"),
        "9": Taxon("9", "7", "species", "Bison bison"),
    }
    return Taxonomy(taxa)


def _make_read_assignment(read_id, taxid, name, sample_id="s1"):
    from fillet.relic_lca import ReadAssignment
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id,
        assigned_taxid=taxid, assigned_name=name, assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="ok",
        n_hits_raw=2, n_hits_used=2,
        best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=150.0, best_pident=99.0, best_qcov=1.0,
    )


class TestBuildViewerPayload:
    def test_returns_dict_with_tree(self):
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        assert "tree" in payload
        assert payload["tree"]["name"] == "root"

    def test_returns_reads_list(self):
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        assert isinstance(payload["reads"], list)
        assert len(payload["reads"]) == 1

    def test_empty_assignments_returns_empty_reads(self):
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        payload = build_viewer_payload(tax, [], [])
        assert payload["reads"] == []

    def test_max_reads_limits_output(self):
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        reads = [_make_read_assignment(f"r{i}", "9", "Bison bison") for i in range(10)]
        s = _make_summary("9", "Bison bison", "species", "s1", cum_hard=10)
        payload = build_viewer_payload(tax, reads, [s], max_reads=3)
        assert len(payload["reads"]) == 3

    def test_write_viewer_json_creates_file(self, tmp_path):
        from fillet.viewer import build_viewer_payload, write_viewer_json
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        out = tmp_path / "viewer.json"
        write_viewer_json(payload, out)
        assert out.exists()
        assert out.stat().st_size > 0

    def test_write_viewer_html_creates_file(self, tmp_path):
        from fillet.viewer import build_viewer_payload, write_viewer_html
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        out = tmp_path / "viewer.html"
        write_viewer_html(payload, out)
        assert out.exists()
        html = out.read_text(encoding="utf-8")
        assert "<html" in html.lower() or "<!doctype" in html.lower() or "fillet" in html.lower()

    def test_blank_metrics_has_expected_keys(self):
        from fillet.viewer import _blank_metrics
        m = _blank_metrics()
        assert "hard_reads" in m
        assert "weighted_reads" in m
        assert m["hard_reads"] == 0
        assert m["by_sample"] == {}

    def test_build_viewer_payload_with_flags(self):
        import dataclasses
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        s = dataclasses.replace(s, flags="authentic;ancient")
        payload = build_viewer_payload(tax, [a], [s])
        assert "tree" in payload

    def test_build_viewer_payload_root_not_in_taxa(self):
        """Lines 42-43: elif branch fires when root_taxid not in taxa."""
        from fillet.viewer import build_viewer_payload
        # root_taxid="1" but taxon "1" is absent → elif supported branch
        taxa = {"9": Taxon("9", "1", "species", "Bison bison")}
        tax = Taxonomy(taxa, root_taxid="1")
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        assert "tree" in payload

    def test_build_viewer_payload_summary_taxid_not_in_supported(self):
        """Line 69: summary taxid absent from supported set triggers _blank_metrics()."""
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        # summary for an orphan taxid not in the taxonomy
        s_orphan = _make_summary("99", "Unknown", "species", "s1")
        s_valid = _make_summary("9", "Bison bison", "species", "s1")
        a = _make_read_assignment("r1", "9", "Bison bison")
        payload = build_viewer_payload(tax, [a], [s_valid, s_orphan])
        assert "tree" in payload

    def test_build_viewer_payload_unclassified_assignment_skipped(self):
        """Line 107: assignments with taxid '0' are skipped in read_rows."""
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        a_zero = _make_read_assignment("r_bad", "0", "unclassified")
        a_ok = _make_read_assignment("r_ok", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a_zero, a_ok], [s])
        read_ids = [r["read_id"] for r in payload.get("reads", [])]
        assert "r_ok" in read_ids
        assert "r_bad" not in read_ids

    def test_build_viewer_payload_invalid_alignment_json(self):
        """Lines 112-113: invalid alignment_evidence_json falls back to empty list."""
        import dataclasses
        from fillet.viewer import build_viewer_payload
        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        a = dataclasses.replace(a, alignment_evidence_json="{not valid json")
        s = _make_summary("9", "Bison bison", "species", "s1")
        payload = build_viewer_payload(tax, [a], [s])
        reads = payload.get("reads", [])
        assert len(reads) == 1
        assert reads[0]["hits"] == []

    def test_build_viewer_payload_includes_stack_and_damage_and_span_metrics(self):
        """2026-07 audit finding: build_viewer_payload's metrics dict was missing
        stack_concentration, best_reference_span, mean_damage_score, and
        max_damage_score -- all four of which the standalone HTML/JSON viewer's
        JS template (viewer_template.html) explicitly displays (metric selector
        dropdown, detail panel damage row, sample comparison table, KPI panel).
        Before this fix every one of those UI elements silently showed 0 for
        every taxon in every exported .viewer.html/.viewer.json file."""
        import dataclasses
        from fillet.viewer import build_viewer_payload

        tax = _make_minimal_taxonomy()
        a = _make_read_assignment("r1", "9", "Bison bison")
        s = _make_summary("9", "Bison bison", "species", "s1", damage=0.3)
        s = dataclasses.replace(s, stack_concentration=0.72, best_reference_span=1234)
        payload = build_viewer_payload(tax, [a], [s])

        def find(node, tid):
            if node["taxid"] == tid:
                return node
            for c in node["children"]:
                found = find(c, tid)
                if found:
                    return found
            return None

        node = find(payload["tree"], "9")
        assert node is not None
        m = node["metrics"]
        assert m["stack_concentration"] == pytest.approx(0.72)
        assert m["best_reference_span"] == 1234
        assert m["mean_damage_score"] == pytest.approx(0.3)
        assert m["max_damage_score"] == pytest.approx(0.3)
