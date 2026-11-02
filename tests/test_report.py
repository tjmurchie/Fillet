"""Tests for fillet.report's 5 MetaMerge/MEGAN/Holi/Krona export writers.

2026-10 audit finding (chunk 37, independently re-verified against a real
7-library Yukon production batch): cmd_classify (cli.py) calls all 5 writers
once PER LIBRARY, all writing to the SAME shared batch-root outdir with fixed
filenames -- each writer used a plain truncating "w" open, so every library's
call silently destroyed the previous library's rows/columns. Only the last
library processed ever survived in fillet_megan_counts.tsv/
fillet_metamerge_input.tsv/fillet_damage.csv/fillet_read2tax.tsv/
fillet_lineage_counts.tsv, despite fillet_megan_counts.tsv being documented
(and designed, via its own one-column-per-sample logic) to hold every
library's column at once. Fixed by merging into any existing file instead of
truncating it.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.report import (
    write_holi_compat,
    write_krona_like,
    write_megan_wide,
    write_metamerge_tables,
    write_read2tax,
)
from fillet.taxonomy import Taxon, Taxonomy


def _summary(sample_id: str, taxid: str, name: str, cumulative_hard_reads: int = 10) -> TaxonSummary:
    return TaxonSummary(
        taxid=taxid, name=name, rank="species", sample_id=sample_id,
        cumulative_hard_reads=cumulative_hard_reads,
    )


def _assignment(sample_id: str, read_id: str, taxid: str, name: str) -> ReadAssignment:
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id, assigned_taxid=taxid, assigned_name=name,
        assigned_rank="species", posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1, best_hit_taxid=taxid, best_hit_name=name,
        best_bitscore=80.0, best_pident=98.0, best_qcov=1.0,
    )


def _taxonomy() -> Taxonomy:
    return Taxonomy(
        {
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "9606": Taxon(taxid="9606", parent="1", rank="species", name="Homo sapiens"),
            "10090": Taxon(taxid="10090", parent="1", rank="species", name="Mus musculus"),
        },
        root_taxid="1",
    )


class TestWriteMetamergeTablesMerges:
    def test_second_call_different_sample_preserves_first(self, tmp_path):
        write_metamerge_tables(tmp_path, [_summary("S1", "9606", "Homo sapiens")])
        write_metamerge_tables(tmp_path, [_summary("S2", "10090", "Mus musculus")])

        text = (tmp_path / "fillet_metamerge_input.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 3  # header + 2 rows
        assert any(l.startswith("S1\t9606") for l in lines)
        assert any(l.startswith("S2\t10090") for l in lines)

    def test_rerun_same_sample_replaces_not_duplicates(self, tmp_path):
        write_metamerge_tables(tmp_path, [_summary("S1", "9606", "Homo sapiens", cumulative_hard_reads=5)])
        write_metamerge_tables(tmp_path, [_summary("S1", "9606", "Homo sapiens", cumulative_hard_reads=99)])

        text = (tmp_path / "fillet_metamerge_input.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 2  # header + 1 row, not 2 rows
        assert "99" in lines[1]
        assert "\t5\t" not in lines[1]


class TestWriteMeganWideMerges:
    def test_second_call_different_sample_preserves_first_column(self, tmp_path):
        write_megan_wide(tmp_path, [_summary("S1", "9606", "Homo sapiens", cumulative_hard_reads=10)])
        write_megan_wide(tmp_path, [_summary("S2", "10090", "Mus musculus", cumulative_hard_reads=20)])

        text = (tmp_path / "fillet_megan_counts.tsv").read_text(encoding="utf-8")
        header = text.splitlines()[0].split("\t")
        assert header == ["tax_id", "tax_name", "tax_rank", "S1", "S2"]
        rows = {r.split("\t")[0]: r.split("\t") for r in text.splitlines()[1:]}
        assert rows["9606"][3] == "10"  # S1 column
        assert rows["9606"][4] == "0"   # S2 has no reads for this taxon
        assert rows["10090"][3] == "0"  # S1 has no reads for this taxon
        assert rows["10090"][4] == "20"  # S2 column

    def test_rerun_same_sample_replaces_its_own_column_only(self, tmp_path):
        write_megan_wide(tmp_path, [_summary("S1", "9606", "Homo sapiens", cumulative_hard_reads=10)])
        write_megan_wide(tmp_path, [_summary("S2", "10090", "Mus musculus", cumulative_hard_reads=20)])
        # Re-run S1 with a DIFFERENT taxon set entirely -- the old 9606 row's S1
        # value must drop to 0 (not keep stale 10), and S2's column must be untouched.
        write_megan_wide(tmp_path, [_summary("S1", "10090", "Mus musculus", cumulative_hard_reads=99)])

        text = (tmp_path / "fillet_megan_counts.tsv").read_text(encoding="utf-8")
        header = text.splitlines()[0].split("\t")
        assert set(header) == {"tax_id", "tax_name", "tax_rank", "S1", "S2"}
        rows = {r.split("\t")[0]: dict(zip(header, r.split("\t"))) for r in text.splitlines()[1:]}
        assert rows["9606"]["S1"] == "0"    # S1's stale 9606 count must be gone
        assert rows["10090"]["S1"] == "99"  # S1's fresh rerun value
        assert rows["10090"]["S2"] == "20"  # S2 column untouched by S1's rerun

    def test_single_call_with_multiple_samples_still_works(self, tmp_path):
        write_megan_wide(tmp_path, [
            _summary("S1", "9606", "Homo sapiens", cumulative_hard_reads=10),
            _summary("S2", "9606", "Homo sapiens", cumulative_hard_reads=5),
        ])
        text = (tmp_path / "fillet_megan_counts.tsv").read_text(encoding="utf-8")
        header = text.splitlines()[0].split("\t")
        assert header == ["tax_id", "tax_name", "tax_rank", "S1", "S2"]


class TestWriteHoliCompatMerges:
    def test_second_call_different_sample_preserves_first_and_stays_comma_delimited(self, tmp_path):
        write_holi_compat(tmp_path, [_summary("S1", "9606", "Homo sapiens")], taxonomy=_taxonomy())
        write_holi_compat(tmp_path, [_summary("S2", "10090", "Mus musculus")], taxonomy=_taxonomy())

        text = (tmp_path / "fillet_damage.csv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 3  # header + 2 rows
        assert "\t" not in lines[0]  # still comma-delimited, not accidentally tab
        assert any(l.startswith("S1,9606") for l in lines)
        assert any(l.startswith("S2,10090") for l in lines)

    def test_rerun_same_sample_replaces_not_duplicates(self, tmp_path):
        write_holi_compat(tmp_path, [_summary("S1", "9606", "Homo sapiens")], taxonomy=_taxonomy())
        write_holi_compat(tmp_path, [_summary("S1", "9606", "Homo sapiens")], taxonomy=_taxonomy())

        text = (tmp_path / "fillet_damage.csv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 2  # header + 1 row, not 2


class TestWriteRead2TaxMerges:
    def test_second_call_different_sample_preserves_first(self, tmp_path):
        write_read2tax(tmp_path, [_assignment("S1", "r1", "9606", "Homo sapiens")])
        write_read2tax(tmp_path, [_assignment("S2", "r1", "10090", "Mus musculus")])

        text = (tmp_path / "fillet_read2tax.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 3  # header + 2 rows
        assert any("\tS1\t" in l for l in lines)
        assert any("\tS2\t" in l for l in lines)

    def test_rerun_same_sample_replaces_not_duplicates(self, tmp_path):
        write_read2tax(tmp_path, [_assignment("S1", "r1", "9606", "Homo sapiens")])
        write_read2tax(tmp_path, [_assignment("S1", "r2", "9606", "Homo sapiens")])

        text = (tmp_path / "fillet_read2tax.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 2  # header + 1 row (r2's), r1's S1 row is gone
        assert "r1" not in lines[1]
        assert "r2" in lines[1]


class TestWriteKronaLikeMerges:
    def test_second_call_different_sample_preserves_first(self, tmp_path):
        tax = _taxonomy()
        write_krona_like(tmp_path, [_assignment("S1", "r1", "9606", "Homo sapiens")], tax)
        write_krona_like(tmp_path, [_assignment("S2", "r1", "10090", "Mus musculus")], tax)

        text = (tmp_path / "fillet_lineage_counts.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 3  # header + 2 rows
        assert any(l.startswith("S1\t") for l in lines)
        assert any(l.startswith("S2\t") for l in lines)

    def test_rerun_same_sample_replaces_not_duplicates(self, tmp_path):
        tax = _taxonomy()
        write_krona_like(tmp_path, [_assignment("S1", "r1", "9606", "Homo sapiens")], tax)
        write_krona_like(tmp_path, [_assignment("S1", "r1", "10090", "Mus musculus")], tax)

        text = (tmp_path / "fillet_lineage_counts.tsv").read_text(encoding="utf-8")
        lines = [l for l in text.splitlines() if l]
        assert len(lines) == 2  # header + 1 row, not 2 -- old S1 lineage row replaced
