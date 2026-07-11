"""Tests for damage_plots.py -- automatic per-taxon mapDamage-style plots."""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")

from fillet.relic_lca import ReadAssignment, TaxonSummary
from fillet.damage_plots import (
    select_top_taxa,
    taxon_damage_and_fld,
    render_damage_fld_page,
    generate_damage_plots,
    DEFAULT_TOP_N,
    DEFAULT_N_POS,
)


def _summary(taxid, name, tier, cum_hard, sample_id="s1"):
    return TaxonSummary(
        taxid=taxid, name=name, rank="species", sample_id=sample_id,
        direct_hard_reads=cum_hard, cumulative_hard_reads=cum_hard,
        authenticity_tier=tier,
    )


def _hit_json(qseq, sseq):
    return json.dumps([{"qseq": qseq, "sseq": sseq}])


def _ra(taxid, sample_id="s1", read_id="r1", read_len=50, qseq=None, sseq=None):
    evidence = _hit_json(qseq or "A" * read_len, sseq or "A" * read_len)
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id, assigned_taxid=taxid,
        assigned_name="", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="",
        best_bitscore=100.0, best_pident=95.0, best_qcov=1.0,
        read_len=read_len,
        alignment_evidence_json=evidence,
    )


class TestSelectTopTaxa:
    def test_sorted_by_cumulative_hard_reads_descending(self):
        summaries = [
            _summary("9", "Low", tier=1, cum_hard=5),
            _summary("10", "High", tier=1, cum_hard=500),
            _summary("11", "Mid", tier=1, cum_hard=50),
        ]
        top = select_top_taxa(summaries, top_n=3)
        assert [s.name for s in top] == ["High", "Mid", "Low"]

    def test_respects_top_n_limit(self):
        summaries = [_summary(str(i), f"T{i}", tier=1, cum_hard=i) for i in range(30)]
        top = select_top_taxa(summaries, top_n=5)
        assert len(top) == 5

    def test_excludes_tier_0_flagged(self):
        summaries = [
            _summary("9", "Flagged", tier=0, cum_hard=999),
            _summary("10", "Good", tier=1, cum_hard=1),
        ]
        top = select_top_taxa(summaries, top_n=5)
        assert [s.name for s in top] == ["Good"]

    def test_excludes_taxa_above_max_tier(self):
        summaries = [
            _summary("9", "Marginal", tier=4, cum_hard=999),
            _summary("10", "Minimal", tier=5, cum_hard=999),
            _summary("11", "Moderate", tier=3, cum_hard=1),
        ]
        top = select_top_taxa(summaries, top_n=5, max_tier=3)
        assert [s.name for s in top] == ["Moderate"]

    def test_excludes_root_taxid_zero(self):
        summaries = [_summary("0", "unclassified", tier=1, cum_hard=999)]
        assert select_top_taxa(summaries) == []

    def test_default_top_n_constant_is_reasonable(self):
        assert DEFAULT_TOP_N == 20


class TestTaxonDamageAndFld:
    def test_only_matching_sample_and_taxid_included(self):
        assignments = [
            _ra("9", sample_id="s1", read_id="r1", read_len=40),
            _ra("10", sample_id="s1", read_id="r2", read_len=40),   # different taxid
            _ra("9", sample_id="s2", read_id="r3", read_len=40),    # different sample
        ]
        data = taxon_damage_and_fld(assignments, "s1", "9")
        assert data["lengths"] == [40]
        assert data["n_reads_damage"] == 1

    def test_fragment_lengths_collected_from_read_len(self):
        assignments = [
            _ra("9", read_id="r1", read_len=35),
            _ra("9", read_id="r2", read_len=55),
            _ra("9", read_id="r3", read_len=45),
        ]
        data = taxon_damage_and_fld(assignments, "s1", "9")
        assert sorted(data["lengths"]) == [35, 45, 55]

    def test_ct_5p_and_ga_3p_reflect_real_damage_pattern(self):
        # Reference has C at position 1; query has T there -> C->T damage signal.
        assignments = [
            _ra("9", read_id="r1", read_len=10, qseq="TAAAAAAAGA", sseq="CAAAAAAAGG"),
        ]
        data = taxon_damage_and_fld(assignments, "s1", "9", n_pos=5)
        assert data["ct_5p"][0] == pytest.approx(1.0)  # 100% C->T at position 1

    def test_no_matching_reads_returns_empty_but_valid_structure(self):
        data = taxon_damage_and_fld([], "s1", "9")
        assert data["lengths"] == []
        assert data["n_reads_damage"] == 0
        assert len(data["ct_5p"]) == DEFAULT_N_POS  # taxon_damage_and_fld's own default n_pos


class TestRenderDamageFldPage:
    def test_returns_a_figure_with_one_row_per_taxon(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.2, 0.1, 0.05], "ga_3p": [0.2, 0.1, 0.05], "lengths": [40, 50, 60]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 3  # 1 row x 3 panels
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_handles_missing_fragment_length_data_gracefully(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.2, 0.1], "ga_3p": [0.2, 0.1], "lengths": []}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 3
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_multiple_taxa_produce_multiple_rows(self):
        rows = [
            (_summary("9", "A", tier=1, cum_hard=10), {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40]}),
            (_summary("10", "B", tier=1, cum_hard=5), {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [50]}),
        ]
        fig = render_damage_fld_page(rows, "Test Page")
        assert len(fig.axes) == 6  # 2 rows x 3 panels
        import matplotlib.pyplot as plt
        plt.close(fig)


class TestGenerateDamagePlots:
    def test_writes_pdf_and_png_for_qualifying_taxa(self, tmp_path):
        summaries = [_summary("9", "Bison bison", tier=1, cum_hard=3)]
        assignments = [
            _ra("9", read_id="r1", read_len=40, qseq="TAAA", sseq="CAAA"),
            _ra("9", read_id="r2", read_len=45, qseq="TAAA", sseq="CAAA"),
            _ra("9", read_id="r3", read_len=50, qseq="TAAA", sseq="CAAA"),
        ]
        written = generate_damage_plots(assignments, summaries, tmp_path, prefix="MySample")
        assert "pdf" in written
        assert Path(written["pdf"][0]).exists()
        assert "png" in written
        assert len(written["png"]) == 1
        assert Path(written["png"][0]).exists()

    def test_returns_empty_dict_when_no_taxa_qualify(self, tmp_path):
        summaries = [_summary("9", "Flagged", tier=0, cum_hard=999)]
        written = generate_damage_plots([], summaries, tmp_path, prefix="MySample")
        assert written == {}
        # Confirm nothing was written to disk either.
        assert list(tmp_path.iterdir()) == []

    def test_paginates_across_rows_per_page(self, tmp_path):
        summaries = [_summary(str(i), f"Taxon{i}", tier=1, cum_hard=100 - i) for i in range(10)]
        assignments = [_ra(str(i), read_id=f"r{i}", read_len=40) for i in range(10)]
        written = generate_damage_plots(
            assignments, summaries, tmp_path, prefix="MySample",
            top_n=10, rows_per_page=4,
        )
        # 10 taxa / 4 per page -> 3 pages
        assert len(written["png"]) == 3

    def test_no_png_written_when_write_png_false(self, tmp_path):
        summaries = [_summary("9", "Bison bison", tier=1, cum_hard=3)]
        assignments = [_ra("9", read_id="r1", read_len=40)]
        written = generate_damage_plots(
            assignments, summaries, tmp_path, prefix="MySample", write_png=False,
        )
        assert written.get("png", []) == []
        assert "pdf" in written
