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
    taxon_coverage_profile,
    render_damage_fld_page,
    generate_damage_plots,
    _assembly_note_for_candidate,
    _detect_fld_spike,
    DEFAULT_TOP_N,
    DEFAULT_N_POS,
    DEFAULT_DAMAGE_YMAX,
)
from fillet.assembly_readiness import AssemblyCandidate, CompetitiveGroup


def _summary(taxid, name, tier, cum_hard, sample_id="s1", mean_pident=0.0):
    return TaxonSummary(
        taxid=taxid, name=name, rank="species", sample_id=sample_id,
        direct_hard_reads=cum_hard, cumulative_hard_reads=cum_hard,
        authenticity_tier=tier, mean_pident=mean_pident,
    )


def _hit_json(qseq, sseq):
    return json.dumps([{"qseq": qseq, "sseq": sseq}])


def _ra(taxid, sample_id="s1", read_id="r1", read_len=50, qseq=None, sseq=None,
        best_subject_id="", best_sstart=None, best_send=None, best_slen=None,
        best_pident=95.0):
    evidence = _hit_json(qseq or "A" * read_len, sseq or "A" * read_len)
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id, assigned_taxid=taxid,
        assigned_name="", assigned_rank="species",
        posterior=0.9, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="",
        best_bitscore=100.0, best_pident=best_pident, best_qcov=1.0,
        read_len=read_len,
        alignment_evidence_json=evidence,
        best_subject_id=best_subject_id, best_sstart=best_sstart,
        best_send=best_send, best_slen=best_slen,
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


class TestSelectTopTaxaSpeciesOnly:
    """2026-07 finding: select_top_taxa had no rank filter at all, so a
    genus/family/clade-rank row (e.g. "Eukaryota") that happened to have a
    high cumulative_hard_reads count could get its own damage-plot page.
    species_only filtering (assembly_readiness.SPECIES_OR_BELOW_RANKS) must
    apply to the top-N pass itself, not just the assembly-candidate top-up,
    and works without needing a `taxonomy` argument at all (TaxonSummary
    already carries its own `.rank`)."""

    def test_higher_rank_rows_excluded_even_without_taxonomy(self):
        summaries = [
            _summary("10", "TestFamily", tier=1, cum_hard=999),
            _summary("100", "TestGenus", tier=1, cum_hard=500),
            _summary("1000", "TestSpecies", tier=1, cum_hard=1),
        ]
        summaries[0].rank = "family"
        summaries[1].rank = "genus"
        top = select_top_taxa(summaries, top_n=5)
        assert [s.name for s in top] == ["TestSpecies"]

    def test_subspecies_and_strain_are_kept(self):
        summaries = [
            _summary("1000", "TestSpecies", tier=1, cum_hard=10),
            _summary("1001", "TestSubspecies", tier=1, cum_hard=5),
        ]
        summaries[1].rank = "subspecies"
        top = select_top_taxa(summaries, top_n=5)
        assert {s.name for s in top} == {"TestSpecies", "TestSubspecies"}


class TestSelectTopTaxaAssemblyCandidates:
    """select_top_taxa(taxonomy=...) tops up the read-count selection with any
    coverage class A/B assembly-readiness candidate, even outside the top-N/max_tier cut
    (see assembly_readiness.assess_candidates_from_summaries())."""

    def _taxonomy(self):
        from fillet.taxonomy import Taxonomy, Taxon
        return Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "33208": Taxon(taxid="33208", parent="1", rank="kingdom", name="Metazoa"),
            "9": Taxon(taxid="9", parent="33208", rank="species", name="Bison bison"),
            "10": Taxon(taxid="10", parent="33208", rank="species", name="Canis lupus"),
        })

    def test_low_read_but_assembly_viable_taxon_is_added(self):
        # "10" is excluded from the top-N-by-reads/max_tier pass (tier 5, below
        # max_tier=3) but has enough reads/windows/stk to be a class A/B mito
        # assembly candidate, and must still be topped up into the selection.
        top_read_taxon = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            direct_hard_reads=500, cumulative_hard_reads=500, authenticity_tier=1,
        )
        assembly_only_taxon = TaxonSummary(
            taxid="10", name="Canis lupus", rank="species", sample_id="s1",
            direct_hard_reads=60, cumulative_hard_reads=60, authenticity_tier=5,
            n_covered_windows=10, stack_concentration=0.1,
        )
        summaries = [top_read_taxon, assembly_only_taxon]

        without_taxonomy = select_top_taxa(summaries, top_n=1, max_tier=3)
        assert [s.taxid for s in without_taxonomy] == ["9"]

        # Coverage class A now means >=80% of the primary reference covered at >=3x: tile a 16.5 kb
        # mitogenome with 300 bp reads every 50 bp (~6x everywhere).
        assignments = [
            _ra("10", read_id=f"r{i}", read_len=300, best_subject_id="ACC10",
                best_sstart=1 + i * 50, best_send=300 + i * 50, best_slen=16500)
            for i in range(0, (16500 - 300) // 50 + 1)
        ]
        with_taxonomy = select_top_taxa(
            summaries, top_n=1, max_tier=3, taxonomy=self._taxonomy(), assignments=assignments,
        )
        assert {s.taxid for s in with_taxonomy} == {"9", "10"}
        # no coordinates -> coverage unknown -> not topped up (never defaults to A)
        no_cov = select_top_taxa(summaries, top_n=1, max_tier=3, taxonomy=self._taxonomy())
        assert {s.taxid for s in no_cov} == {"9"}

    def test_no_assembly_candidates_leaves_selection_unchanged(self):
        summary = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            direct_hard_reads=1, cumulative_hard_reads=1, authenticity_tier=1,
        )
        selected = select_top_taxa([summary], top_n=5, taxonomy=self._taxonomy())
        assert [s.taxid for s in selected] == ["9"]

    def test_include_assembly_candidates_false_disables_topup(self):
        top_read_taxon = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            direct_hard_reads=500, cumulative_hard_reads=500, authenticity_tier=1,
        )
        assembly_only_taxon = TaxonSummary(
            taxid="10", name="Canis lupus", rank="species", sample_id="s1",
            direct_hard_reads=60, cumulative_hard_reads=60, authenticity_tier=5,
            n_covered_windows=10, stack_concentration=0.1,
        )
        selected = select_top_taxa(
            [top_read_taxon, assembly_only_taxon], top_n=1, max_tier=3,
            taxonomy=self._taxonomy(), include_assembly_candidates=False,
        )
        assert [s.taxid for s in selected] == ["9"]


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


class TestTaxonCoverageProfile:
    def test_no_matching_reads_returns_empty_profile(self):
        data = taxon_coverage_profile([], "s1", "9")
        assert data["accession"] == ""
        assert data["depth"] == []
        assert data["breadth_pct"] == 0.0

    def test_reads_without_coordinates_are_ignored(self):
        assignments = [_ra("9", read_id="r1", read_len=40)]  # no best_subject_id/sstart/send/slen
        data = taxon_coverage_profile(assignments, "s1", "9")
        assert data["accession"] == ""

    def test_picks_most_common_accession_as_primary(self):
        assignments = [
            _ra("9", read_id="r1", best_subject_id="ACC_A", best_sstart=1, best_send=10, best_slen=100),
            _ra("9", read_id="r2", best_subject_id="ACC_A", best_sstart=20, best_send=30, best_slen=100),
            _ra("9", read_id="r3", best_subject_id="ACC_B", best_sstart=1, best_send=10, best_slen=50),
        ]
        data = taxon_coverage_profile(assignments, "s1", "9", n_bins=100)
        assert data["accession"] == "ACC_A"
        assert data["n_reads"] == 2

    def test_full_coverage_reports_100_percent_breadth(self):
        assignments = [
            _ra("9", read_id="r1", best_subject_id="ACC_A", best_sstart=1, best_send=100, best_slen=100),
        ]
        data = taxon_coverage_profile(assignments, "s1", "9", n_bins=10)
        assert data["breadth_pct"] == pytest.approx(100.0)

    def test_stacked_reads_show_narrow_breadth(self):
        assignments = [
            _ra("9", read_id=f"r{i}", best_subject_id="ACC_A", best_sstart=1, best_send=5, best_slen=1000)
            for i in range(20)
        ]
        data = taxon_coverage_profile(assignments, "s1", "9", n_bins=100)
        assert data["breadth_pct"] < 5.0
        assert max(data["depth"]) == 20


class TestRenderDamageFldPage:
    def test_returns_a_figure_with_one_row_per_taxon(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.2, 0.1, 0.05], "ga_3p": [0.2, 0.1, 0.05], "lengths": [40, 50, 60]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 5  # 1 row x 5 panels
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_ct_and_ga_panels_share_a_fixed_yaxis_ceiling(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.05, 0.02], "ga_3p": [0.01, 0.005], "lengths": [40]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_ct, ax_ga = fig.axes[0], fig.axes[1]
        assert ax_ct.get_ylim() == pytest.approx((0, DEFAULT_DAMAGE_YMAX))
        assert ax_ga.get_ylim() == pytest.approx((0, DEFAULT_DAMAGE_YMAX))
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_ct_title_reports_pooled_terminal_rate_percentage(self):
        # W23: the header is the POOLED first/last-5-position rate (stored on the summary, else the
        # mean of the curve's first 5 positions shown with a "~"), not the curve maximum (position 1).
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.45, 0.10], "ga_3p": [0.02, 0.01], "lengths": [40]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_ct, ax_ga = fig.axes[0], fig.axes[1]
        assert "~27.5%" in ax_ct.get_title(loc="left") and "45" not in ax_ct.get_title(loc="left")
        assert "~1.5%" in ax_ga.get_title(loc="left")
        import matplotlib.pyplot as plt
        plt.close(fig)
        summary.terminus_ct_5p, summary.terminus_ct_n = 0.194, 500
        summary.terminus_ga_3p, summary.terminus_ga_n = 0.192, 500
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert "19.4%" in fig.axes[0].get_title(loc="left") and "~" not in fig.axes[0].get_title(loc="left").split("=")[-1]
        assert "19.2%" in fig.axes[1].get_title(loc="left")
        plt.close(fig)

    def test_fld_title_reports_median_alongside_mean(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [30, 40, 50, 200]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_fld = fig.axes[2]
        title = ax_fld.get_title(loc="left")
        assert "median" in title
        assert "mean" in title
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_ga_yaxis_moved_to_right_side(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1, 0.05], "ga_3p": [0.1, 0.05], "lengths": [40]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_ga = fig.axes[1]
        assert ax_ga.yaxis.get_ticks_position() == "right"
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_fld_panel_clips_axis_and_annotates_a_real_spike(self):
        # A realistic unmerged-read-artefact scenario: a smooth, broad
        # distribution from 25-90bp plus a huge pile-up of reads at exactly
        # 51bp (the raw sequencer read length) -- far more than any bin in
        # the smooth part of the distribution.
        rng_lengths = []
        for length in range(25, 91):
            # Roughly bell-shaped counts, nothing close to spike scale.
            rng_lengths.extend([length] * max(1, 20 - abs(length - 45) // 2))
        spike_lengths = [51] * 5000
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": rng_lengths + spike_lengths}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_fld = fig.axes[2]
        _, ymax = ax_fld.get_ylim()
        # The visible axis must be scaled to the BULK of the distribution,
        # not the 5,000-read spike bin.
        assert ymax < 200
        assert len(ax_fld.texts) >= 1
        assert any("51" in t.get_text() and "spike" in t.get_text() for t in ax_fld.texts)
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_fld_panel_does_not_clip_a_smooth_distribution(self):
        # A normal, smooth distribution (no artefact spike) must NOT trigger
        # any special clipping or annotation -- autoscaling stays default.
        lengths = []
        for length in range(25, 91):
            lengths.extend([length] * max(1, 20 - abs(length - 45) // 2))
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": lengths}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_fld = fig.axes[2]
        assert not any("spike" in t.get_text() for t in ax_fld.texts)
        import matplotlib.pyplot as plt
        plt.close(fig)


class TestDetectFldSpike:
    def test_no_spike_in_smooth_distribution(self):
        counts = [1, 3, 6, 10, 14, 18, 20, 18, 14, 10, 6, 3, 1]
        assert _detect_fld_spike(counts) is None

    def test_flags_a_narrow_dominant_spike(self):
        counts = [1, 3, 6, 10, 14, 18, 20, 18, 14, 10, 6, 3, 1]
        counts[6] = 5000  # a single bin wildly above its neighbours
        assert _detect_fld_spike(counts) == 6

    def test_ignores_spike_below_min_count(self):
        # Disproportionate relative to its neighbours, but below min_count
        # -- too small an absolute sample to treat as a real artefact.
        counts = [1, 2, 1, 2, 1, 20, 1, 2, 1, 2, 1]
        assert _detect_fld_spike(counts, min_count=30) is None

    def test_too_few_bins_returns_none(self):
        assert _detect_fld_spike([5, 100, 5]) is None

    def test_spoke_panel_includes_identity_by_default(self):
        # No "spoke_values" key -> falls back to metrics_to_values(summary),
        # which now always includes Identity (from TaxonSummary.mean_pident)
        # as a real 8th spoke, shared with the GUI spider chart.
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10, mean_pident=98.2)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_spoke = fig.axes[4]
        # Spoke name/value labels are drawn manually (ax.text), not via
        # set_xticklabels, so real category and value clearance can both be
        # controlled explicitly -- see _render_spoke_panel's NAME_R/VALUE_R.
        labels = [t.get_text() for t in ax_spoke.texts]
        assert any(lbl.startswith("Identity") for lbl in labels)
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_caller_supplied_spoke_values_are_ignored(self):
        # Spider redesign: the PDF no longer accepts precomputed spoke values
        # (they could diverge from the GUI); every number comes from the shared
        # authenticity_spokes.spoke_panel(). A stale "spoke_values" key is ignored.
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40], "spoke_values": [0.5] * 6}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_spoke = fig.axes[4]
        labels = [t.get_text() for t in ax_spoke.texts]
        assert any(lbl.startswith("Identity") for lbl in labels)
        assert "0.50" not in labels
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_handles_missing_fragment_length_data_gracefully(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.2, 0.1], "ga_3p": [0.2, 0.1], "lengths": []}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 5
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_multiple_taxa_produce_multiple_rows(self):
        rows = [
            (_summary("9", "A", tier=1, cum_hard=10), {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40]}),
            (_summary("10", "B", tier=1, cum_hard=5), {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [50]}),
        ]
        fig = render_damage_fld_page(rows, "Test Page")
        assert len(fig.axes) == 10  # 2 rows x 5 panels
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_missing_coverage_data_renders_placeholder_not_a_crash(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40], "coverage": {}}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 5
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_missing_spoke_values_falls_back_to_computing_from_summary(self):
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10)
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40]}  # no spoke_values key
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        assert len(fig.axes) == 5
        import matplotlib.pyplot as plt
        plt.close(fig)

    def test_spoke_panel_nan_value_renders_as_neutral_na_not_worst(self):
        """Round-3 fix: a NaN spoke value (authenticity_spokes.metrics_to_
        values's udg_treatment=="full" Damage sentinel, or its
        evidence_reads==0 Coverage sentinel) must render as a neutral "N/A"
        state -- same convention already shipped in gui/spider_widget.py/
        tree_graphics.py -- not silently collapse to the worst (red,
        near-zero-height) wedge. Before the fix: zone_for(nan) fell through
        to "red", max(0.08, nan) floored the wedge height to the same
        near-zero sliver as a real near-zero value, and the label printed
        the raw string "nan"."""
        from matplotlib.colors import to_rgba as _to_rgba
        summary = _summary("9", "Bison bison", tier=1, cum_hard=10, mean_pident=98.2)
        # Damage spoke (index 0) is N/A (10 reads: <20 terminal observations).
        data = {"ct_5p": [0.1], "ga_3p": [0.1], "lengths": [40]}
        fig = render_damage_fld_page([(summary, data)], "Test Page")
        ax_spoke = fig.axes[4]

        labels = [t.get_text() for t in ax_spoke.texts]
        assert "N/A" in labels, "NaN spoke's value label must read N/A, not the raw 'nan' string"
        assert not any(lbl.lower() == "nan" for lbl in labels)

        # The polar bar wedges are Rectangle patches on the axes, in spoke
        # order -- the first one (Damage, the NaN spoke) must NOT be the
        # near-zero MIN_WEDGE floor a real weak spoke would get, and must NOT
        # be coloured red (the zone_for(nan) fallthrough this fix removes).
        patches = ax_spoke.patches
        assert len(patches) >= 1
        na_patch = patches[0]
        assert na_patch.get_height() > 0.3, (
            "NaN spoke must render at the fixed neutral wedge height, not "
            "collapse to the near-zero MIN_WEDGE floor"
        )
        # Compare RGB only, not the full RGBA tuple: the wedges are drawn via
        # ax.bar(..., alpha=0.85), so every patch's actual alpha is 0.85, not
        # to_rgba()'s default 1.0 -- comparing all 4 components would make
        # this assertion vacuous (it can never equal a 1.0-alpha reference
        # tuple regardless of hue, so it would still pass even if the NaN
        # wedge really were rendered red; proven by reverting the colour fix
        # and confirming this test still failed to catch it).
        na_facecolor_rgb = tuple(round(c, 2) for c in na_patch.get_facecolor()[:3])
        red_rgb = tuple(round(c, 2) for c in _to_rgba("#E03838")[:3])
        assert na_facecolor_rgb != red_rgb, (
            "NaN spoke must not render in the red zone colour"
        )

        # A real (non-NaN) spoke on the same chart is unaffected.
        real_patch = patches[1]
        assert 0.3 < real_patch.get_height() <= 1.0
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


def _candidate(tier="A", primary_accession="ACC1", competitive_flag=False, competitive_group=None,
               taxon_name="Species A"):
    return AssemblyCandidate(
        sample_id="s1", taxon_id="9", taxon_name=taxon_name, taxon_rank="species",
        kingdom="animals", genome_type="mito", ref_mode="organelles-prokaryotes",
        direct_reads=100, n_covered_windows=10, mean_windows_per_ref=10.0,
        stack_concentration=0.1, composite_authenticity=0.5, direct_conflicted_fraction=0.0,
        est_mappable_reads=200.0, est_depth=5.0, est_breadth_pct=80.0, ref_genome_size_bp=16500,
        tier=tier, tier_reason="", primary_accession=primary_accession, primary_accession_name=None,
        competitive_flag=competitive_flag, competitive_group=competitive_group,
    )


class TestAssemblyNoteForCandidate:
    """The assembly TIER is now computed from the plotted reference's exact coverage
    (coarse_coverage.assembly_tier); the candidate only contributes a competitive flag."""

    def test_no_competitive_flag_gives_no_note(self):
        for t in ("A", "B", "C", "D", "?"):
            assert _assembly_note_for_candidate(_candidate(tier=t)) == ""

    def test_never_prints_tier_text_or_recommended_reference(self):
        note = _assembly_note_for_candidate(_candidate(tier="A", primary_accession="NC_012345.1"))
        assert "Coverage class A" not in note and "recommended reference" not in note

    def test_competitive_flag_only_for_a_b(self):
        group = CompetitiveGroup(
            genus_taxid="100", genus_name="Genus",
            species=[("9", "Species A", 100), ("10", "Species B", 90)],
            conflict_fraction=0.5,
        )
        assert "competitive" in _assembly_note_for_candidate(
            _candidate(tier="A", competitive_flag=True, competitive_group=group))
        assert _assembly_note_for_candidate(
            _candidate(tier="C", competitive_flag=True, competitive_group=group)) == ""


class TestGenerateDamagePlotsAssemblyNote:
    def test_assembly_note_flows_through_to_coverage_panel_title(self, tmp_path):
        from fillet.taxonomy import Taxonomy, Taxon

        tax = Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "33208": Taxon(taxid="33208", parent="1", rank="kingdom", name="Metazoa"),
            "9": Taxon(taxid="9", parent="33208", rank="species", name="Bison bison"),
        })
        summary = TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="s1",
            direct_hard_reads=200, cumulative_hard_reads=200, authenticity_tier=1,
            n_covered_windows=30, stack_concentration=0.1,
        )
        assignments = [
            _ra("9", read_id=f"r{i}", read_len=40, best_subject_id="ACC1",
                best_sstart=i * 10, best_send=i * 10 + 40, best_slen=16500)
            for i in range(60)
        ]
        written = generate_damage_plots(
            assignments, [summary], tmp_path, prefix="MySample", taxonomy=tax,
        )
        assert "pdf" in written


class TestKingdomForTaxid:
    """_kingdom_for_taxid mirrors gui/top_taxa_panel.py's taxid-driven
    kingdom tracking (nearest ancestor wins) without importing that
    qtpy-dependent module -- damage_plots.py is deliberately Qt-independent."""

    def _taxonomy(self):
        from fillet.taxonomy import Taxonomy, Taxon
        return Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "2": Taxon(taxid="2", parent="1", rank="superkingdom", name="Bacteria"),
            "2759": Taxon(taxid="2759", parent="1", rank="superkingdom", name="Eukaryota"),
            "33208": Taxon(taxid="33208", parent="2759", rank="kingdom", name="Metazoa"),
            "33090": Taxon(taxid="33090", parent="2759", rank="kingdom", name="Viridiplantae"),
            "9": Taxon(taxid="9", parent="33208", rank="species", name="Bison bison"),
            "60": Taxon(taxid="60", parent="33090", rank="species", name="TestPlant"),
            "70": Taxon(taxid="70", parent="2", rank="species", name="TestBacterium"),
            "80": Taxon(taxid="80", parent="2759", rank="species", name="TestProtist"),
        })

    def test_animal_maps_to_animals_not_eukaryota(self):
        from fillet.damage_plots import _kingdom_for_taxid
        assert _kingdom_for_taxid("9", self._taxonomy()) == "Animals"

    def test_plant_maps_to_plants(self):
        from fillet.damage_plots import _kingdom_for_taxid
        assert _kingdom_for_taxid("60", self._taxonomy()) == "Plants"

    def test_bacterium_maps_to_bacteria(self):
        from fillet.damage_plots import _kingdom_for_taxid
        assert _kingdom_for_taxid("70", self._taxonomy()) == "Bacteria"

    def test_generic_eukaryote_falls_back_to_eukaryota(self):
        from fillet.damage_plots import _kingdom_for_taxid
        assert _kingdom_for_taxid("80", self._taxonomy()) == "Eukaryota"

    def test_unknown_taxid_falls_back_to_other(self):
        from fillet.damage_plots import _kingdom_for_taxid
        assert _kingdom_for_taxid("999999", self._taxonomy()) == "Other"


class TestGroupRowsByKingdomPhylum:
    def _taxonomy(self):
        from fillet.taxonomy import Taxonomy, Taxon
        return Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "2": Taxon(taxid="2", parent="1", rank="superkingdom", name="Bacteria"),
            "2759": Taxon(taxid="2759", parent="1", rank="superkingdom", name="Eukaryota"),
            "33208": Taxon(taxid="33208", parent="2759", rank="kingdom", name="Metazoa"),
            "33090": Taxon(taxid="33090", parent="2759", rank="kingdom", name="Viridiplantae"),
            "7711": Taxon(taxid="7711", parent="33208", rank="phylum", name="Chordata"),
            "6656": Taxon(taxid="6656", parent="33208", rank="phylum", name="Arthropoda"),
            "3193": Taxon(taxid="3193", parent="33090", rank="phylum", name="Streptophyta"),
            "9": Taxon(taxid="9", parent="7711", rank="species", name="Bison bison"),
            "50": Taxon(taxid="50", parent="6656", rank="species", name="TestInsect"),
            "60": Taxon(taxid="60", parent="3193", rank="species", name="TestPlant"),
            "70": Taxon(taxid="70", parent="2", rank="species", name="TestBacterium"),
        })

    def _row(self, taxid, name):
        s = _summary(taxid, name, tier=1, cum_hard=1)
        return (s, {})

    def test_kingdoms_ordered_bacteria_then_animals_then_plants(self):
        from fillet.damage_plots import _group_rows_by_kingdom_phylum
        rows = [self._row("60", "TestPlant"), self._row("9", "Bison bison"),
                self._row("70", "TestBacterium")]
        groups = _group_rows_by_kingdom_phylum(rows, self._taxonomy())
        kingdoms = [k for k, _p, _r in groups]
        assert kingdoms.index("Bacteria") < kingdoms.index("Animals") < kingdoms.index("Plants")

    def test_single_phylum_kingdom_gets_no_phylum_divider(self):
        from fillet.damage_plots import _group_rows_by_kingdom_phylum
        rows = [self._row("60", "TestPlant")]
        groups = _group_rows_by_kingdom_phylum(rows, self._taxonomy())
        assert groups == [("Plants", None, [rows[0]])]

    def test_multi_phylum_kingdom_gets_one_group_per_phylum(self):
        from fillet.damage_plots import _group_rows_by_kingdom_phylum
        rows = [self._row("9", "Bison bison"), self._row("50", "TestInsect")]
        groups = _group_rows_by_kingdom_phylum(rows, self._taxonomy())
        animal_groups = [(k, p, r) for k, p, r in groups if k == "Animals"]
        assert {p for _, p, _ in animal_groups} == {"Chordata", "Arthropoda"}
        assert all(len(r) == 1 for _, _, r in animal_groups)

    def test_taxon_with_no_phylum_ancestor_gets_unassigned_bucket(self):
        from fillet.damage_plots import _group_rows_by_kingdom_phylum
        rows = [self._row("70", "TestBacterium")]
        groups = _group_rows_by_kingdom_phylum(rows, self._taxonomy())
        # Bacteria has no phylum-rank ancestor in this fixture -- a single
        # "(unassigned phylum)" bucket is still just one phylum -> no divider.
        assert groups == [("Bacteria", None, [rows[0]])]


class TestGenerateDamagePlotsKingdomDividers:
    def _taxonomy(self):
        from fillet.taxonomy import Taxonomy, Taxon
        return Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "2": Taxon(taxid="2", parent="1", rank="superkingdom", name="Bacteria"),
            "2759": Taxon(taxid="2759", parent="1", rank="superkingdom", name="Eukaryota"),
            "33208": Taxon(taxid="33208", parent="2759", rank="kingdom", name="Metazoa"),
            "7711": Taxon(taxid="7711", parent="33208", rank="phylum", name="Chordata"),
            "9": Taxon(taxid="9", parent="7711", rank="species", name="Bison bison"),
            "70": Taxon(taxid="70", parent="2", rank="species", name="TestBacterium"),
        })

    def test_divider_pages_inserted_between_kingdoms(self, tmp_path, monkeypatch):
        import fillet.damage_plots as dp

        divider_calls = []
        real_divider = dp._render_section_divider_page

        def _spy_divider(kingdom=None, phylum=None):
            divider_calls.append((kingdom, phylum))
            return real_divider(kingdom=kingdom, phylum=phylum)

        monkeypatch.setattr(dp, "_render_section_divider_page", _spy_divider)

        summaries = [
            _summary("9", "Bison bison", tier=1, cum_hard=10),
            _summary("70", "TestBacterium", tier=1, cum_hard=5),
        ]
        assignments = [
            _ra("9", read_id="r1", read_len=40),
            _ra("70", read_id="r2", read_len=40),
        ]
        written = dp.generate_damage_plots(
            assignments, summaries, tmp_path, prefix="MySample", taxonomy=self._taxonomy(),
        )
        assert "pdf" in written
        # Bacteria comes before Animals in _KINGDOM_ORDER -- both must appear
        # as their own kingdom divider, Bacteria first.
        kingdom_dividers = [k for k, p in divider_calls if k]
        assert kingdom_dividers.index("Bacteria") < kingdom_dividers.index("Animals")

    def test_no_dividers_when_taxonomy_omitted(self, tmp_path, monkeypatch):
        """Pre-existing behaviour (no taxonomy -> flat, unlabelled pagination)
        must be unchanged."""
        import fillet.damage_plots as dp

        divider_calls = []
        monkeypatch.setattr(
            dp, "_render_section_divider_page",
            lambda kingdom=None, phylum=None: divider_calls.append((kingdom, phylum)),
        )
        summaries = [_summary("9", "Bison bison", tier=1, cum_hard=10)]
        assignments = [_ra("9", read_id="r1", read_len=40)]
        written = dp.generate_damage_plots(assignments, summaries, tmp_path, prefix="MySample")
        assert "pdf" in written
        assert divider_calls == []

    def test_single_kingdom_still_gets_a_divider_page(self, tmp_path, monkeypatch):
        """Even a single-kingdom run gets one labelled divider when a
        taxonomy is supplied -- consistency beats saving one page."""
        import fillet.damage_plots as dp

        divider_calls = []
        real_divider = dp._render_section_divider_page

        def _spy_divider(kingdom=None, phylum=None):
            divider_calls.append((kingdom, phylum))
            return real_divider(kingdom=kingdom, phylum=phylum)

        monkeypatch.setattr(dp, "_render_section_divider_page", _spy_divider)
        summaries = [_summary("9", "Bison bison", tier=1, cum_hard=10)]
        assignments = [_ra("9", read_id="r1", read_len=40)]
        dp.generate_damage_plots(
            assignments, summaries, tmp_path, prefix="MySample", taxonomy=self._taxonomy(),
        )
        assert divider_calls == [("Animals", None)]
