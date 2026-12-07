"""W12: coverage class (assembly readiness) = exact base-level coverage of the primary reference (A: >=80% at >=3x),
fixed 5-line coverage header (same font size / structure on every row), >=1x/3x/10x inset."""
import os
import random
import sqlite3
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import pytest

from fillet import assembly_readiness as ar
from fillet import coarse_coverage as cc
from fillet import damage_plots as dp


def _tiling(slen, read_len, step):
    return [(s, s + read_len - 1) for s in range(1, slen - read_len + 2, step)]


def _asg(ivs, slen, acc="ACC1", taxid="9"):
    return [SimpleNamespace(sample_id="s1", assigned_taxid=taxid, best_subject_id=acc,
                            best_sstart=a, best_send=b, best_slen=slen) for a, b in ivs]


# --- tier function -------------------------------------------------------------------------------
@pytest.mark.parametrize("ge1,ge3,tier", [
    (1.0, 1.0, "A"), (1.0, 0.80, "A"), (1.0, 0.79, "B"), (0.80, 0.0, "B"), (0.6, 0.5, "B"),
    (0.79, 0.49, "C"), (0.50, 0.0, "C"), (0.49, 0.0, "D"), (0.005, 0.0, "D"), (None, None, "?"),
])
def test_assembly_tier_thresholds(ge1, ge3, tier):
    assert cc.assembly_tier(ge1, ge3) == tier


def test_tier_text_is_honest_never_defaults_to_a():
    assert "not a candidate" in cc.assembly_tier_text(0.005, 0.0) and "3× cov 0%" in cc.assembly_tier_text(0.005, 0.0)
    assert cc.assembly_tier_text(0.9, 0.85).startswith("Coverage class A")
    assert "n/a" in cc.assembly_tier_text(None, None)
    assert cc.assembly_tier_criterion("A") == "Coverage class A: >=80% of reference at >=3x"


def test_cum_thresholds_are_1_3_10_and_exact():
    slen = 10_000
    ivs = _tiling(slen, 50, 10)          # interior depth 5x
    p = cc.depth_profile(ivs, slen, n_bins=100)
    assert set(p["cum"]) == {1, 3, 10}
    assert p["cum"][1] > 0.999 and p["cum"][3] > 0.99 and p["cum"][10] == 0.0


def test_low_coverage_bacterium_is_not_a_candidate():
    rnd = random.Random(1)
    slen = 3_900_000
    ivs = [(s, s + 49) for s in (rnd.randint(1, slen - 50) for _ in range(16_868))]
    cov = ar._coverage_from_intervals(ivs, slen)
    assert cov[1] < 0.5 and cc.assembly_tier(cov[0], cov[1]) == "D"


def test_organelle_deep_coverage_is_tier_a():
    slen = 16_500
    ivs = _tiling(slen, 50, 5)           # ~10x
    cov = ar._coverage_from_intervals(ivs, slen)
    assert cc.assembly_tier(cov[0], cov[1]) == "A"


def test_assess_candidates_uses_coverage_not_read_counts():
    from fillet.relic_lca import TaxonSummary
    from fillet.taxonomy import Taxonomy, Taxon
    tax = Taxonomy(taxa={
        "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
        "33208": Taxon(taxid="33208", parent="1", rank="kingdom", name="Metazoa"),
        "9": Taxon(taxid="9", parent="33208", rank="species", name="Bison bison"),
    })
    s = TaxonSummary(taxid="9", name="Bison bison", rank="species", sample_id="s1",
                     direct_hard_reads=3000, cumulative_hard_reads=3000, authenticity_tier=1,
                     n_covered_windows=300, stack_concentration=0.05)
    rnd = random.Random(2)
    slen = 5_000_000   # lots of reads (legacy tier would be A) but 0.03x coverage
    ivs = [(x, x + 49) for x in (rnd.randint(1, slen - 50) for _ in range(3000))]
    c = ar.assess_candidates_from_summaries([s], tax, ref_mode="organelles", assignments=_asg(ivs, slen))[0]
    assert c.legacy_tier in ("A", "B", "C", "D") and c.tier == "D" and c.cov_ge3 is not None and c.cov_ge3 < 0.01
    # no coordinates at all -> "?", never A
    c2 = ar.assess_candidates_from_summaries([s], tax, ref_mode="organelles", assignments=[])[0]
    assert c2.tier == "?"


# --- fixed header --------------------------------------------------------------------------------
def _cov(slen, n, acc="NC_037941.1|taxid:48784", seed=1, L=50):
    rnd = random.Random(seed)
    ivs = [(s, s + L - 1) for s in (rnd.randint(1, slen - L) for _ in range(n))]
    return dp.taxon_coverage_profile(_asg(ivs, slen, acc=acc), "s1", "9")


@pytest.mark.parametrize("slen,n,acc", [
    (3_900_000, 16_868, "NZ_CP090971.1|taxid:29447"),
    (16_569, 3000, "NC_037941.1|taxid:48784"),
    (172_889, 200, "OZ365325.1|taxid:191066"),
    (62_000, 50, "NZ_VERY_LONG_ACCESSION_NAME_THAT_KEEPS_GOING_FOREVER_000001.1|taxid:123456789"),
])
def test_header_is_exactly_five_lines_with_fixed_structure(slen, n, acc):
    lines = dp.coverage_header_lines(_cov(slen, n, acc))
    assert len(lines) == dp.HEADER_N_LINES == 5
    assert lines[0].startswith("Coverage — ") and "taxid" in lines[0]
    assert lines[1].startswith("mean depth ")
    assert lines[2].startswith("bases ≥1× ") and "≥3×" in lines[2]
    assert "longest gap" in lines[3]
    assert lines[4].startswith(("Coverage class", "Assembly:"))
    assert all(len(x) <= dp.HEADER_MAX_CHARS for x in lines)


def test_gap_always_shown_even_when_zero():
    cov = _cov(16_569, 6000)
    cov["max_gap_pct"] = 0.0
    assert "longest gap 0%" in dp.coverage_header_lines(cov)[3]


def test_header_font_identical_across_rows_and_fits_width():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from fillet.relic_lca import TaxonSummary
    rows = []
    for k, (slen, n, acc) in enumerate([
            (3_900_000, 16_868, "NZ_CP090971.1|taxid:29447"),
            (16_569, 3000, "NC_037941.1|taxid:48784"),
            (172_889, 200, "OZ365325.1|taxid:191066"),
            (62_000, 50, "NZ_VERY_LONG_ACCESSION_NAME_THAT_KEEPS_GOING_FOREVER_000001.1|taxid:123456789")]):
        s = TaxonSummary(taxid=str(9 + k), name=f"Genus species{k} with a long name", rank="species",
                         sample_id="s", direct_hard_reads=n, cumulative_hard_reads=n, authenticity_tier=1)
        d = {"ct_5p": [0.1] * 25, "ga_3p": [0.1] * 25, "lengths": [40, 50, 60],
             "coverage": _cov(slen, n, acc, seed=k)}
        rows.append((s, d))
    for sub in (rows[:3], rows):
        fig = dp.render_damage_fld_page(sub, "t")
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        covs = [ax for ax in fig.axes if ax.get_xlabel().startswith("Position along reference")]
        assert len(covs) == len(sub)
        sizes = {ax._left_title.get_fontsize() for ax in covs}
        assert sizes == {dp.HEADER_FS}
        assert all(ax._left_title.get_text().count("\n") == 4 for ax in covs)
        for ax in covs:
            tb = ax._left_title.get_window_extent(rend)
            ab = ax.get_window_extent(rend)
            assert tb.x1 <= ab.x1 + 2.0, "header wider than plot"
        # no title overlaps the previous row's axes / x labels (bbox vertical separation)
        covs_sorted = sorted(covs, key=lambda a: -a.get_window_extent(rend).y1)
        for upper, lower in zip(covs_sorted, covs_sorted[1:]):
            lt = lower._left_title.get_window_extent(rend)
            ub = upper.get_window_extent(rend)
            ux = upper.xaxis.label.get_window_extent(rend)
            assert lt.y1 <= min(ub.y0, ux.y0) + 0.5, "header overlaps row above"
        # header stays inside the figure
        for ax in covs:
            tb = ax._left_title.get_window_extent(rend)
            assert tb.y1 <= fig.bbox.height + 0.5
        plt.close(fig)


def test_inset_shows_1_3_10_and_tier_criterion_tick():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(2.6, 2.1))
    dp._render_coverage_panel(ax, _cov(16_569, 3000), assembly_note="")
    txt = [t.get_text() for t in ax.texts]
    assert "≥1×" in txt and "≥3×" in txt and "≥10×" in txt and "≥2×" not in txt and "≥5×" not in txt
    plt.close(fig)


def test_no_classification_module_reads_assembly_tier():
    import pathlib
    src = pathlib.Path(dp.__file__).parent
    for f in ("relic_lca.py", "classify.py", "pipeline.py", "metagenome.py"):
        fp = src / f
        if fp.exists():
            t = fp.read_text()
            assert "assembly_readiness" not in t and "assembly_tier" not in t
