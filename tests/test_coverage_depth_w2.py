"""W2: the Reference Coverage panel plots DEPTH (x), not reads per bin (PDF damage page + GUI row)."""
import math
import os
import random
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import pytest

from fillet import coarse_coverage as cc
from fillet import damage_plots as dp


def _tiling(slen, read_len, step):
    return [(s, s + read_len - 1) for s in range(1, slen - read_len + 2, step)]


def _asg(ivs, slen, acc="ACC1", taxid="9"):
    return [SimpleNamespace(sample_id="s1", assigned_taxid=taxid, best_subject_id=acc,
                            best_sstart=a, best_send=b, best_slen=slen) for a, b in ivs]


# --- depth computation --------------------------------------------------------------------------
def test_depth_known_uniform_depth():
    slen = 10_000
    ivs = _tiling(slen, 50, 25)                       # every base covered by exactly 2 reads (interior)
    p = cc.depth_profile(ivs, slen, n_bins=100)
    interior = p["depth_x"][1:-1]
    assert all(abs(d - 2.0) < 1e-9 for d in interior)
    assert p["mean_depth"] == pytest.approx(sum(b - a + 1 for a, b in ivs) / slen)
    assert p["cum"][1] > 0.999 and p["cum"][3] == 0.0 and p["cum"][10] == 0.0
    assert set(p["cum"]) == {1, 3, 10}


def test_depth_is_bases_over_width_and_conserves_bases():
    slen = 4000
    ivs = [(1, 50), (30, 120), (3900, 4000), (1990, 2060)]
    p = cc.depth_profile(ivs, slen, n_bins=40)
    assert sum(p["depth_x"]) * p["bin_bp"] == pytest.approx(sum(b - a + 1 for a, b in ivs))
    # one 50 bp read inside a 100 bp bin = 0.5x in that bin
    q = cc.depth_profile([(101, 150)], slen, n_bins=40)
    assert q["depth_x"][1] == pytest.approx(0.5)


def test_not_reads_per_bin_for_bacterial_scale():
    # 16,868 reads of ~50 bp on 3.9 Mb: mean depth ~0.2x, never ~100 as the old reads/bin axis suggested
    rnd = random.Random(1)
    slen = 3_900_000
    ivs = [(s, s + 49) for s in (rnd.randint(1, slen - 50) for _ in range(16_868))]
    p = cc.depth_profile(ivs, slen)
    assert p["mean_depth"] == pytest.approx(16_868 * 50 / slen)
    assert max(p["depth_x"]) < 1.0
    assert p["cum"][1] == pytest.approx(1 - math.exp(-p["mean_depth"]), abs=0.01)


# --- Poisson band --------------------------------------------------------------------------------
def test_band_formula_read_len_equals_bin():
    slen, L = 10_000, 100
    ivs = _tiling(slen, L, 500)                       # 20 reads
    p = cc.depth_profile(ivs, slen, n_bins=100)       # w = 100 = L
    d = p["mean_depth"]
    sd = math.sqrt(2.0 * d / 3.0)                     # var = n*(2/3)L^3/(slen*w^2)
    assert p["band_hi"] == pytest.approx(d + 2 * sd)
    assert p["band_lo"] == pytest.approx(max(0.0, d - 2 * sd))


def test_band_matches_simulation():
    rnd = random.Random(7)
    slen, n, L, bins = 200_000, 4000, 60, 100
    ivs = [(s, s + L - 1) for s in (rnd.randint(1, slen - L) for _ in range(n))]
    p = cc.depth_profile(ivs, slen, n_bins=bins)
    x = p["depth_x"][2:-2]
    m = sum(x) / len(x)
    sd_emp = math.sqrt(sum((v - m) ** 2 for v in x) / len(x))
    sd_theory = (p["band_hi"] - p["mean_depth"]) / 2.0
    assert sd_emp == pytest.approx(sd_theory, rel=0.2)


# --- adaptive bin rule ---------------------------------------------------------------------------
def test_adaptive_bins_small_vs_large_reference():
    assert cc.plot_bin_count(8_000, 5000, 50) == 160        # <=10 kb: 50 bp bins
    assert cc.plot_bin_count(16_500, 5000, 50) == 165       # <=50 kb: 100 bp bins
    assert cc.plot_bin_count(5_000_000, 16_000, 50) == 200  # large: 200 bins (expected reads/bin ample)
    # not enough reads for >=5 expected reads/bin: coarsen, never below the floor
    assert cc.plot_bin_count(16_500, 20, 50) == cc.PLOT_MIN_BINS
    assert cc.plot_bin_count(5_000_000, 100, 50) == cc.PLOT_MIN_BINS
    b = cc.plot_bin_count(5_000_000, 600, 50)
    assert cc.PLOT_MIN_BINS <= b < 200
    assert 600 * (50 + 5_000_000 / b) / 5_000_000 >= cc.PLOT_MIN_EXPECTED_READS - 0.5


# --- spoke unchanged -----------------------------------------------------------------------------
def test_coarse_profile_and_stats_unchanged():
    rnd = random.Random(3)
    slen = 1_000_000
    ivs = [(s, s + 49) for s in (rnd.randint(1, slen - 50) for _ in range(500))]
    before = cc.coarse_profile(ivs, slen)
    cc.depth_profile(ivs, slen)                      # plotting code must not touch the coarse path
    after = cc.coarse_profile(ivs, slen)
    assert before == after and before["bins"] == 200
    assert cc.DEFAULT_BINS == 200
    # coarse integer reads-per-bin counts still come from the same definition
    assert sum(before["depth"]) >= len(ivs)
    row = dp.taxon_coverage_profile(_asg(ivs, slen), "s1", "9")
    assert row["depth"] == before["depth"]
    assert row["bin_breadth_pct"] == pytest.approx(100 * before["bin_breadth"])
    ok, bb, be, gap, n = cc.coarse_stats_from_intervals({"A": [(a, b, slen) for a, b in ivs]})
    assert (bb, be, gap, n) == (before["bin_breadth"], before["expected_bin_breadth"], before["max_gap"], len(ivs))


# --- header / panel fit --------------------------------------------------------------------------
def _fig_panel(slen, n, name="NZ_CP090971.1|taxid:29447", seed=1, length=50):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rnd = random.Random(seed)
    ivs = [(s, s + length - 1) for s in (rnd.randint(1, slen - length) for _ in range(n))]
    cov = dp.taxon_coverage_profile(_asg(ivs, slen, acc=name), "s1", "9")
    fig, ax = plt.subplots(figsize=(2.6, 2.1))
    fig.subplots_adjust(left=0.2, right=0.97, bottom=0.18, top=0.78)
    dp._render_coverage_panel(ax, cov, assembly_note="")
    fig.canvas.draw()
    return fig, ax, cov


@pytest.mark.parametrize("slen,n", [(3_900_000, 16_868), (16_569, 3000), (172_889, 200), (62_000, 50)])
def test_header_fits_plot_width_and_has_new_wording(slen, n):
    fig, ax, cov = _fig_panel(slen, n)
    rend = fig.canvas.get_renderer()
    tb = ax._left_title.get_window_extent(rend)
    ab = ax.get_window_extent(rend)
    assert tb.x1 <= ab.x1 + 1.0 and tb.x0 >= ab.x0 - 1.0
    txt = ax._left_title.get_text()
    assert "mean depth" in txt and "bases ≥1×" in txt and "≥3×" in txt
    assert "Reads per bin" not in ax.get_ylabel() and ax.get_ylabel().startswith("Depth (×)")
    yl = ax.yaxis.label.get_window_extent(rend)
    assert yl.height <= ab.height + 1.0
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_bacterial_panel_header_values():
    fig, ax, cov = _fig_panel(3_900_000, 16_868)
    txt = ax._left_title.get_text()
    assert "mean depth 0.2" in txt
    assert cov["plot"]["bins"] == 200
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_organelle_panel_uses_fine_bins():
    fig, ax, cov = _fig_panel(16_569, 3000)
    assert cov["plot"]["bins"] == 166 and cov["plot"]["bin_bp"] == pytest.approx(16_569 / 166)
    assert len(cov["depth"]) == 200                    # coarse (spoke) profile unchanged
    import matplotlib.pyplot as plt
    plt.close(fig)


# --- GUI / PDF parity ----------------------------------------------------------------------------
def test_gui_and_pdf_share_the_same_numbers():
    pytest.importorskip("qtpy")
    from fillet.gui.coverage_panel import row_depth_profile, _valid_intervals
    rnd = random.Random(5)
    slen = 16_569
    ivs = [(s, s + 49) for s in (rnd.randint(1, slen - 50) for _ in range(800))]
    pdf = dp.taxon_coverage_profile(_asg(ivs, slen), "s1", "9")["plot"]
    subj_ivs = _valid_intervals([{"a": a, "b": b, "posterior": 0.9} for a, b in ivs], slen)
    gui = row_depth_profile(subj_ivs, slen)
    assert gui == pdf


def test_gui_row_draws_depth_items(monkeypatch):
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication, QGraphicsTextItem
    app = QApplication.instance() or QApplication([])
    from fillet.gui.coverage_panel import CoverageGraphicsView
    rnd = random.Random(2)
    slen = 16_569
    ivs = [{"a": s, "b": s + 49, "posterior": 0.9, "read_id": f"r{s}"}
           for s in (rnd.randint(1, slen - 50) for _ in range(600))]
    v = CoverageGraphicsView()
    v.load_coverage([{"name": "NC_x", "slen": slen, "intervals": ivs}], "T")
    # 1.1.1 three-column layout: the stats block is in the LEFT column, the >=Nx depth bars in the RIGHT column
    texts = [i.toPlainText() for i in v._left_scene.items() if isinstance(i, QGraphicsTextItem)]
    assert any(t.startswith("mean depth") and "bases ≥1×" in t and ("Coverage class" in t or "Assembly:" in t) for t in texts)
    rtexts = [i.toPlainText() for i in v._right_scene.items() if isinstance(i, QGraphicsTextItem)]
    assert any(t.startswith("≥10×") for t in rtexts) and any(t.startswith("≥3×") for t in rtexts)
