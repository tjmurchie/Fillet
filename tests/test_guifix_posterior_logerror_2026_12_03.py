"""2026-12-03: posterior-vs-reads plot gets an optional 1 - posterior ('posterior error') inverted log axis; the
by-kingdom posterior profile uses the same zoomed linear axis as the scatter."""
from __future__ import annotations

import math

import pytest

pytest.importorskip("matplotlib")
from fillet import auth_plots as AP  # noqa: E402


def _pt(i, post, reads=100, kingdom="Metazoa"):
    return AP.AuthPoint(taxid=str(i), name=f"T{i}", rank="species", kingdom=kingdom, reads=reads, direct_reads=reads,
                        breadth=0.3, damage=0.1, posterior=post, c=0.7, a=0.6, tier=2,
                        spokes=tuple([float("nan")] * len(AP.SPOKE_NAMES)))


def _render(points, scale="log_error", fig_h=3.6):
    fig = AP.new_figure(5.0, fig_h, AP.gui_style())
    cfg = AP.ViewConfig(posterior_scale=scale)
    AP.render_scatter(fig, points, "posterior_reads", cfg, AP.gui_style(), show_legend=True)
    return fig, fig.axes[0]


PTS = [_pt(i, p, reads=50 * (i + 1)) for i, p in enumerate([0.8999, 0.95, 0.99, 0.995, 0.999, 1.0, 1.0, 0.9999])]


def test_default_is_linear_zoom():
    assert AP.ViewConfig().posterior_scale == "linear"
    fig, ax = _render(PTS, "linear")
    assert ax.get_yscale() == "linear" and abs(ax.get_ylim()[0] - 0.78) < 1e-9


def test_log_error_axis_is_log_and_inverted():
    fig, ax = _render(PTS)
    assert ax.get_yscale() == "log"
    bottom, top = ax.get_ylim()
    assert bottom > top                                   # inverted: small error (high posterior) on top
    assert top < AP.POSTERIOR_ERR_FLOOR <= 1.0 and bottom >= 1 - 0.78 - 1e-9
    assert "1 − posterior" in ax.get_ylabel() and "log" in ax.get_ylabel()


def test_points_are_errors_with_the_floor_for_posterior_one():
    fig, ax = _render(PTS)
    ys = sorted(set(round(float(v), 8) for v in ax.collections[-1].get_offsets()[:, 1]))
    assert min(ys) == pytest.approx(AP.POSTERIOR_ERR_FLOOR)           # posterior 1.0 -> 1e-4, not 0 / -inf
    assert 1.0 - 0.8999 in [round(y, 4) for y in ys] or any(abs(y - 0.1001) < 1e-6 for y in ys)
    assert AP.posterior_error(1.0) == AP.POSTERIOR_ERR_FLOOR and AP.posterior_error(0.9) == pytest.approx(0.1)


def test_zone_edges_and_pass_mark_converted():
    fig, ax = _render(PTS)
    ys = sorted(round(float(ln.get_ydata()[0]), 4) for ln in ax.lines if len(set(ln.get_ydata())) == 1)
    for want in (0.16, 0.12, 0.08, 0.04, 0.10):
        assert any(abs(y - want) < 1e-6 for y in ys), (want, ys)


def test_floor_note_and_legend_text():
    fig, ax = _render(PTS)
    texts = " ".join(t.get_text() for t in ax.texts)
    assert "drawn at error 0.0001" in texts and "3 taxa" in texts
    leg_title = " ".join(t.get_text() for lg in fig.legends for t in [lg.get_title()])
    assert "1 − posterior" in leg_title


def test_ticks_are_error_values():
    fig, ax = _render(PTS)
    labels = [t.get_text() for t in ax.get_yticklabels()]
    assert "0.0001" in labels and "0.1" in labels


def test_low_taxon_stays_in_view():
    fig, ax = _render(PTS + [_pt(99, 0.55)])
    bottom, _top = ax.get_ylim()
    assert bottom >= 1 - 0.55 - 1e-9


def test_empty_and_short_figure_do_not_crash():
    _render([])
    _render(PTS, fig_h=2.4)


def test_view_config_roundtrip():
    c = AP.ViewConfig.from_dict({"posterior_scale": "log_error"})
    assert c.posterior_scale == "log_error" and c.to_dict()["posterior_scale"] == "log_error"


def test_menu_has_the_toggle_only_on_the_posterior_card():
    assert "post_scale" in AP.CARD_BY_KEY["posterior_reads"].uses
    assert "post_scale" not in AP.CARD_BY_KEY["damage_breadth"].uses


def test_profile_posterior_uses_the_zoomed_axis():
    pts = [_pt(i, 0.95 + 0.002 * i, reads=10 ** (1 + i % 4), kingdom=("Metazoa" if i % 2 else "Plantae")) for i in range(12)]
    fig = AP.new_figure(6.0, 4.0, AP.gui_style())
    AP.render_profile(fig, pts, AP.ViewConfig(), AP.gui_style(), "reads", "posterior")
    for ax in fig.axes:
        lo, hi = ax.get_ylim()
        assert lo == pytest.approx(0.78) and hi == pytest.approx(1.03)
    assert any("from 0.78" in ax.get_ylabel() for ax in fig.axes)


def test_profile_posterior_extends_for_a_low_taxon():
    pts = [_pt(i, 0.97, reads=100) for i in range(5)] + [_pt(50, 0.6, reads=100)]
    fig = AP.new_figure(6.0, 4.0, AP.gui_style())
    AP.render_profile(fig, pts, AP.ViewConfig(), AP.gui_style(), "reads", "posterior")
    assert fig.axes[0].get_ylim()[0] <= 0.6
