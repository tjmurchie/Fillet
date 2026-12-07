"""1.1.1: posterior_spoke_value is NaN for NaN/None/float32 NaN, and the damage-vs-breadth dot is coloured by the
RELIC Damage spoke zone (the wedge colour), with raw C->T guides labelled as raw and a grey 'not judged' fallback."""
from __future__ import annotations

import math

import pytest

pytest.importorskip("qtpy")

_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    if _APP is None:
        _APP = QApplication.instance() or QApplication([])
    return _APP


def test_posterior_spoke_value_nan_is_consistent():
    import numpy as np
    from fillet import authenticity_spokes as S
    for v in (float("nan"), None, np.float32("nan"), np.float64("nan")):
        assert math.isnan(S.posterior_spoke_value(v)), repr(v)
    assert S.posterior_spoke_value(np.float32(1.0)) == 1.0
    assert S.posterior_spoke_value(0.8) == 0.0
    assert abs(S.posterior_spoke_value(np.float32(0.9)) - 0.5) < 1e-4


def test_tree_posterior_colour_of_float32_nan_is_not_green():
    import numpy as np
    from types import SimpleNamespace
    from fillet.gui import tree_graphics as tg
    _app()
    node = SimpleNamespace(reads=5, data={"metrics": {"mean_posterior": np.float32("nan")}})
    assert tg._metric_color(node, "posterior").name().lower() != "#2ecc71"


def _point(damage_spoke, ct=0.192, breadth=0.53):
    from fillet import auth_plots as AP
    sp = [float("nan")] * len(AP.SPOKE_NAMES)
    sp[AP.SPOKE_INDEX["Damage"]] = damage_spoke
    return AP.AuthPoint(taxid="9688", name="Panthera", rank="genus", kingdom="Metazoa", reads=1678, direct_reads=1678,
                        breadth=breadth, damage=ct, posterior=0.916, c=0.7, a=0.6, tier=2, spokes=tuple(sp))


@pytest.mark.parametrize("v", [0.05, 0.3, 0.5, 0.7, 0.95])
def test_dot_colour_equals_the_damage_wedge_colour(v):
    from fillet import auth_plots as AP
    from fillet.gui import spider_widget as sw
    _app()
    p = _point(v)
    assert AP.zone_color_damage_spoke(p).lower() == sw._zone_solid(v).name().lower()


def test_damage_dot_drawn_in_the_wedge_colour_not_the_raw_band():
    from matplotlib.colors import to_hex
    from fillet import auth_plots as AP
    from fillet.gui import spider_widget as sw
    _app()
    p = _point(0.5)                     # 19.2 % C->T and breadth 0.53 would be raw-band green ("#50b840")
    fig, _ = _fig()
    cfg = AP.ViewConfig()
    AP.render_scatter(fig, [p], "damage_breadth", cfg, AP.gui_style(), show_legend=True)
    ax = fig.axes[0]
    dots = [to_hex(c).lower() for coll in ax.collections for c in coll.get_facecolors()]
    assert sw._zone_solid(0.5).name().lower() in dots and "#50b840" not in dots


def _fig():
    from fillet import auth_plots as AP
    return AP.new_figure(5.0, 3.6, AP.gui_style()), None


def _texts(fig):
    out = [t.get_text() for t in fig.findobj(lambda a: hasattr(a, "get_text") and a.get_text())]
    return "\n".join(out)


def test_legend_and_guides_wording():
    from fillet import auth_plots as AP
    _app()
    fig, _ = _fig()
    AP.render_scatter(fig, [_point(0.5)], "damage_breadth", AP.ViewConfig(), AP.gui_style(), show_legend=True)
    t = _texts(fig)
    assert "raw C→T 2%" in t and "raw C→T 5%" in t and "raw C→T 10%" in t
    assert "Damage spoke ≥ 0.8" in t and "Damage spoke < 0.2" in t
    assert "not judged" not in t                      # only shown when some dot is grey


def test_not_judged_falls_back_to_grey_and_says_so_in_the_legend():
    from fillet import auth_plots as AP
    _app()
    nan = float("nan")
    p = _point(nan)
    assert AP.zone_color_damage_spoke(p) == AP.COL_NA
    fig, _ = _fig()
    AP.render_scatter(fig, [p], "damage_breadth", AP.ViewConfig(), AP.gui_style(), show_legend=True)
    assert "not judged" in _texts(fig)


def test_help_text_mentions_the_damage_spoke_zone_and_raw_guides():
    from fillet import auth_plots as AP
    from fillet.gui.auth_plot_cards import plot_help_text
    spec = AP.CARD_BY_KEY["damage_breadth"]
    txt = plot_help_text(spec, AP.ViewConfig())
    assert "Damage spoke" in txt and "RAW terminal C→T rates" in txt
