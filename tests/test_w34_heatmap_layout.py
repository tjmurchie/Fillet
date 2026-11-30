"""W34: heatmap layout -- tick labels never overlap the tier strip / each other / the figure edge, in every
heatmap variant, light and dark."""
from __future__ import annotations

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))
import heatmap_layout_helpers as H  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    qtwidgets = pytest.importorskip("qtpy.QtWidgets")
    app = qtwidgets.QApplication.instance() or qtwidgets.QApplication([])
    yield app


THEMES = ["light", "dark"]


@pytest.mark.parametrize("theme", THEMES)
def test_analysis_heatmap_no_overlap(theme):
    fig = H.analysis_figure("Heatmap", theme)
    assert H.overlaps(fig) == []


@pytest.mark.parametrize("theme", THEMES)
def test_analysis_heatmap_labels_live_on_the_strip_and_strip_touches_the_heatmap(theme):
    fig = H.analysis_figure("Heatmap", theme)
    strip = H.tier_strip(fig)
    main = [a for a in fig.axes if any(type(c).__name__ == "QuadMesh" for c in a.collections)
            and a is not strip and strip in a.child_axes][0]
    assert [t.get_text() for t in strip.get_yticklabels()], "taxon labels belong to the strip axes"
    assert not [t for t in main.get_yticklabels() if t.get_text()], "none under the strip"
    assert strip.get_title() == "Tier" and strip.get_ylabel() == ""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    gap = main.get_window_extent(r).x0 - strip.get_window_extent(r).x1
    assert 0 <= gap < 12


def test_long_label_is_shortened():
    from fillet.figure_export import heatmap_label
    assert heatmap_label("a" * 80, 32).endswith("…") and len(heatmap_label("a" * 80, 32)) == 32
    assert heatmap_label("Salix") == "Salix"
    fig = H.analysis_figure("Heatmap", "light")
    strip = H.tier_strip(fig)
    texts = [t.get_text() for t in strip.get_yticklabels()]
    assert all(len(t) <= 32 for t in texts) and any(t.endswith("…") for t in texts)


@pytest.mark.parametrize("theme", THEMES)
def test_many_rows_still_no_label_overlap_with_strip(theme):
    names = ["Taxon number %d with a long suffix name" % i for i in range(18)]
    fig = H.analysis_figure("Heatmap", theme, names=names)
    assert [b for b in H.overlaps(fig) if b[0] != "text-text"] == []


@pytest.mark.parametrize("theme", THEMES)
def test_correlation_matrix_no_overlap(theme):
    fig = H.analysis_figure("Sample Correlation", theme, samples=("Sample_long_name_number_one_xxxxxxxx", "S2", "S3"))
    assert H.overlaps(fig) == []


@pytest.mark.parametrize("theme", THEMES)
def test_community_heatmap_no_overlap(theme):
    from fillet.gui import community_panel as cp
    if not cp._MPL_OK:
        pytest.skip("matplotlib unavailable")
    fig = H.community_figure(theme)
    assert H.overlaps(fig) == []


@pytest.mark.parametrize("theme", THEMES)
def test_plot_cli_heatmap_no_overlap(theme):
    fig = H.plot_cli_figure(theme)
    assert H.overlaps(fig) == []


def test_heatmap_without_tier_strip_keeps_labels_on_main():
    p = H.analysis_panel("Heatmap")
    p._global_show_support = False
    fig = p._render_export_figure("light")
    assert H.tier_strip(fig) is None
    assert H.overlaps(fig) == []
