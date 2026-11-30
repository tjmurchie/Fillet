"""PDF legend pages (W15, 2026-11-26): evidence-building wording, the same plain-language 'In short' lines as the
GUI popups (SPOKE_IN_SHORT), the official RELIC expansion, and no text outside / overlapping on the page."""
from __future__ import annotations

import textwrap

import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fillet.authenticity_spokes import RELIC_FULLNAME, SPOKE_IN_SHORT, SPOKE_NAMES
from fillet.damage_plots import LEGEND_WRAP_CA, LEGEND_WRAP_SPOKES, render_ca_legend_page, render_spoke_legend_page


def _bboxes(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    return [(t.get_text(), t.get_window_extent(r)) for t in fig.texts if t.get_text().strip()], fig.canvas.get_width_height()


@pytest.mark.parametrize("fn", [render_spoke_legend_page, render_ca_legend_page])
def test_legend_text_stays_on_the_page_without_overlaps(fn):
    fig = fn()
    bbs, (W, H) = _bboxes(fig)
    outside = [t[:40] for t, b in bbs if b.x0 < 0 or b.y0 < 0 or b.x1 > W or b.y1 > H]
    assert not outside, outside
    overlaps = []
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i][1], bbs[j][1]
            if a.x0 < b.x1 - 1 and b.x0 < a.x1 - 1 and a.y0 < b.y1 - 1 and b.y0 < a.y1 - 1:
                overlaps.append((bbs[i][0][:30], bbs[j][0][:30]))
    assert not overlaps, overlaps
    plt.close(fig)


def test_legend_uses_the_gui_in_short_lines():
    for fn, names, width in ((render_spoke_legend_page, list(SPOKE_NAMES), LEGEND_WRAP_SPOKES),
                             (render_ca_legend_page, ["C", "A", "Ecological context"], LEGEND_WRAP_CA)):
        fig = fn()
        drawn = {t.get_text() for t in fig.texts}
        for n in names:
            key = "eco" if n == "Ecological context" else n
            for line in textwrap.wrap("In short: " + SPOKE_IN_SHORT[key], width):
                assert line in drawn, (fn.__name__, n, line)
        plt.close(fig)


def test_legend_has_evidence_building_wording_and_not_the_old_sentence():
    fig = render_ca_legend_page()
    blob = " ".join(t.get_text() for t in fig.texts)
    assert "NOT verification" not in blob and "is NOT verification" not in blob
    assert "one line of evidence" in blob and "build a case for the call" in blob
    assert "does not by itself establish presence or age" in blob
    plt.close(fig)
    fig = render_spoke_legend_page()
    assert RELIC_FULLNAME in " ".join(t.get_text() for t in fig.texts)
    plt.close(fig)
