"""The application-wide tooltip manager must not replace a widget's own per-position tooltip with its long static text."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("qtpy")

from qtpy.QtCore import QEvent, QPoint  # noqa: E402
from qtpy.QtGui import QHelpEvent  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _event(w, pos):
    return QHelpEvent(QEvent.ToolTip, pos, w.mapToGlobal(pos))


def test_evidence_tier_strip_shows_the_symbol_tip_not_the_static_text():
    from fillet.gui.evidence_filter import EvidenceTierStrip
    from fillet.gui.tooltip_manager import TooltipManager
    w = EvidenceTierStrip()
    assert "\n" in w.toolTip()                                   # the static tip is multi-line: the manager would show it
    for t in (1, 3, 6):
        c = w.cell_centre(t)
        txt = TooltipManager.text_for(w, _event(w, QPoint(int(c.x()), int(c.y()))))
        assert txt.startswith("Minimum tier T%d:" % t), txt
        assert txt != w.toolTip()
    assert "hides T4 to T6" in TooltipManager.text_for(w, _event(w, QPoint(int(w.cell_centre(3).x()), 5)))
    # outside every symbol the static tip is used
    assert TooltipManager.text_for(w, _event(w, QPoint(w.width() - 0, 5))) in (w.toolTip(), w.tier_tip(w.width() - 0))


def test_site_map_hover_text_wins_over_the_long_mode_hint():
    from fillet.gui.launch_wizard.widgets.site_map import SiteMap
    from fillet.gui.tooltip_manager import TooltipManager
    m = SiteMap(theme="Dark Navy")
    try:
        m.resize(500, 400)
        m.setToolTip("A long static mode hint that is well over ninety characters, so the manager would show it instead. " * 2)
        assert len(m.toolTip()) > 90
        m.hover_text = lambda pos: "Sample L7 (hover)"
        assert TooltipManager.text_for(m, _event(m, QPoint(100, 100))) == "Sample L7 (hover)"
        m.hover_text = lambda pos: ""
        assert TooltipManager.text_for(m, _event(m, QPoint(100, 100))) == m.toolTip()
    finally:
        m.deleteLater()
