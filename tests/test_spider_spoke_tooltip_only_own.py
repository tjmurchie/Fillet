"""Hovering ONE spider spoke through the application tooltip manager shows only that spoke's short tooltip (not the
whole-chart text that explains every spoke)."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("qtpy")

from qtpy.QtCore import QEvent, QPoint, QPointF  # noqa: E402
from qtpy.QtGui import QHelpEvent  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from test_spider_interactive import make_widget  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def test_manager_text_for_a_spoke_is_short_and_own():
    from fillet.gui.spider_widget import _SPOKE_NAMES, _spoke_xy
    from fillet.gui.tooltip_manager import TooltipManager
    w = make_widget()
    cx, cy, R = w._geometry(w.width(), w.height())
    whole = w.toolTip()
    assert len(whole) > 600            # the whole-chart text is long ...
    for i, name in enumerate(_SPOKE_NAMES):
        x, y = _spoke_xy(cx, cy, 0.7 * R, i)
        pos = QPoint(int(x), int(y))
        ev = QHelpEvent(QEvent.ToolTip, pos, w.mapToGlobal(pos))
        txt = TooltipManager.text_for(w, ev)
        assert txt.startswith(name), (name, txt)
        assert len(txt) <= 400, (name, len(txt))
        assert "Click" in txt
        for other in _SPOKE_NAMES:
            if other != name:
                assert f"\n{other}:" not in txt
        assert txt != whole


def test_manager_text_for_blank_area_is_short():
    from fillet.gui.tooltip_manager import TooltipManager
    w = make_widget()
    pos = QPoint(w.width() - 2, w.height() - 2)
    ev = QHelpEvent(QEvent.ToolTip, pos, w.mapToGlobal(pos))
    assert len(TooltipManager.text_for(w, ev)) <= 200
    assert QPointF(0, 0) is not None
