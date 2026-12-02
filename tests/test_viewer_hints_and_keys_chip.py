"""Tree viewer: layout-aware scroll hints match the real wheel behaviour, and the keyboard-shortcut legend can be
minimised to a small 'Keys' chip whose state is persisted."""
from __future__ import annotations

import pytest
from qtpy.QtCore import QPoint, QPointF, QSettings, Qt
from qtpy.QtGui import QWheelEvent
from qtpy.QtWidgets import QApplication

from fillet.gui import tree_graphics as tg


def _mk(taxid, name, rank, reads, children=None):
    m = {"hard_reads": reads, "direct_hard_reads": reads, "weighted_reads": reads, "authenticity_tier": 2,
         "authenticity_badge": "x", "by_sample": {}, "mean_posterior": 0.9}
    return {"taxid": taxid, "name": name, "rank": rank, "flags": [], "metrics": m, "children": children or []}


def _tree():
    kids = [_mk(str(10 + i), "Leaf%d" % i, "species", 50 + i) for i in range(8)]
    return _mk("1", "root", "no rank", 900, [_mk("2", "Mid", "family", 900, kids)])


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture
def view():
    v = tg.TaxonGraphicsTree()
    v.resize(900, 600)
    v.load_tree(_tree(), ["S1"])
    v.show()
    QApplication.processEvents()
    yield v
    v.close()
    v.deleteLater()


def _wheel(view, mods, dy=120):
    pos = QPointF(200, 200)
    ev = QWheelEvent(pos, QPointF(view.viewport().mapToGlobal(QPoint(200, 200))),
                     QPoint(0, 0), QPoint(0, dy), Qt.NoButton, mods, Qt.NoScrollPhase, False)
    view.wheelEvent(ev)
    QApplication.processEvents()


def _extent(view):
    r = view._scene.itemsBoundingRect()
    return r.width(), r.height()


def _hint_axis(text, gesture):
    """The word (horizontal / vertical) the hint text uses for the given gesture line."""
    for ln in text.splitlines():
        s = ln.strip()
        if s.startswith(gesture + ":") or s.startswith(gesture + " "):
            if "Ctrl+Shift" in gesture or not s.startswith("Ctrl+Shift"):
                low = s.lower()
                hits = [w for w in ("horizontal", "vertical") if w in low]
                assert len(hits) == 1, s
                return hits[0]
    raise AssertionError("no hint line for %s in %r" % (gesture, text))


@pytest.mark.parametrize("ltr", [True, False])
@pytest.mark.parametrize("mods_name", ["shift", "ctrl_shift"])
def test_scroll_hint_words_match_the_axis_that_changes_on_screen(view, ltr, mods_name):
    view.set_ltr_layout(ltr)
    QApplication.processEvents()
    mods = Qt.ShiftModifier if mods_name == "shift" else (Qt.ControlModifier | Qt.ShiftModifier)
    gesture = "Shift+scroll" if mods_name == "shift" else "Ctrl+Shift+scroll"
    # prime: settle the scene through the same relayout path the wheel uses (a layout switch re-fits the scene)
    _wheel(view, Qt.ShiftModifier, 120)
    _wheel(view, Qt.ShiftModifier, -120)
    w0, h0 = _extent(view)
    for _ in range(3):
        _wheel(view, mods, 120)
    w1, h1 = _extent(view)
    dw, dh = abs(w1 - w0), abs(h1 - h0)
    changed = "horizontal" if dw > dh else "vertical"
    assert max(dw, dh) > 5
    # the three places that carry the wording
    assert _hint_axis(view._overlay_tips_lbl.text(), gesture) == changed
    assert _hint_axis(view._shortcuts_overlay.text(), gesture) == changed
    # the spacing buttons: the one whose tooltip mentions this gesture "up" is 'More <axis> spacing'
    for b in (view._sp_top_btn, view._sp_bottom_btn, view._sp_left_btn, view._sp_right_btn):
        tip = b.toolTip()
        if "(%s up)" % gesture in tip:
            assert tip.lower().startswith("more %s spacing" % changed)


@pytest.mark.parametrize("ltr", [True, False])
def test_hint_helper_and_default_wording(ltr):
    sh, cs = tg.scroll_hint_axes(ltr)
    assert {sh, cs} == {"horizontal", "vertical"}
    assert (sh, cs) == (("vertical", "horizontal") if ltr else ("horizontal", "vertical"))


def test_no_stale_h_v_space_wording(view):
    for t in (view._overlay_tips_lbl.text(), view._shortcuts_overlay.text()):
        assert "H-space" not in t and "V-space" not in t and "H-stretch" not in t and "V-stretch" not in t


def test_overlay_updates_when_layout_changes(view):
    view.set_ltr_layout(True)
    assert "Shift+scroll: vertical" in view._overlay_tips_lbl.text()
    view.set_ltr_layout(False)
    assert "Shift+scroll: horizontal" in view._overlay_tips_lbl.text()
    assert "Ctrl+Shift+scroll: vertical" in view._overlay_tips_lbl.text()


# ------------------------------------------------------------------------------------------------- keys chip
def test_keys_chip_toggles_and_keeps_directions_visible(view):
    panel = view._overlay_panel
    assert view._overlay_tips_lbl.isVisibleTo(panel)            # default expanded
    h_open = panel.height()
    view._keys_chip.click()
    QApplication.processEvents()
    assert not view._overlay_tips_lbl.isVisibleTo(panel)
    assert panel.height() < h_open
    # directions / font / node information stays
    for b in (view._sp_top_btn, view._sp_reset_btn):
        assert b.isVisibleTo(panel)
    assert view._overlay_color_lbl.isVisibleTo(panel)
    view._keys_chip.click()
    assert view._overlay_tips_lbl.isVisibleTo(panel)
    assert panel.height() == h_open


def test_keys_chip_state_persists_across_views(view):
    view._keys_chip.click()
    assert QSettings("TackleBox", "Fillet").value("tree/keys_hint_expanded") in (False, "false")
    v2 = tg.TaxonGraphicsTree()
    v2.resize(900, 600)
    v2.show()
    QApplication.processEvents()
    assert not v2._overlay_tips_lbl.isVisibleTo(v2._overlay_panel)
    v2._keys_chip.click()
    v3 = tg.TaxonGraphicsTree()
    v3.show()
    assert v3._overlay_tips_lbl.isVisibleTo(v3._overlay_panel)
    for v in (v2, v3):
        v.close()


@pytest.mark.parametrize("expanded", [True, False])
def test_chip_and_panel_inside_viewport_and_tree_stays_clickable(view, expanded):
    if not expanded:
        view._keys_chip.click()
    QApplication.processEvents()
    vp = view.viewport().rect()
    panel = view._overlay_panel
    assert vp.contains(panel.geometry())
    chip_rect = view._keys_chip.mapTo(view.viewport(), QPoint(0, 0))
    assert vp.contains(chip_rect)
    # a point well away from the panel is answered by the viewport itself (pan / click pass through)
    far = QPoint(vp.width() - 20, vp.height() - 20)
    assert not panel.geometry().contains(far)
    assert view.viewport().childAt(far) is None


def test_overlay_panel_children_do_not_cover_the_tree_outside_the_panel(view):
    panel = view._overlay_panel
    assert panel.width() < view.viewport().width() * 0.6
