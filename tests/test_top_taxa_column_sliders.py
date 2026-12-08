"""Top Taxa column-width sliders (2026-12-07): one slider per column, live header resize, Reset, QSettings persistence."""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication, QTreeWidget  # noqa: E402
from qtpy.QtCore import QSettings  # noqa: E402

from fillet.gui import top_taxa_panel as ttp  # noqa: E402
from fillet.gui.top_taxa_panel import TopTaxaPanel, _COL_HEADERS, _COL_WIDTHS_KEY  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


@pytest.fixture(autouse=True)
def _clean_settings():
    QSettings("TackleBox", "Fillet").remove(_COL_WIDTHS_KEY)
    yield
    QSettings("TackleBox", "Fillet").remove(_COL_WIDTHS_KEY)


def _node(taxid, name, rank, reads=100, tier=1, children=None):
    return {"taxid": taxid, "name": name, "rank": rank,
            "metrics": {"hard_reads": reads, "authenticity_tier": tier}, "children": children or []}


def _tree():
    sp = _node("1000", "TestSpecies", "species", reads=500)
    ge = _node("100", "TestGenus", "genus", reads=500, children=[sp])
    fa = _node("10", "TestFamily", "family", reads=500, children=[ge])
    me = _node("33208", "Metazoa", "kingdom", reads=500, children=[fa])
    return _node("1", "root", "no rank", reads=500, children=[me])


def _loaded_panel():
    p = TopTaxaPanel()
    p.resize(300, 500)
    p.load_tree(_tree(), ["s1"])
    p.show()
    QApplication.processEvents()
    return p


def _first_tree(p):
    trees = p._content.findChildren(QTreeWidget)
    assert trees
    return trees[0]


def test_one_slider_per_column():
    p = TopTaxaPanel()
    assert len(p._col_sliders) == len(_COL_HEADERS)
    assert all(s.toolTip() for s in p._col_sliders)
    assert p._reset_btn.toolTip()


def test_slider_resizes_header_section():
    p = _loaded_panel()
    t = _first_tree(p)
    p._col_sliders[1].setValue(120)
    assert t.header().sectionSize(1) == 120
    p._col_sliders[2].setValue(90)
    assert t.header().sectionSize(2) == 90
    assert p.column_widths()[1] == 120


def test_name_column_still_fills_when_dock_grows():
    p = _loaded_panel()
    t = _first_tree(p)
    p._col_sliders[0].setValue(100)
    p.resize(600, 500)
    QApplication.processEvents()
    hdr = t.header()
    assert hdr.sectionSize(0) >= 100
    assert hdr.sectionSize(0) >= t.viewport().width() - sum(hdr.sectionSize(c) for c in range(1, 4)) - 2


def test_reset_restores_automatic_modes():
    p = _loaded_panel()
    t = _first_tree(p)
    p._col_sliders[1].setValue(150)
    p._col_sliders[0].setValue(300)
    p.reset_column_widths()
    assert p.column_widths() == {}
    assert t.header().sectionResizeMode(0) == ttp.QHeaderView.Stretch
    assert t.header().sectionResizeMode(1) == ttp.QHeaderView.ResizeToContents
    assert QSettings("TackleBox", "Fillet").value(_COL_WIDTHS_KEY, "") in ("", None)


def test_persistence_round_trip():
    p = TopTaxaPanel()
    p._col_sliders[1].setValue(110)
    p._col_sliders[3].setValue(40)
    q = TopTaxaPanel()
    assert q.column_widths() == {1: 110, 3: 40}
    assert q._col_sliders[1].value() == 110
    q.load_tree(_tree(), ["s1"])
    t = _first_tree(q)
    assert t.header().sectionSize(1) == 110


def test_garbage_setting_is_ignored():
    QSettings("TackleBox", "Fillet").setValue(_COL_WIDTHS_KEY, "nonsense,rank=abc,reads=99999")
    p = TopTaxaPanel()
    assert p.column_widths() == {2: 120}


def test_empty_panel_and_clear_do_not_raise():
    p = TopTaxaPanel()
    p._col_sliders[2].setValue(80)
    p.reset_column_widths()
    p.load_tree(None, [])
    p._col_sliders[0].setValue(200)
    p.clear()
    p.reset_column_widths()


def test_rebuild_keeps_widths_and_expand_still_works():
    p = _loaded_panel()
    p._col_sliders[1].setValue(100)
    p._on_rank_cutoff_changed(1)      # rebuilds the trees
    t = _first_tree(p)
    assert t.header().sectionSize(1) == 100
    top = t.topLevelItem(0)
    top.setExpanded(True)
    assert top.childCount() >= 1
