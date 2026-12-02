"""Drop-down lists: a visible vertical scroll bar whenever there are more items than fit (wizard themes + main GUI)."""
from __future__ import annotations

import pytest
from qtpy.QtWidgets import QApplication, QComboBox, QTableWidget, QVBoxLayout, QWidget

from fillet.gui.launch_wizard import style


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _styled_host(theme, n_items):
    w = QWidget()
    lay = QVBoxLayout(w)
    c = QComboBox()
    c.addItems(["item %d" % i for i in range(n_items)])
    lay.addWidget(c)
    style.apply_to(w, theme)
    w.resize(320, 220)
    w.show()
    QApplication.processEvents()
    return w, c


@pytest.mark.parametrize("theme", list(style.theme_names()))
def test_long_combo_popup_has_a_visible_scrollbar_in_every_theme(theme):
    w, c = _styled_host(theme, 30)
    try:
        assert c.maxVisibleItems() == style.COMBO_MAX_VISIBLE_ITEMS
        c.showPopup()
        QApplication.processEvents()
        sb = c.view().verticalScrollBar()
        assert sb.isVisible()
        assert sb.width() >= 10
        assert sb.maximum() > 0
        c.hidePopup()
    finally:
        w.close()


def test_short_combo_needs_no_scrollbar():
    w, c = _styled_host(style.DEFAULT_THEME, 4)
    try:
        c.showPopup()
        QApplication.processEvents()
        assert not c.view().verticalScrollBar().isVisible()
        c.hidePopup()
    finally:
        w.close()


@pytest.mark.parametrize("theme", ["Dark Navy", "Light Classic"])
def test_combo_inside_a_table_cell_also_gets_the_scrollbar(theme):
    w = QWidget()
    lay = QVBoxLayout(w)
    t = QTableWidget(2, 1)
    lay.addWidget(t)
    c = QComboBox()
    c.addItems(["opt %d" % i for i in range(25)])
    t.setCellWidget(0, 0, c)
    style.apply_to(w, theme)
    w.resize(400, 250)
    w.show()
    QApplication.processEvents()
    try:
        c.showPopup()
        QApplication.processEvents()
        assert c.view().verticalScrollBar().isVisible()
        assert c.view().verticalScrollBar().width() >= 10
        c.hidePopup()
    finally:
        w.close()


def test_qss_has_the_popup_rules_in_every_theme():
    for theme in style.theme_names():
        q = style.build_qss(theme, with_images=False)
        assert "combobox-popup: 0" in q
        assert "QComboBox QAbstractItemView QScrollBar:vertical" in q


def test_main_gui_style_proxy_gives_list_popups_with_scrollbar():
    from fillet.gui.app import make_app_style
    app = QApplication.instance()
    old = app.style().objectName()
    app.setStyle("Fusion")
    base = app.style()
    prox = make_app_style(base)
    app.setStyle(prox)
    c = QComboBox()
    try:
        c.addItems(["x%d" % i for i in range(30)])
        c.resize(200, 24)
        c.show()
        QApplication.processEvents()
        c.showPopup()
        QApplication.processEvents()
        sb = c.view().verticalScrollBar()
        assert sb.isVisible() and sb.width() > 0
        c.hidePopup()
    finally:
        c.close()
        app.setStyle(old)
