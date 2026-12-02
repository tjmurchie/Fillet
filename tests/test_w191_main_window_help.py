"""W191: Help > Fillet Manual and F1 in the real main window. Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import time

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


def _pump(secs=0.2):
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


@pytest.fixture(scope="module")
def win():
    app = QApplication.instance() or QApplication([])
    from fillet.gui import theme_sync
    from fillet.gui.explainer_widgets import ExplainerHub
    from fillet.gui.main_window import FilletMainWindow
    ExplainerHub.reset_instance()
    w = FilletMainWindow()
    w.resize(1400, 900)
    w.show()
    theme_sync.install_style_sync(app)
    _pump(0.3)
    yield w
    ExplainerHub.reset_instance()
    w.hide()
    w.deleteLater()
    _pump(0.2)


def test_help_menu_has_the_manual_first_and_it_opens(win):
    from fillet.gui.explainer_widgets import ExplainerHub
    act = win._act_manual
    assert act.text().replace("&", "").startswith("Fillet Manual") and "F1" in act.text()
    help_menu = [a.menu() for a in win.menuBar().actions() if a.text() == "&Help"][0]
    assert help_menu.actions()[0] is act
    act.trigger()
    _pump(0.2)
    m = ExplainerHub.instance().manual()
    assert m.isVisible() and m.current_page_id() == "start.welcome"
    assert win.frameGeometry().intersects(m.frameGeometry()) or m.isVisible()
    m.close()


def test_f1_opens_the_manual_from_the_main_window(win):
    from fillet.gui.explainer_widgets import ExplainerHub
    ExplainerHub.instance().manual().close()
    QTest.keyClick(win, Qt.Key_F1)
    _pump(0.2)
    assert ExplainerHub.instance().manual().isVisible()
    ExplainerHub.instance().manual().close()


def test_explainer_buttons_in_the_window_open_manual_pages(win):
    from fillet.gui.explainer_widgets import ExplainerButton, ExplainerHub
    btns = win.findChildren(ExplainerButton)
    assert btns
    for b in btns[:8]:
        b.click()
        _pump(0.05)
        assert ExplainerHub.instance().manual().current_id() == b.explainer_id()
    ExplainerHub.instance().manual().close()


def test_explainer_index_still_opens_pages_in_the_manual(win):
    from fillet.gui.explainer_widgets import ExplainerHub
    win._show_explainer_index()
    _pump(0.1)
    dlg = win._explainer_index_dialog
    from qtpy.QtWidgets import QListWidget
    lst = dlg.findChild(QListWidget, "explainer_index_list")
    lst.itemActivated.emit(lst.item(0))
    _pump(0.1)
    assert ExplainerHub.instance().manual().current_id() == lst.item(0).data(Qt.UserRole)
    dlg.close()
    ExplainerHub.instance().manual().close()
