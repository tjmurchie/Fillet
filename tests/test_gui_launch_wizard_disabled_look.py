"""W141: a disabled control must look different from an enabled one in every theme (the palette used to set the
Disabled colour group equal to the enabled one)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtGui import QPalette  # noqa: E402
from qtpy.QtWidgets import QApplication, QPushButton  # noqa: E402

from fillet.gui.launch_wizard import style  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.mark.parametrize("theme", ["Solarized Dark", "Solarized Light", "Dracula", "Light Classic"])
def test_disabled_buttons_are_visibly_different(theme):
    from qtpy.QtWidgets import QWidget, QVBoxLayout
    host = QWidget()
    lay = QVBoxLayout(host)
    on, off = QPushButton("Export..."), QPushButton("Export...")
    off.setEnabled(False)
    lay.addWidget(on)
    lay.addWidget(off)
    style.apply_to(host, theme)
    pal = host.palette()
    active = pal.color(QPalette.ColorGroup.Active, QPalette.ColorRole.ButtonText)
    disabled = pal.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText)
    assert active != disabled
    assert "QPushButton:disabled" in style.build_qss(theme)
    host.resize(300, 120)
    host.show()
    QApplication.processEvents()
    assert on.grab().toImage() != off.grab().toImage()
    host.close()
