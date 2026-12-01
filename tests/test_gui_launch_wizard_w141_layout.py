"""W141: no wizard page needs a horizontal scroll bar at 1280x800 with the help panel docked, or at the 960x640 minimum."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

LONG = "/data/projects/a_very_long_project_name/with/several/nested/folders/for_the_run_output"


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(scope="module")
def wins():
    made = {}

    def build(size):
        if size not in made:
            state = WizardState(workflow="batch", name="demo")
            state.set_option("outdir", LONG)
            win = FilletLaunchWizard(state, validate_fn=lambda s, t=(), **k: make_report([], t))
            win.resize(*size)
            win.show()
            QApplication.processEvents()
            made[size] = win
        return made[size]

    yield build
    for w in made.values():
        w.close_forced()


@pytest.mark.parametrize("size", [(1280, 800), (960, 640)])
@pytest.mark.parametrize("key", ["welcome", "mode", "databases", "samples", "fossil", "plausibility", "key-decisions",
                                 "advanced", "compute", "review", "launch"])
def test_page_content_fits_the_viewport(wins, size, key):
    win = wins(size)
    pid = KEY_TO_ID[key]
    win.jump_to(pid)
    QApplication.processEvents()
    QApplication.processEvents()
    page = win.pages[pid]
    need = page._content.minimumSizeHint().width()
    have = page._scroll.viewport().width()
    assert need <= have, "%s needs %d px but only %d are available at %dx%d" % (key, need, have, size[0], size[1])


def test_help_overlay_starts_closed_on_a_small_window():
    state = WizardState(workflow="batch", name="demo")
    win = FilletLaunchWizard(state, validate_fn=lambda s, t=(), **k: make_report([], t))
    try:
        win.resize(960, 640)
        win.show()
        QApplication.processEvents()
        page = win.pages[KEY_TO_ID["mode"]]
        win.jump_to(KEY_TO_ID["mode"])
        QApplication.processEvents()
        assert page.help_overlay() and page.help_collapsed()
    finally:
        win.close_forced()
