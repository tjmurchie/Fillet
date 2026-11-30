"""Window-level details closed in the v7 pass: the title of an opened run, shortcuts for steps 10 to 12, auto-fill for a second
fresh run, and where the output-folder note sits on the Compute page."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_compute import ComputePage  # noqa: E402
from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def window():
    made = []

    def build(state=None):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"),
                                 validate_fn=lambda state, tiers=(), **k: make_report([], tiers))
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def test_title_says_run_for_a_saved_or_opened_profile_and_new_analysis_otherwise(window, tmp_path):
    win = window(WizardState(workflow="batch", name="alpha"))
    assert win.windowTitle() == "Fillet - New analysis: alpha (unsaved)"
    win.state.profile_path = str(tmp_path / "alpha.fillet_run.toml")
    win._clear_dirty()
    assert win.windowTitle() == "Fillet - Run: alpha"


def test_finish_and_close_buttons_explain_how_they_differ(window):
    from qtpy.QtWidgets import QWizard
    win = window()
    done, close = win.button(QWizard.WizardButton.FinishButton), win.button(QWizard.WizardButton.CancelButton)
    assert done.toolTip() != close.toolTip() and "unsaved" in done.toolTip() and "unsaved" in close.toolTip()


def test_steps_ten_to_twelve_have_shortcuts_that_jump(window):
    win = window()
    keys = win.shortcut_keys()
    for needed in ("Alt+0", "Ctrl+Alt+1", "Ctrl+Alt+2"):
        assert needed in keys
    order = win.page_order()
    assert len(order) >= 12
    jumped = []
    win.jump_to = lambda pid: jumped.append(pid) or True
    for shortcut in win._shortcuts:
        if shortcut.key().toString() in ("Alt+0", "Ctrl+Alt+1", "Ctrl+Alt+2"):
            shortcut.activated.emit()
    assert jumped == [order[9], order[10], order[11]]


def test_a_second_fresh_run_in_the_same_page_is_filled_in_again(tmp_path, monkeypatch):
    from fillet.wizard import userconfig
    taxonomy = tmp_path / "tax"
    taxonomy.mkdir()
    (taxonomy / "nodes.dmp").write_text("x")
    (taxonomy / "names.dmp").write_text("x")
    monkeypatch.setenv(userconfig.ENV_VAR, str(tmp_path / "paths.toml"))
    (tmp_path / "paths.toml").write_text('taxdb = "%s"\n' % taxonomy)
    page = DatabasesPage()
    first = WizardState(workflow="batch", name="one")
    page.set_state(first)
    assert first.options.get("nodes") == str(taxonomy / "nodes.dmp")
    second = WizardState(workflow="batch", name="two")
    page.set_state(second)
    assert second.options.get("nodes") == str(taxonomy / "nodes.dmp")
    page.set_state(first)                                   # coming back to the same run does not fill it again
    first.options.pop("nodes")
    page.set_state(first)
    assert "nodes" not in first.options
    page.close()


def test_the_output_folder_note_sits_under_the_output_folder_row(tmp_path):
    page = ComputePage()
    page.set_state(WizardState(workflow="batch", name="c"))
    layout = page.output_layout
    widgets = [layout.itemAt(i).widget() for i in range(layout.count())]
    assert widgets.index(page.outdir_note) == widgets.index(page._row_map["outdir"]) + 1
    assert widgets.index(page._row_map["log-file"]) == widgets.index(page.outdir_note) + 1
    page.close()
