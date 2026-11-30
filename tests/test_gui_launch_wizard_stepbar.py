"""The step bar and the set-up flows: a set-up opened from a run is a labelled side task with a way back, the run is
kept exactly as it was, the standalone prepare mode is labelled, and the wizard's tables share one style."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox, QWizard  # noqa: E402

from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.widgets.registry_box import RegistryBox  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

FLOWS = (("prepare-databases", "prepare_dbs", "SET UP DATABASES"), ("prepare-site", "site", "SET UP A SITE"))
ORIGINS = ("tutorial", "welcome", "mode", "databases", "plausibility")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _no_dialogs(monkeypatch):
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Discard))
    monkeypatch.setattr(QMessageBox, "information", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Ok))


@pytest.fixture
def make_window():
    made = []

    def build():
        win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"),
                                 validate_fn=lambda state, tiers=(), **k: make_report([], tiers))
        win.resize(1280, 800)
        win.show()
        QApplication.processEvents()
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def ids(win):
    return win.stepper.step_ids()


def back_enabled(win):
    b = win.button(QWizard.WizardButton.BackButton)
    return b.isEnabled() and b.isVisible()


@pytest.mark.parametrize("kind,first,heading", FLOWS)
@pytest.mark.parametrize("origin", ORIGINS)
def test_entering_a_flow_keeps_the_run_and_labels_the_stepper(make_window, kind, first, heading, origin):
    win = make_window()
    run_steps = ids(win)
    win.jump_to(KEY_TO_ID[origin])
    run_state = win.state
    run_state.wizard_ui["marker"] = "my_run"
    assert win.start_setup(kind)
    assert win.currentId() == KEY_TO_ID[first]
    assert win.in_setup_subflow() and win.setup_origin_id() == KEY_TO_ID[origin]
    assert win.state is not run_state and win.state.workflow == kind
    assert ids(win) == [KEY_TO_ID[first], KEY_TO_ID["review"], KEY_TO_ID["launch"]]
    assert win.stepper.heading.text() == heading
    assert not win.stepper.return_button.isHidden()
    assert win.stepper.return_button.text().startswith("< Back to ")
    assert back_enabled(win)                                          # no dead end
    # Back goes straight to the page the flow was opened from, with the run restored
    win.back()
    assert win.currentId() == KEY_TO_ID[origin]
    assert not win.in_setup_subflow()
    assert win.state is run_state and win.state.workflow == "batch" and win.state.wizard_ui.get("marker") == "my_run"
    assert ids(win) == run_steps and win.stepper.heading.text() == "STEPS"
    assert win.stepper.return_button.isHidden()


@pytest.mark.parametrize("kind,first,heading", FLOWS)
def test_the_return_button_works_from_every_page_of_the_flow(make_window, kind, first, heading):
    win = make_window()
    win.jump_to(KEY_TO_ID["databases"])
    run_state = win.state
    assert win.start_setup(kind)
    for key in ("review", "launch", first):
        assert win.jump_to(KEY_TO_ID[key]) and win.currentId() == KEY_TO_ID[key]
        assert back_enabled(win)
    win.jump_to(KEY_TO_ID["launch"])
    win.stepper.return_button.click()
    assert win.currentId() == KEY_TO_ID["databases"] and win.state is run_state and not win.in_setup_subflow()


@pytest.mark.parametrize("kind,first,heading", FLOWS)
def test_stepper_clicks_navigate_inside_the_flow(make_window, kind, first, heading):
    win = make_window()
    win.jump_to(KEY_TO_ID["plausibility"])
    win.start_setup(kind)
    win.stepper.button(KEY_TO_ID["review"]).click()
    assert win.currentId() == KEY_TO_ID["review"]
    win.stepper.button(KEY_TO_ID[first]).click()
    assert win.currentId() == KEY_TO_ID[first]
    win.back()
    assert win.currentId() == KEY_TO_ID["plausibility"]


def test_edits_made_before_and_inside_the_flow_are_not_mixed_up(make_window):
    win = make_window()
    win.jump_to(KEY_TO_ID["databases"])
    win.state.wizard_ui["marker"] = 7
    assert win.start_setup("prepare-databases")
    assert "marker" not in win.state.wizard_ui and win.state.name == "databases"
    win.state.wizard_ui["marker"] = "inside"
    assert win.return_from_setup()
    assert win.state.wizard_ui.get("marker") == 7 and win.state.name == "demo"
    assert win.start_setup("prepare-site")                          # a second flow after the first works the same way
    assert win.return_from_setup() and win.state.wizard_ui.get("marker") == 7


def test_dirty_flag_and_visited_marks_come_back(make_window):
    win = make_window()
    win.jump_to(KEY_TO_ID["databases"])
    win._mark_dirty()
    visited = set(win._visited)
    win.start_setup("prepare-databases")
    assert not win.is_dirty() and KEY_TO_ID["samples"] not in win._visited
    win.return_from_setup()
    assert win.is_dirty() and win._visited >= visited


def test_both_flows_follow_the_same_pattern(make_window):
    win = make_window()
    seen = []
    for kind, first, heading in FLOWS:
        win.jump_to(KEY_TO_ID["plausibility"])
        win.start_setup(kind)
        seen.append((len(ids(win)), win.stepper.return_button.text(), back_enabled(win)))
        win.back()
    assert seen[0] == seen[1] == (3, "< Back to Plausibility", True)


def test_a_running_run_blocks_entering_a_flow(make_window, monkeypatch):
    win = make_window()
    win.jump_to(KEY_TO_ID["databases"])
    monkeypatch.setattr(win, "run_in_progress", lambda: True)
    assert not win.start_setup("prepare-databases") and not win.in_setup_subflow() and win.currentId() == KEY_TO_ID["databases"]


def test_opening_a_profile_inside_a_flow_drops_the_side_task(make_window):
    win = make_window()
    win.jump_to(KEY_TO_ID["databases"])
    win.start_setup("prepare-databases")
    win.set_wizard_state(WizardState(workflow="batch", name="other"))
    assert not win.in_setup_subflow() and win.stepper.heading.text() == "STEPS" and win.stepper.return_button.isHidden()
    assert len(ids(win)) > 3


def test_a_table_made_in_the_site_flow_goes_to_the_run_it_came_from(make_window, tmp_path):
    win = make_window()
    win.jump_to(KEY_TO_ID["plausibility"])
    run_state = win.state
    win.start_setup("prepare-site")
    table = tmp_path / "t.tsv"
    table.write_text("x\n")
    assert win.start_run_with_table(str(table))
    assert win.state is run_state and win.currentId() == KEY_TO_ID["plausibility"] and not win.in_setup_subflow()


def test_standalone_prepare_mode_is_labelled_and_navigable(make_window):
    win = make_window()
    win.jump_to(KEY_TO_ID["mode"])
    win.pages[KEY_TO_ID["mode"]]._radios["prepare"].setChecked(True)
    QApplication.processEvents()
    assert not win.in_setup_subflow()
    assert win.stepper.heading.text() == "STEPS - SET UP DATABASES"
    assert ids(win) == [KEY_TO_ID[k] for k in ("tutorial", "welcome", "mode", "prepare_dbs", "review", "launch")]
    win.stepper.button(KEY_TO_ID["review"]).click()
    assert win.currentId() == KEY_TO_ID["review"]
    win.stepper.button(KEY_TO_ID["mode"]).click()               # Mode is a clickable step: the way back to a run
    assert win.currentId() == KEY_TO_ID["mode"]
    win.pages[KEY_TO_ID["mode"]]._radios["batch"].setChecked(True)
    QApplication.processEvents()
    assert win.stepper.heading.text() == "STEPS" and KEY_TO_ID["samples"] in ids(win)
    win.next()
    win.back()
    assert win.currentId() == KEY_TO_ID["mode"]


def test_every_wizard_table_uses_the_shared_style(make_window):
    box = RegistryBox()
    assert box.table.verticalHeader().defaultSectionSize() == style.TABLE_ROW_HEIGHT
    assert box.table.horizontalHeader().height() == style.TABLE_HEADER_HEIGHT
    assert box.table.alternatingRowColors()
    from fillet.gui.launch_wizard.widgets.sample_table import SheetModel, make_table_view
    import inspect
    src = inspect.getsource(make_table_view)
    assert "style_table(" in src
    assert "QTableView::item" in style.build_qss("Dark Navy") and "QHeaderView::section" in style.build_qss("Dark Navy")


def test_registry_table_cells_are_aligned_and_padded(tmp_path, monkeypatch):
    from qtpy.QtCore import Qt
    from fillet.gui.launch_wizard.widgets import registry_box as rb
    box = RegistryBox()
    row = type("Row", (), dict(kind_label="NT BLAST database", id="nt-2026-07-20", badge="snapshot 2026-07-20 (manifest)",
                               path="/x/y", exists=True, how="discovered", notes=""))()
    box._rows = [row]
    box._rebuild()
    for c in range(5):
        item = box.table.item(0, c)
        align = int(item.textAlignment())
        if c in rb.CENTERED_COLUMNS:
            assert align & int(Qt.AlignmentFlag.AlignHCenter)
        else:
            assert align & int(Qt.AlignmentFlag.AlignLeft)
        assert box.table.columnWidth(c) >= box.table.horizontalHeader().minimumSectionSize()
    assert box.table.rowHeight(0) >= style.TABLE_ROW_HEIGHT
