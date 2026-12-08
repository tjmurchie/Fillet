"""Samples step: the simulation mark is at the top and visible in every workflow; the Fill this monitor button/F11 is robust; the simulation
file templates load through the engine's own readers."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QRect, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import simulation as sim  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import sim_files  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.wizard import simtable as st  # noqa: E402
from fillet.wizard import simtemplates as tpl  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _pump(n: int = 6) -> None:
    for _ in range(n):
        QApplication.processEvents()


def _window(workflow: str = "batch", size=(1100, 750)) -> FilletLaunchWizard:
    w = FilletLaunchWizard(WizardState(workflow=workflow, name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    w.resize(*size)
    w.show()
    _pump()
    w.jump_to(KEY_TO_ID["samples"])
    _pump()
    return w


# ------------------------------------------------------------------------------------------------ bug 1: the simulation mark

@pytest.mark.parametrize("workflow", ["batch", "metagenome", "classify"])
@pytest.mark.parametrize("size", [(1400, 900), (1100, 700)])
def test_simulation_mark_is_visible_at_the_top_in_every_workflow(workflow, size):
    w = _window(workflow, size)
    try:
        page = w.pages[KEY_TO_ID["samples"]]
        if workflow == "batch":
            page._model.set_sheet(Sheet(columns=["library_id", "sample_id", "platform", "r1_path"],
                                        rows=[["L%d" % i, "S%d" % i, "NovaSeqX", "/x/a%d.fq.gz" % i] for i in range(12)], edited=False, source=None))
            _pump()
        assert page.sim_check.isVisibleTo(page)
        assert page.sim_check.height() > 0 and page.sim_check.width() > 0
        # at the top of the scrolling content, inside the first screenful (not under the table)
        y = page.sim_check.mapTo(page._content, page.sim_check.rect().bottomLeft()).y()
        assert y < page._scroll.viewport().height()
        assert page.sim_check.mapTo(page._content, page.sim_check.rect().topLeft()).y() < 150
        assert page.sim_info.isVisibleTo(page) and "Simulation step" in page.sim_info.text()
        page.sim_check.setChecked(True)
        _pump()
        assert page.sim_box.isVisibleTo(page) and page.sim_box.height() > 0
        for b in page.sim_template_buttons.values():
            assert b.isVisibleTo(page)
    finally:
        w.close_forced()


def test_ticking_the_mark_adds_and_removes_the_simulation_step():
    w = _window("batch")
    try:
        page = w.pages[KEY_TO_ID["samples"]]
        sim_id = KEY_TO_ID["simulation"]
        assert sim_id not in w.page_order()
        page.sim_check.setChecked(True)
        _pump()
        order = w.page_order()
        assert sim_id in order and order.index(sim_id) == order.index(KEY_TO_ID["samples"]) + 1
        page.sim_check.setChecked(False)
        _pump()
        assert sim_id not in w.page_order()
    finally:
        w.close_forced()


# ------------------------------------------------------------------------------------------------ bug 2: fill this monitor

LEFT = QRect(0, 0, 1920, 1080)
RIGHT = QRect(1920, 0, 1920, 1080)


@pytest.fixture
def two_monitors(monkeypatch):
    """Qt sees ONE 3840x1080 screen; the X server knows two 1920x1080 monitors side by side."""
    from fillet.gui import monitors as mon
    ms = [mon.Monitor(QRect(LEFT), True, "L", "mock", QRect(LEFT)), mon.Monitor(QRect(RIGHT), False, "R", "mock", QRect(RIGHT))]
    monkeypatch.setattr(mon, "monitors", lambda: [mon.Monitor(m.rect, m.primary, m.name, m.source, m.avail) for m in ms])
    return ms


def _frame(w):
    return QRect(w.frameGeometry())


def test_window_is_a_plain_toplevel_not_a_dialog_type():
    w = _window()
    try:
        assert w.isWindow()
        assert (w.windowFlags() & Qt.WindowType.WindowType_Mask) == Qt.WindowType.Window
    finally:
        w.close_forced()


def test_fill_uses_no_real_full_screen_state(two_monitors):
    w = _window()
    try:
        w.move(RIGHT.x() + 100, 100)
        _pump()
        w.toggle_full_screen()
        _pump()
        assert not w.isFullScreen() and w._is_full()
    finally:
        w.close_forced()


def test_window_on_the_right_monitor_fills_exactly_the_right_monitor(two_monitors):
    w = _window(size=(1000, 700))
    try:
        w.move(RIGHT.x() + 200, 150)
        _pump()
        before = QRect(w.geometry())
        assert w.toggle_full_screen() is True
        _pump()
        assert _frame(w) == RIGHT
        w.toggle_full_screen()
        _pump()
        assert w.geometry() == before and not w._is_full()
    finally:
        w.close_forced()


def test_window_on_the_left_monitor_fills_exactly_the_left_monitor(two_monitors):
    w = _window(size=(1000, 700))
    try:
        w.move(300, 100)
        _pump()
        before = QRect(w.geometry())
        w.toggle_full_screen()
        _pump()
        assert _frame(w) == LEFT
        w.toggle_full_screen()
        _pump()
        assert w.geometry() == before
    finally:
        w.close_forced()


def test_centre_in_the_gap_falls_back_to_the_nearest_monitor(monkeypatch):
    from fillet.gui import monitors as mon
    gap_left = QRect(0, 0, 1920, 1080)
    gap_right = QRect(2020, 0, 1920, 1080)            # a 100 px unused strip between the panels
    ms = [mon.Monitor(gap_left, True, "L", "mock", QRect(gap_left)), mon.Monitor(gap_right, False, "R", "mock", QRect(gap_right))]
    monkeypatch.setattr(mon, "monitors", lambda: list(ms))
    w = _window(size=(600, 500))
    try:
        w.move(1970 - w.frameGeometry().width() // 2, 100)     # centre at x = 1970, inside the 100 px gap
        _pump()
        c = w.frameGeometry().center()
        assert mon.monitor_at(c) is None
        w.toggle_full_screen()
        _pump()
        f = _frame(w)
        assert f in (gap_left, gap_right)              # one whole monitor, never both
    finally:
        w.close_forced()


def test_maximised_window_fills_the_monitor_not_the_whole_screen_and_comes_back_maximised(two_monitors):
    w = _window()
    try:
        w.move(RIGHT.x() + 100, 100)
        _pump()
        w.showMaximized()
        _pump()
        if not w.isMaximized():
            pytest.skip("this platform plugin does not maximise")
        w.toggle_full_screen()
        _pump()
        assert not w.isMaximized() and not w.isFullScreen()
        assert w._is_full() and w.frameGeometry().width() <= 1920 + 2
        w.toggle_full_screen()
        _pump()
        assert w.isMaximized() and not w._is_full()
    finally:
        w.close_forced()


def test_samples_button_finds_the_wizard_and_toggles_and_stays_in_sync(two_monitors):
    w = _window()
    try:
        page = w.pages[KEY_TO_ID["samples"]]
        assert page.wizard() is w and page._window() is w and hasattr(w, "toggle_full_screen")
        assert page.fullscreen_button.text() == "Fill this monitor (F11)"
        before = QRect(w.geometry())
        QTest.mouseClick(page.fullscreen_button, Qt.MouseButton.LeftButton)
        _pump()
        assert w._is_full() and page.fullscreen_button.isChecked()
        QTest.mouseClick(page.fullscreen_button, Qt.MouseButton.LeftButton)
        _pump()
        assert not w._is_full() and not page.fullscreen_button.isChecked()
        assert w.geometry() == before
    finally:
        w.close_forced()


def test_f11_shortcut_exists_and_buttons_on_both_pages_follow(two_monitors):
    w = _window()
    try:
        assert sum(1 for sc in w._shortcuts if sc.key().toString() == "F11") == 1
        w.toggle_full_screen()
        _pump()
        assert w._is_full()
        for pid in (KEY_TO_ID["samples"], KEY_TO_ID["map"]):
            btn = getattr(w.pages[pid], "fullscreen_button", None)
            assert btn is not None and btn.isChecked() and btn.text() == "Fill this monitor (F11)"
            assert "fill the monitor it is on" in btn.toolTip()
        w.toggle_full_screen()
        _pump()
        assert not any(getattr(w.pages[p], "fullscreen_button").isChecked() for p in (KEY_TO_ID["samples"], KEY_TO_ID["map"]))
    finally:
        w.close_forced()


def test_a_monitor_that_was_not_covered_says_so(two_monitors, monkeypatch):
    w = _window()
    try:
        notes = []
        w.fullScreenNote.connect(notes.append)
        w.toggle_full_screen()
        _pump()
        monkeypatch.setattr(w, "_covers_screen", lambda: False)
        w._verify_full_screen(True)
        assert notes and "did not let the wizard fill" in notes[-1]
        assert "did not let the wizard fill" in w.pages[KEY_TO_ID["samples"]].edit_message
    finally:
        w.close_forced()


def test_a_window_that_did_not_change_state_says_so():
    w = _window()
    try:
        notes = []
        w.fullScreenNote.connect(notes.append)
        w._verify_full_screen(True)                 # asked to fill, but the window is normal
        assert notes and "did not start to fill" in notes[-1]
    finally:
        w.close_forced()


def test_user_maximising_while_filled_overrides_the_fill(two_monitors):
    w = _window()
    try:
        w.toggle_full_screen()
        _pump()
        w.showMaximized()
        _pump()
        if not w.isMaximized():
            pytest.skip("this platform plugin does not maximise")
        assert not w._is_full()
    finally:
        w.close_forced()


def test_page_outside_a_wizard_reports_instead_of_failing_silently():
    page = SamplesPage()
    page.set_state(WizardState(workflow="batch", name="demo"))
    page.fullscreen_button.click()
    assert not page.fullscreen_button.isChecked()
    assert "wizard window" in page.edit_message


def test_closing_while_filled_does_not_remember_the_filled_size(tmp_path, monkeypatch, two_monitors):
    w = _window()
    try:
        saved = []
        w.toggle_full_screen()
        _pump()
        assert w._is_full()
        monkeypatch.setattr("fillet.gui.launch_wizard.window.QSettings", lambda *a, **k: saved.append(1) or None)
        w._save_geometry()
        assert not saved
    finally:
        w.close_forced()


# ------------------------------------------------------------------------------------------------ bug 3: templates

def test_manifest_template_loads_through_the_real_loader(tmp_path):
    for name in ("m.csv", "m.tsv"):
        path = tmp_path / name
        tpl.write_template(tpl.MANIFEST, str(path))
        man = sim.load_ground_truth_manifest(path)
        assert man.accessions == [a for a, _s, _t in tpl.EXAMPLE_MANIFEST_ROWS]
        assert man.lookup("NC_007596.2") == ("37349", "Mammuthus primigenius")
        assert not man.conflicts
    readme = tmp_path / "README_m.txt"
    assert readme.is_file() and "REQUIRED" in readme.read_text() and "accession" in readme.read_text()


def test_manifest_template_header_is_what_the_wizard_writes():
    first = tpl.manifest_template_text().splitlines()[0]
    assert first.split(",") == list(st.MANIFEST_HEADER)


def test_metadata_template_parses_and_every_key_is_described(tmp_path):
    path = tmp_path / "meta.tsv"
    tpl.write_template(tpl.METADATA, str(path))
    data = sim.parse_simulation_metadata_file(path)
    assert data == tpl.EXAMPLE_METADATA
    text = path.read_text()
    for key in tpl.sm.FIELD_KEYS:
        assert key in text


def test_metadata_template_choice_lists_are_semicolon_separated_and_keep_comma_choices_intact():
    text = tpl.metadata_template_text()
    assert "separated here by semicolons" in text
    comma_choices = [c for f in tpl.sm.FIELDS for c in f.choices if "," in c]
    assert "Briggs-Johnson, double-stranded library" in comma_choices
    for c in comma_choices:
        assert c in text                       # the whole choice, not split at its comma
    line = next(ln for ln in text.splitlines() if ln.startswith("# Damage model."))
    assert "; Briggs-Johnson, double-stranded library;" in line
    damage = tpl.sm.FIELD_BY_KEY["damage_model"]
    assert tpl.EXAMPLE_METADATA["damage_model"] in damage.choices
    for key, value in tpl.EXAMPLE_METADATA.items():
        f = tpl.sm.FIELD_BY_KEY[key]
        if f.choices:
            assert value in f.choices


def test_design_template_loads_into_the_simulation_table(tmp_path):
    path = tmp_path / "design.tsv"
    tpl.write_template(tpl.DESIGN, str(path))
    sheet, _notes = st.read_table(str(path))
    assert len(st.content_rows(sheet)) == 1


def test_check_names_the_missing_columns(tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("organism,count\nBison bison,5\n")
    res = tpl.check_manifest_file(str(bad))
    assert not res.ok and res.offers_template and "accession" in res.missing
    assert "accession" in res.message and "template" in res.message
    nospp = tmp_path / "nospp.csv"
    nospp.write_text("accession,reads\nNC_1.1,5\n")
    res = tpl.check_manifest_file(str(nospp))
    assert not res.ok and any("taxid" in m for m in res.missing)
    good = tmp_path / "good.csv"
    tpl.write_template(tpl.MANIFEST, str(good))
    assert tpl.check_manifest_file(str(good)).ok
    badmeta = tmp_path / "bad.tsv"
    badmeta.write_text("sim_tool gargammel\n")
    assert not tpl.check_metadata_file(str(badmeta)).ok


def test_samples_page_template_button_writes_a_file_and_does_not_select_it(tmp_path, monkeypatch):
    w = _window()
    try:
        page = w.pages[KEY_TO_ID["samples"]]
        page.sim_check.setChecked(True)
        _pump()
        target = tmp_path / "ground_truth_manifest_TEMPLATE.csv"
        monkeypatch.setattr(sim_files, "save_dialog", lambda *a, **k: (str(target), ""))
        page.sim_template_buttons["simulation-ground-truth-manifest"].click()
        assert target.is_file() and sim.load_ground_truth_manifest(target).accessions
        assert str(target) in page.sim_template_note.text()
        assert page._sim_fields["simulation-ground-truth-manifest"].text() == ""     # example rows are never chosen for the run
        page._sim_fields["simulation-ground-truth-manifest"].set_path(str(tmp_path / "nothing.csv"))
        page._refresh_sim_status("simulation-ground-truth-manifest")
        assert "does not exist" in page._sim_status["simulation-ground-truth-manifest"].text()
    finally:
        w.close_forced()


def test_format_help_dialog_lists_the_columns():
    w = _window()
    try:
        page = w.pages[KEY_TO_ID["samples"]]
        page.sim_check.setChecked(True)
        dlg = sim_files.show_format_help(page)
        _pump()
        assert dlg.isVisible()
        html = tpl.format_help_html()
        assert "accession" in html and "taxid" in html and "key&lt;TAB&gt;value" in html
        dlg.close()
    finally:
        w.close_forced()


def test_simulation_step_has_template_buttons_and_check_names_a_bad_picked_file(tmp_path, monkeypatch):
    w = _window()
    try:
        samples = w.pages[KEY_TO_ID["samples"]]
        samples.sim_check.setChecked(True)
        _pump()
        page = w.pages[KEY_TO_ID["simulation"]]
        assert set(page.template_buttons) == {tpl.MANIFEST, tpl.METADATA, tpl.DESIGN}
        bad = tmp_path / "bad.csv"
        bad.write_text("organism,count\nBison bison,5\n")
        w.state.set_option("simulation-ground-truth-manifest", str(bad))
        page._state = w.state
        items = page._picked_file_items()
        assert items and "accession" in items[0][1]
        target = tmp_path / "t.tsv"
        monkeypatch.setattr(sim_files, "save_dialog", lambda *a, **k: (str(target), ""))
        page.template_buttons[tpl.DESIGN].click()
        assert target.is_file() and "Template written" in page.note
    finally:
        w.close_forced()
