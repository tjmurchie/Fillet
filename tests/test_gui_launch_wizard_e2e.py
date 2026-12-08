"""End-to-end check of the launch wizard: one live session clicked through every page for a batch run, one Advanced option
edited, the files saved, the profile reopened in a second window, and ``fillet run --profile P --check`` run in process.

Safety: the run is never started (no Save-and-run, no screen, nohup or terminal), and the process seams of
``fillet.wizard.runctl`` are replaced by functions that fail if called.
"""
from __future__ import annotations

import gzip
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QWizard  # noqa: E402

from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import optionrows as rows, runctl  # noqa: E402
from fillet.wizard.profile import load_profile, to_profile_dict  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

SHEET = (
    "library_id\tplatform\tr1_path\tr2_path\tis_control\tudg_treatment\tlatitude\tlongitude\tage_BP\n"
    "libA\tMiSeq\t{a1}\t{a2}\tFALSE\tnone\t50.1\t-120.2\t13000\n"
    "libB\tMiSeq\t{b1}\t\tFALSE\tnone\t50.2\t-120.3\t12000\n"
    "blank1\tMiSeq\t{c1}\t\tTRUE\t\t\t\t\n"
)


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _no_processes(monkeypatch):
    def refuse(*a, **k):
        pytest.fail("the end-to-end test must not start or ask any process: %r" % (a,))
    monkeypatch.setattr(runctl, "popen", refuse)
    monkeypatch.setattr(runctl, "run", refuse)


def settle(ms=220):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def type_into(field, text):
    field.edit.clear()
    QTest.keyClicks(field.edit, text)


def click(button):
    assert button.isEnabled(), button.text()
    QTest.mouseClick(button, Qt.MouseButton.LeftButton)


def _fixture_files(tmp_path):
    from test_wizard_sheetops import _mk
    reads = tmp_path / "reads"
    reads.mkdir()
    names = {}
    for key in ("a1", "a2", "b1", "c1"):
        path = reads / ("%s.fastq.gz" % key)
        with gzip.open(path, "wt") as fh:
            fh.write("@r1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n")
        names[key] = str(path)
    sheet = tmp_path / "inputs" / "batch_metadata.tsv"
    sheet.parent.mkdir()
    sheet.write_text(SHEET.format(**names), encoding="utf-8")
    nodes, names_dmp, nt, kraken = _mk(tmp_path)
    return str(sheet), nodes, names_dmp, nt, kraken


def _comparable(state):
    data = to_profile_dict(state)
    for key in ("modified", "created"):
        data.get("profile", {}).pop(key, None)
    return data


def test_one_live_session_through_every_page_then_save_reopen_and_check(tmp_path, monkeypatch):
    from fillet import cli
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    sheet, nodes, names, nt, kraken = _fixture_files(tmp_path)
    outdir = str(tmp_path / "results" / "e2e")
    win = FilletLaunchWizard(WizardState(workflow="batch"))
    win.resize(1280, 800)
    win.show()
    NEXT = win.button(QWizard.WizardButton.NextButton)
    try:
        assert win.currentId() == KEY_TO_ID["tutorial"]
        click(NEXT)
        assert win.currentId() == KEY_TO_ID["welcome"]
        click(NEXT)
        # Mode
        mode = win.pages[KEY_TO_ID["mode"]]
        assert win.currentId() == KEY_TO_ID["mode"] and mode.selected_mode() == "batch"
        QTest.keyClicks(mode.name_edit, "e2e")
        click(NEXT)
        # Databases
        dbs = win.pages[KEY_TO_ID["databases"]]
        assert win.currentId() == KEY_TO_ID["databases"]
        for field, value in ((dbs.nodes, nodes), (dbs.names, names), (dbs.blast, nt), (dbs.kraken, kraken)):
            type_into(field, value)
        settle(300)
        click(NEXT)
        # Samples
        samples = win.pages[KEY_TO_ID["samples"]]
        assert win.currentId() == KEY_TO_ID["samples"]
        type_into(samples.metadata_field, sheet)
        for _ in range(100):                     # the sheet loads on a worker after a short debounce; a busy host is slow
            settle(150)
            if samples.model().rowCount() == 3:
                break
        assert samples.model().rowCount() == 3
        click(NEXT)
        # Map (batch only): look, change nothing
        assert win.currentId() == KEY_TO_ID["map"]
        click(NEXT)
        # Fossil (optional, left empty), Plausibility, Key decisions: look, change nothing
        assert win.currentId() == KEY_TO_ID["fossil"]
        click(NEXT)
        assert win.currentId() == KEY_TO_ID["plausibility"]
        click(NEXT)
        assert win.currentId() == KEY_TO_ID["key-decisions"]
        click(NEXT)
        # Advanced: edit one common integer option
        advanced = win.pages[KEY_TO_ID["advanced"]]
        assert win.currentId() == KEY_TO_ID["advanced"]
        rec = next(r for r in rows.advanced_records("batch") if r.level == "common" and rows.editor_kind(r) == "int")
        section = advanced.sections()[rec.group]
        section.set_expanded(True)
        base = rows.get_value(WizardState(workflow="batch"), rec) or 0
        row = section.row_for(rec.id)
        row.editor().setText(str(base + 7))
        row.editor().editingFinished.emit()
        assert win.state.options[rec.id] == base + 7
        click(NEXT)
        # Compute: the output folder
        compute = win.pages[KEY_TO_ID["compute"]]
        assert win.currentId() == KEY_TO_ID["compute"]
        type_into(compute.row("outdir").editor(), outdir)
        settle(300)
        click(NEXT)
        # Review
        review = win.pages[KEY_TO_ID["review"]]
        assert win.currentId() == KEY_TO_ID["review"]
        win.runner.run_now()
        assert win.runner.wait_idle(20)
        settle(300)
        gui_report = win.report
        assert gui_report is not None and review.report() is gui_report
        assert "3 libraries" in review.summary_text and "fillet batch" in review.summary_text
        assert "-m fillet.cli batch" in review.previews["command"].text()
        assert (rec.label or rec.id) in " ".join(l.text() for l in review.changed_labels)
        assert review.facts_text.endswith("Runtime estimate: not available yet.") and "inputs" in review.facts_text
        click(NEXT)
        # Save and launch: choose the folder and press Save
        launch_page = win.pages[KEY_TO_ID["launch"]]
        assert win.currentId() == KEY_TO_ID["launch"]
        folder = tmp_path / "files"
        type_into(launch_page.folder, str(folder))
        settle(100)
        assert launch_page.name_edit.text() == "e2e"
        click(launch_page.save_button)
        names_written = sorted(p.name for p in folder.iterdir())
        assert names_written == ["e2e.README.md", "e2e.fillet_run.manifest.json", "e2e.fillet_run.toml", "launch_e2e.sh"], names_written
        profile = str(folder / "e2e.fillet_run.toml")
        assert win.state.profile_path == profile and not win.is_dirty()
        first = _comparable(win.state)
    finally:
        win.close_forced()

    # Reopen in a second window: the same state comes back.
    second = FilletLaunchWizard(profile_path=profile, validate_fn=lambda s, tiers=(), **k: gui_report)
    try:
        assert second.state.name == "e2e" and second.state.workflow == "batch"
        assert second.state.options[rec.id] == base + 7
        assert _comparable(second.state) == first
        assert second.state.options["blast-db-dir"] == nt and second.state.options["outdir"] == outdir
    finally:
        second.close_forced()

    # The same profile through the command line entry point (quick tiers: no tool version calls on a busy host).
    import io
    from contextlib import redirect_stdout
    buf = io.StringIO()
    with redirect_stdout(buf):
        try:
            code = cli.main(["run", "--profile", profile, "--check", "--tiers", "cheap,medium"])
        except SystemExit as exc:
            code = exc.code
    code = int(code or 0)
    assert code == (1 if load_and_validate(profile, ("cheap", "medium")).errors else 0)
    assert "error(s)" in buf.getvalue()


def _walk_and_save(state, folder, monkeypatch):
    """Click Next from the first page to the Save-and-launch page (recording every page), then press Save."""
    win = FilletLaunchWizard(state)
    win.resize(1280, 800)
    win.show()
    NEXT = win.button(QWizard.WizardButton.NextButton)
    visited = [win.currentId()]
    try:
        for _ in range(len(KEY_TO_ID)):
            if win.currentId() == KEY_TO_ID["launch"]:
                break
            click(NEXT)
            settle(120)
            visited.append(win.currentId())
        assert win.currentId() == KEY_TO_ID["launch"]
        page = win.pages[KEY_TO_ID["launch"]]
        page.folder.set_path(str(folder))
        settle(100)
        click(page.save_button)
        written = sorted(p.name for p in Path(folder).iterdir())
        assert win.state.profile_path and not win.is_dirty()
        return visited, written, win.page_order()
    finally:
        win.close_forced()


def _expected_pages(workflow):
    from fillet.gui.launch_wizard.window import PAGE_SPECS
    # the Simulation step is conditional (only when the samples are marked as a simulated dataset): none of these scenarios is
    return [pid for pid, key, _t, _s, _st, flows in PAGE_SPECS if (flows is None or workflow in flows) and key != "simulation"]


@pytest.mark.parametrize("scenario", ["batch_minimal", "metagenome_pe_fastq", "classify_tabular", "prepare_databases"])
def test_each_workflow_clicks_through_every_page_to_save(tmp_path, monkeypatch, scenario):
    import wizard_golden_support as support
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    state = support.SCENARIOS[scenario]()
    state.launch.pop("python", None)
    folder = tmp_path / "files"
    visited, written, order = _walk_and_save(state, folder, monkeypatch)
    assert visited == _expected_pages(state.workflow), (visited, order)
    name = state.name
    assert {name + ".README.md", name + ".fillet_run.toml"} <= set(written), written
    assert [w for w in written if w.endswith(".sh")], written
    reloaded = load_profile(str(folder / (name + ".fillet_run.toml")))
    assert reloaded.workflow == state.workflow


def test_main_window_run_button_opens_one_wizard(tmp_path, monkeypatch):
    """The toolbar Run button opens the wizard (non-modal, one window, raised when open); the old dialog is a menu entry."""
    from qtpy.QtWidgets import QPushButton
    from fillet.gui import main_window as mw
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    legacy_calls = []
    monkeypatch.setattr(mw.FilletMainWindow, "run_analysis_dialog", lambda self: legacy_calls.append(1))
    win = mw.FilletMainWindow()
    try:
        button = next(b for b in win.findChildren(QPushButton) if b.text() == "Run…")
        QTest.mouseClick(button, Qt.MouseButton.LeftButton)
        wizard = win._launch_wizard
        assert wizard is not None and wizard.isVisible() and not wizard.isModal()
        assert isinstance(wizard, FilletLaunchWizard) and not legacy_calls
        assert wizard.open_results_handler == win.open_db
        QTest.mouseClick(button, Qt.MouseButton.LeftButton)
        assert win._launch_wizard is wizard
        assert len([w for w in win.findChildren(FilletLaunchWizard)]) == 1
        wizard.close_forced()
        QTest.qWait(50)
        win.open_launch_wizard()
        assert win._launch_wizard is not wizard and win._launch_wizard.isVisible()
        win._launch_wizard.close_forced()
    finally:
        win.close()


def test_main_window_menu_entries_and_shortcut(tmp_path, monkeypatch):
    from qtpy.QtGui import QKeySequence
    from qtpy.QtWidgets import QAction
    from fillet.gui import main_window as mw
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    calls = []
    monkeypatch.setattr(mw.FilletMainWindow, "run_analysis_dialog", lambda self: calls.append("legacy"))
    win = mw.FilletMainWindow()
    try:
        actions = {a.text().replace("&", ""): a for a in win.findChildren(QAction) if a.text()}
        assert "New analysis (launch wizard)…" in actions and "Open run profile…" in actions
        assert "Legacy run dialog…" in actions
        wanted = QKeySequence("Ctrl+Shift+N")
        owners = [a for a in win.findChildren(QAction) if a.shortcut() == wanted]
        assert owners == [actions["New analysis (launch wizard)…"]]
        try:
            from qtpy.QtGui import QShortcut
        except ImportError:     # pragma: no cover
            from qtpy.QtWidgets import QShortcut
        assert not [s for s in win.findChildren(QShortcut) if s.key() == wanted]
        actions["Legacy run dialog…"].trigger()
        assert calls == ["legacy"]
        # Open run profile: the chosen file reaches the wizard
        from fillet.wizard import launch
        import wizard_golden_support as support
        state = support.batch_minimal()
        paths = launch.write_artifacts(state, str(tmp_path / "f"))
        profile = next(str(p) for p in paths if str(p).endswith(".toml"))
        monkeypatch.setattr(mw.QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (profile, "")))
        actions["Open run profile…"].trigger()
        wizard = win._launch_wizard
        assert wizard is not None and wizard.state.name == "minimal" and wizard.state.profile_path == profile
        wizard.close_forced()
    finally:
        win.close()


def load_and_validate(profile, tiers):
    from fillet.wizard.validate import validate
    return validate(load_profile(profile), tiers=tiers)


def test_cli_and_window_report_the_same_findings_for_the_saved_profile(tmp_path, monkeypatch):
    """The window's validator and ``fillet run --check`` call the same function: identical issue lists."""
    from fillet.wizard import runner
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    sheet, nodes, names, nt, kraken = _fixture_files(tmp_path)
    state = WizardState(workflow="batch", name="same")
    for key, value in (("metadata", sheet), ("nodes", nodes), ("names", names), ("blast-db-dir", nt), ("kraken-db", kraken),
                       ("outdir", str(tmp_path / "res"))):
        state.set_option(key, value)
    folder = tmp_path / "f"
    from fillet.wizard import launch
    paths = launch.write_artifacts(state, str(folder))
    win = FilletLaunchWizard(load_profile(str(paths[0])))
    try:
        win.restart()
        win.runner.run_now()
        assert win.runner.wait_idle(20)
        settle(200)
        cli_report = runner.check_state(load_profile(str(paths[0])), ("cheap", "medium"))
        assert win.report.lines() == cli_report.lines()
    finally:
        win.close_forced()
