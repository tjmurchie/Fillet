"""Set up a site, end to end with fakes: the Site page's Build button hands the script to the Save and launch page, the
(faked) build writes its table, and the finished table is registered as a ``regional_table`` and offered to a new run.

Safety: no process is ever started. Both process seams of ``fillet.wizard.runctl`` (popen, run) are replaced by a
recorder, the build's output is written into the console log and the table by the test itself, the registry lives in a
temporary file (``FILLET_DB_REGISTRY``), ``sitegeo.flyguide_dir`` is faked and nothing is downloaded.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import plausmodel as pm  # noqa: E402
from fillet.wizard import runctl, sitegeo  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.profile import to_profile_dict  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)


class Recorder:
    """Stands in for the process seams: records the calls, starts nothing."""

    def __init__(self):
        self.popen_calls, self.run_calls = [], []

    def popen(self, argv, **kw):
        self.popen_calls.append(list(argv))
        return subprocess.CompletedProcess(argv, 0)

    def run(self, argv, **kw):
        self.run_calls.append(list(argv))
        if argv[:2] == ["screen", "-ls"]:
            return subprocess.CompletedProcess(argv, 0, stdout="No Sockets found.\n", stderr="")
        return subprocess.CompletedProcess(argv, 0, stdout="Started in the screen session.\n", stderr="")


@pytest.fixture
def procs(monkeypatch):
    rec = Recorder()
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    return rec


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def make_window():
    made = []

    def build(state=None):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def settle(ms=120):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def _site_window(make_window, tmp_path, name="yk"):
    """The window on the Site page with a Yukon point, 14,000 years, writing into tmp/out."""
    win = make_window()
    assert win.start_setup("prepare-site")
    settle()
    page = win.pages[KEY_TO_ID["site"]]
    page.name_edit.setText(name)
    page.name_edit.textEdited.emit(name)
    page.map.pointChanged.emit(64.06, -139.43)
    page.age._set_from_user(14000)
    page.folder.set_path(str(tmp_path / "out"), emit=True)
    settle()
    return win, page


def _build(win, page):
    launch = win.pages[KEY_TO_ID["launch"]]
    launch.monitor_delay_ms = 0
    launch.notify = lambda title, text: pytest.fail("unexpected notice: %s: %s" % (title, text))
    launch.confirm_warnings = lambda warnings: True
    assert page.build_table() is True
    return launch


def _finish(launch, tmp_path, name, rows, code=0, header="taxon\tweight\n"):
    """What the script would leave behind: the table, its provenance and the exit code."""
    out = tmp_path / "out"
    table = out / ("%s.regional_taxa.tsv" % name)
    table.write_text(header + "".join("%s\t1.0\n" % r for r in rows))
    (out / ("%s.regional_taxa.provenance.json" % name)).write_text(json.dumps({"gbif": False}))
    log = Path(runctl.console_log_path("", str(out), name, "prepare-site"))
    with open(log, "a", encoding="utf-8") as fh:
        fh.write("[run ] Step 1: build the site plausibility table\n[fillet plausibility] %d taxa written\n" % len(rows))
    sdir = Path(runctl.state_dir(str(out), name))
    sdir.mkdir(parents=True, exist_ok=True)
    (sdir / "started").write_text("2026-01-01T00:00:00\n")
    (sdir / "exit_code").write_text("%d\n" % code)
    launch.console._poll_attached()
    settle()
    return table


def test_build_button_saves_the_files_and_starts_the_script(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    assert page.build_button.isEnabled()
    launch = _build(win, page)
    script = str(tmp_path / "out" / "prepare_site_yk.sh")
    assert win.currentId() == KEY_TO_ID["launch"] and os.path.isfile(script)
    assert procs.popen_calls == [] and procs.run_calls == [["screen", "-ls"], ["bash", script, "--screen"]]
    assert launch.console.mode() == "attached" and launch.console.progress.prepare_steps == 1
    assert "Stopping is safe" in launch.console.note.text()
    profile = [p for p in os.listdir(tmp_path / "out") if p.endswith(".fillet_run.toml")]
    assert profile and "[site]" in (tmp_path / "out" / profile[0]).read_text()
    text = (tmp_path / "out" / "prepare_site_yk.sh").read_text()
    assert "fillet.cli" in text and "plausibility" in text and "--point=64.06,-139.43" in text and "regional_table" in text


def test_a_finished_build_registers_a_regional_table_and_hands_it_to_a_run(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)
    site_state = win.state
    table = _finish(launch, tmp_path, "yk", ["Rangifer tarandus", "Salix", "Poa"])
    entries = dbregistry.load().entries
    assert [(e.id, e.kind, e.path) for e in entries] == [("site_yk", "regional_table", str(table))]
    assert "64.06,-139.43" in entries[0].notes and "age=14000" in entries[0].notes
    assert "Site table ready with 3 taxa" in launch.registered_label.text() and "site_yk" in launch.registered_label.text()
    assert launch.table_button.isVisibleTo(launch) and launch.table_button.text() == "Use this site table in a new run"
    assert procs.popen_calls == []

    launch.table_button.click()
    settle()
    assert win.state is not site_state and win.state.workflow == "batch" and win.currentId() == KEY_TO_ID["plausibility"]
    assert win.state.options["regional-taxa"] == str(table) and not win.state.get_option("per-sample-plausibility")
    assert pm.mode_of(win.state) == pm.MODE_REGIONAL
    assert to_profile_dict(win.state)["plausibility"]["regional-taxa"] == str(table)
    # the offer does not follow the user into the new run
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    assert not launch.table_button.isVisibleTo(launch)


def test_the_registry_entry_the_script_made_is_updated_not_duplicated(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)
    table = tmp_path / "out" / "yk.regional_taxa.tsv"
    table.write_text("taxon\tweight\nA\t1\n")
    dbregistry.register(str(table), "regional_table", entry_id="site_yk", how="built_by_fillet")      # the script's own step
    _finish(launch, tmp_path, "yk", ["A", "B"])
    assert [e.id for e in dbregistry.load().entries] == ["site_yk"]
    assert "Registered as site_yk" in launch.registered_label.text()


def test_an_empty_table_is_not_registered_and_not_offered(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)
    _finish(launch, tmp_path, "yk", [])
    assert dbregistry.load().entries == []
    assert "no taxa" in launch.registered_label.text() and not launch.table_button.isVisibleTo(launch)


def test_a_failed_build_offers_nothing(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)
    _finish(launch, tmp_path, "yk", ["A"], code=1)
    assert dbregistry.load().entries == []
    assert not launch.table_button.isVisibleTo(launch) and not launch.registered_label.isVisibleTo(launch)


def test_a_registry_failure_is_only_a_note(make_window, procs, tmp_path, monkeypatch):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)

    def broken(*a, **k):
        raise dbregistry.RegistryError("the registry is read-only")

    monkeypatch.setattr(dbregistry, "register", broken)
    _finish(launch, tmp_path, "yk", ["A", "B"])
    assert "was not registered" in launch.registered_label.text() and "read-only" in launch.registered_label.text()
    assert launch.table_button.isVisibleTo(launch)              # the table itself is still usable


def test_the_plausibility_page_lists_the_new_table_afterwards(make_window, procs, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    launch = _build(win, page)
    table = _finish(launch, tmp_path, "yk", ["A", "B"])
    assert launch.start_run_with_table() is True
    settle()
    assert win.jump_to(KEY_TO_ID["plausibility"])
    settle()
    plaus = win.pages[KEY_TO_ID["plausibility"]]
    assert plaus.site_combo.count() == 1 and plaus.site_combo.currentData() == str(table)
    assert plaus.radio_regional.isChecked()


def test_the_build_is_refused_while_a_run_is_going_in_the_window(make_window, monkeypatch, tmp_path):
    win, page = _site_window(make_window, tmp_path)
    monkeypatch.setattr(type(win), "run_in_progress", lambda self: True)
    before = win.state
    assert win.start_run_with_table(str(tmp_path / "x.tsv")) is False and win.state is before
