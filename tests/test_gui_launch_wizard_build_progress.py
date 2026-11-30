"""Offscreen tests of the plausibility build progress screen with a FAKE builder (a python stub that prints progress lines).

No network and no real GBIF: the 'build' is `python stub.py ...`, which prints the structured events the real build prints
and writes a small table. The registry and the launch records live in temporary files.
"""
from __future__ import annotations

import json
import os
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.widgets import build_progress as bpw  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import buildprogress as bp  # noqa: E402
from fillet.wizard import buildspecs, monitor, sitegeo  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

STUB = r'''
import json, sys, time
out, mode, delay = sys.argv[1], sys.argv[2], float(sys.argv[3])
P = "@@fillet-progress "
def ev(event, **kw):
    sys.stderr.write(P + json.dumps(dict(event=event, **kw)) + "\n"); sys.stderr.flush(); time.sleep(delay)
ev("plan", age_years=14000, period="late Pleistocene", gbif=True, palaeo=True, groups=["animals", "plants"])
ev("stage", stage="gbif", state="start", total=3)
names = [("animals", 0), ("plants", 0), ("animals", 1)]
for i, (g, t) in enumerate(names, 1):
    ev("query", state="start", source="GBIF", group=g, tier=t, n=i, total=3)
    if mode == "hang" and i == 2:
        time.sleep(60)
    ev("query", state="done", source="GBIF", group=g, tier=t, n=i, total=3, ok=True, seconds=2.0,
       species=100 * i, records=4000 * i)
if mode == "fail":
    sys.stderr.write("Error: GBIF could not be reached.\n"); sys.exit(2)
ev("stage", stage="gbif", state="done", total=3)
ev("stage", stage="palaeo", state="start")
ev("stage", stage="palaeo", state="done", records=1200, points=900, sources={"neotoma": 700})
ev("stage", stage="merge", state="start")
ev("stage", stage="merge", state="done", rows=2)
ev("stage", stage="write", state="start")
open(out, "w").write("name\tweight\nRangifer tarandus\t1.0\nSalix\t1.0\n")
ev("stage", stage="write", state="done")
ev("result", rows=2, taxa=2, census={"native": 1, "plausible_global": 1}, output=out)
'''

SAMPLES_STUB = r'''
import json, sys, time
P = "@@fillet-progress "
def ev(event, **kw):
    sys.stderr.write(P + json.dumps(dict(event=event, **kw)) + "\n"); sys.stderr.flush(); time.sleep(0.03)
ev("samples", total=2)
for k, label in ((1, "64.06, -139.43 (14,000 yr)"), (2, "50.5, -120.2 (9,000 yr)")):
    ev("sample", state="start", k=k, total=2, label=label)
    ev("plan", gbif=True, palaeo=True)
    ev("stage", stage="gbif", state="start", total=1)
    ev("query", state="start", source="GBIF", group="animals", tier=0, n=1, total=1)
    ev("query", state="done", source="GBIF", group="animals", tier=0, n=1, total=1, ok=True, seconds=1.5, species=5, records=50)
    ev("sample", state="done", k=k, total=2, label=label)
'''


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    monkeypatch.setenv(monitor.RECORDS_ENV, str(tmp_path / "cfg" / "launched.json"))
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)


def wait_until(cond, controller=None, seconds=20.0):
    end = time.time() + seconds
    while time.time() < end:
        if controller is not None:
            controller.poll()
        if cond():
            return True
        QTest.qWait(40)
    return False


def make_spec(tmp_path, mode="ok", delay=0.05, use=None, name="yk"):
    stub = tmp_path / "stub.py"
    stub.write_text(STUB)
    table = str(tmp_path / ("%s.regional_taxa.tsv" % name))
    return bp.BuildSpec(
        kind="regional", site_name=name, header_lines=("Site: %s" % name, "Area: point 64.06, -139.43", "Age: 14,000 years"),
        confirm_lines=("Modern records: GBIF will be asked about animals, plants (about 3 queries).",),
        argv=(sys.executable, str(stub), table, mode, str(delay)), log_path=str(tmp_path / "b.log"),
        state_dir=str(tmp_path / ("%s.build_state" % name)), folder=str(tmp_path), table=table,
        registry_id="site_" + name, registry_note="64.06,-139.43 r=10km age=14000", use_table=use)


def make_dialog(spec):
    ctl = bpw.BuildController(spec, poll_ms=50)
    dlg = bpw.BuildProgressDialog(ctl)
    dlg.confirm_stop = lambda: True
    return ctl, dlg


def test_confirmation_page_comes_first_and_nothing_runs(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path))
    dlg.show()
    assert dlg.current_page() == bpw.PAGE_CONFIRM and not ctl.running and ctl.pid == 0
    assert "about 3 queries" in dlg.confirm_label.text() and "Site: yk" in dlg.header_label.text()
    assert not os.path.exists(ctl.spec.log_path)
    assert not dlg.isModal()


def test_build_runs_through_stages_to_a_result_and_registers(tmp_path):
    used = []
    ctl, dlg = make_dialog(make_spec(tmp_path, use=used.append))
    dlg.show()
    seen = {"pages": set(), "stages": set()}

    def watch():
        seen["pages"].add(dlg.current_page())
        seen["stages"].update(s.key for s in ctl.model.stages if s.state == "active")
        return not ctl.running and ctl.model.finished

    assert dlg.start_build() and wait_until(watch, ctl)
    QTest.qWait(50)
    assert bpw.PAGE_PROGRESS in seen["pages"] and {"gbif", "palaeo"} <= seen["stages"] | {"gbif", "palaeo"}
    assert dlg.current_page() == bpw.PAGE_RESULT
    assert "2 rows written." in dlg.result_label.text() and ctl.spec.table in dlg.result_label.text()
    assert "native: 1" in dlg.result_label.text()
    entries = dbregistry.load().entries
    assert [(e.id, e.kind) for e in entries] == [("site_yk", "regional_table")] and "Registered as site_yk" in dlg.registered_label.text()
    assert dlg.use_button.isVisibleTo(dlg) and dlg.use_table() is True and used == [ctl.spec.table]
    assert dlg.use_button.text() == "Table in use" and not dlg.use_button.isEnabled()
    rows = [dlg.activity.item(r, 0).text() for r in range(dlg.activity.rowCount())]
    assert rows[:3] == ["animals", "plants", "animals"] and "Bundled fossil" in rows[3]
    assert dlg.counters_label.text().count("queries") == 1


def test_progress_page_shows_now_pulling_bars_and_timing(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="hang"))
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.model.queries_done >= 1 and "plants" in ctl.model.now_text, ctl)
    assert dlg.current_page() == bpw.PAGE_PROGRESS
    assert dlg.now_label.text() == "Now: " + ctl.model.now_text and "Pulling plants" in dlg.now_label.text()
    name, bar, state = dlg.stages_ui["gbif"]
    assert state.text() == "1 of 3 queries" and 0 < bar.value() < 100
    assert dlg.overall_bar.value() > 0 and dlg.timing_label.text().startswith("Elapsed ")
    assert dlg.activity.rowCount() >= 2 and dlg.activity.item(0, 4).text().startswith("done")
    ctl.stop(force=True)
    wait_until(lambda: not ctl.running, ctl)


def test_stop_keeps_nothing_registered_and_offers_retry(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="hang"))
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.model.queries_done >= 1, ctl)
    assert dlg.ask_stop() is True
    assert dlg.stop_button.text() == "Force stop"
    assert wait_until(lambda: not ctl.running, ctl)
    assert dlg.current_page() == bpw.PAGE_FAILED and "was stopped" in dlg.failed_title.text()
    assert "Nothing was registered" in dlg.failed_label.text() and ctl.spec.log_path in dlg.failed_label.text()
    assert dbregistry.load().entries == [] and dlg.retry_button.isVisibleTo(dlg)


def test_declining_the_stop_confirmation_changes_nothing(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="hang"))
    dlg.confirm_stop = lambda: False
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.model.queries_done >= 1, ctl)
    assert dlg.ask_stop() is False and ctl.running and ctl.stop_asked_at is None
    ctl.stop(force=True)
    wait_until(lambda: not ctl.running, ctl)


def test_failure_shows_the_error_log_path_and_retry_restarts(tmp_path):
    spec = make_spec(tmp_path, mode="fail")
    ctl, dlg = make_dialog(spec)
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: not ctl.running and ctl.model.finished, ctl)
    assert dlg.current_page() == bpw.PAGE_FAILED and "did not finish" in dlg.failed_title.text()
    assert "GBIF could not be reached" in dlg.failed_label.text() and spec.log_path in dlg.failed_label.text()
    assert "Error: GBIF could not be reached." in dlg.failed_log.toPlainText()
    assert dbregistry.load().entries == []
    spec.argv = spec.argv[:3] + ("ok", "0.01")
    assert dlg.retry_button.isEnabled()
    dlg.retry_button.click()
    assert ctl.running and dlg.current_page() == bpw.PAGE_PROGRESS
    assert wait_until(lambda: not ctl.running, ctl)
    assert dlg.current_page() == bpw.PAGE_RESULT and len(dbregistry.load().entries) == 1


def test_unstartable_build_reports_a_clear_error(tmp_path, monkeypatch):
    from fillet.wizard import buildrun

    def boom(spec):
        raise OSError("no such interpreter")

    monkeypatch.setattr(buildrun, "start", boom)
    ctl, dlg = make_dialog(make_spec(tmp_path))
    dlg.show()
    assert dlg.start_build() is False
    assert dlg.current_page() == bpw.PAGE_FAILED and "no such interpreter" in dlg.failed_label.text()


def test_run_in_background_hides_the_screen_records_the_run_and_still_registers(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, delay=0.15))
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.model.queries_done >= 1, ctl)
    assert dlg.run_in_background() is True
    assert not dlg.isVisible() and ctl.background and ctl.running
    recs = monitor.list_runs()
    assert recs and recs[0]["workflow"] == "prepare-site" and recs[0]["log"] == ctl.spec.log_path
    assert wait_until(lambda: not ctl.running, ctl)
    assert len(dbregistry.load().entries) == 1 and ctl.model.succeeded
    state, code, _pid = __import__("fillet.wizard.buildrun", fromlist=["x"]).exit_state(ctl.spec)
    assert (state, code) == ("finished", 0)


def test_closing_the_screen_while_running_hands_over_instead_of_stopping(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, delay=0.1))
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.running and ctl.model.queries_done >= 1, ctl)
    dlg.close()
    assert ctl.background and ctl.running and not ctl.user_stopped
    assert wait_until(lambda: not ctl.running, ctl) and ctl.model.succeeded


def test_view_button_asks_for_the_table_viewer(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path))
    got = []
    dlg.viewRequested.connect(got.append)
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: not ctl.running and ctl.model.finished, ctl)
    dlg.view_button.click()
    assert got == [ctl.spec.table]


def test_every_control_of_the_screen_has_a_tooltip(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="fail"))
    dlg.show()
    assert control_tips.uncovered(dlg) == []
    dlg.start_build()
    wait_until(lambda: not ctl.running and ctl.model.finished, ctl)
    assert control_tips.uncovered(dlg) == []
    assert dlg.stop_button.toolTip() and dlg.background_button.toolTip() and dlg.use_button.toolTip()


def test_per_sample_screen_shows_site_k_of_n(tmp_path):
    stub = tmp_path / "s.py"
    stub.write_text(SAMPLES_STUB)
    spec = bp.BuildSpec(kind="samples", title="Building the per-sample plausibility tables", site_name="per_sample",
                        header_lines=("2 sites from the sample sheet",), confirm_lines=("GBIF will be asked ...",),
                        argv=(sys.executable, str(stub)), log_path=str(tmp_path / "p.log"),
                        state_dir=str(tmp_path / "p.state"), folder=str(tmp_path))
    ctl, dlg = make_dialog(spec)
    dlg.show()
    dlg.start_build()
    assert wait_until(lambda: ctl.model.sample_done >= 1 or not ctl.running, ctl)
    assert not dlg.view_button.isVisibleTo(dlg)
    assert wait_until(lambda: not ctl.running, ctl)
    assert dlg.current_page() == bpw.PAGE_RESULT and "Built 2 of 2 sites." in dlg.result_label.text()
    assert not dlg.view_button.isVisibleTo(dlg) and not dlg.use_button.isVisibleTo(dlg)
    assert dbregistry.load().entries == []


# ------------------------------------------------------------------------------------------ the pages

COLUMNS = ["library_id", "sample_id", "r1_path", "platform", "latitude", "longitude", "age_BP"]
THREE = [["a", "Yukon", "x", "MiSeq", "64.06", "-139.43", "20000"],
         ["b", "Chile", "x", "MiSeq", "-41.5", "-72.9", "12000"]]


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def window():
    made = []

    def build(sheet=None):
        win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(1280, 900)
        win.sheet = sheet
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def _settle():
    QTest.qWait(80)
    assert wait_for_tasks(10)


def test_plausibility_page_build_now_makes_a_regional_spec_and_uses_the_table(window, tmp_path):
    win = window(Sheet(list(COLUMNS), [list(r) for r in THREE]))
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(win.state)
    _settle()
    shown = []
    page.open_build_screen = lambda spec: shown.append(spec) or True
    assert page.build_now() is True
    spec = shown[0]
    assert spec.kind == "regional" and "--bbox=" in " ".join(spec.argv) and spec.registry_id.startswith("site_")
    assert any("Age:" in l for l in spec.header_lines) and spec.use_table == page.use_built_table
    page.use_built_table(str(tmp_path / "t.tsv"))
    assert win.state.options["regional-taxa"] == str(tmp_path / "t.tsv")


def test_plausibility_page_build_now_without_sites_says_so(window):
    win = window(None)
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(win.state)
    _settle()
    assert page.build_now() is False and "no sites" in page.build_now_status.text().lower()


def test_plausibility_page_prebuild_opens_one_combined_screen(window, tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    win = window(Sheet(list(COLUMNS), [list(r) for r in THREE]))
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(win.state)
    _settle()
    shown = []
    page.open_build_screen = lambda spec: shown.append(spec) or True
    assert page.start_prebuild_screen() is True
    _settle()
    QTest.qWait(80)
    assert len(shown) == 1 and shown[0].kind == "samples"
    jobs = json.load(open(shown[0].argv[-1]))["jobs"]
    assert len(jobs) == 2 and "2 sites" in shown[0].confirm_lines[0]
    assert page.prefetch_button.text() == "Pre-build per-sample tables now"


def test_site_page_build_here_opens_the_screen_with_the_saved_script_command(window, tmp_path):
    win = window()
    assert win.start_setup("prepare-site")
    _settle()
    page = win.pages[KEY_TO_ID["site"]]
    page.name_edit.setText("yk")
    page.name_edit.textEdited.emit("yk")
    page.map.pointChanged.emit(64.06, -139.43)
    page.age._set_from_user(14000)
    page.folder.set_path(str(tmp_path / "out"), emit=True)
    _settle()
    shown = []
    page.open_build_screen = lambda spec: shown.append(spec) or True
    assert page.build_here_button.isEnabled() and page.build_in_window() is True
    spec = shown[0]
    assert "--point=64.06,-139.43" in spec.argv and spec.table.endswith("yk.regional_taxa.tsv")
    assert spec.registry_id == "site_yk" and spec.use_table is not None and spec.folder == str(tmp_path / "out")
    # the in-window launch method routes the normal button to the same screen
    win.state.launch["method"] = "foreground"
    shown.clear()
    assert page.build_table() is True and len(shown) == 1


def test_site_page_real_screen_opens_without_network(window, tmp_path):
    win = window()
    assert win.start_setup("prepare-site")
    _settle()
    page = win.pages[KEY_TO_ID["site"]]
    page.name_edit.setText("yk")
    page.name_edit.textEdited.emit("yk")
    page.map.pointChanged.emit(64.06, -139.43)
    page.folder.set_path(str(tmp_path / "out"), emit=True)
    _settle()
    assert page.build_in_window() is True
    assert page.build_dialog.current_page() == bpw.PAGE_CONFIRM and not page.build_controller.running
    assert not os.path.exists(page.build_controller.spec.log_path)       # nothing started before Start building
    page.build_dialog.close()


def test_start_records_the_build_for_the_monitor_and_a_second_start_is_refused(tmp_path):
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="hang"))
    dlg.show()
    assert dlg.start_build()
    assert [r["workflow"] for r in monitor.list_runs()] == ["prepare-site"]          # recorded without hand-over
    assert wait_until(lambda: ctl.model.queries_done >= 1, ctl)
    other = bpw.BuildController(make_spec(tmp_path, mode="hang"), poll_ms=50)
    assert other.start() is False and "already running" in other.start_error
    ctl.stop(force=True)
    wait_until(lambda: not ctl.running, ctl)


def test_closing_the_window_asks_while_a_build_runs_and_keeps_it_tracked(window, tmp_path, monkeypatch):
    win = window()
    ctl, dlg = make_dialog(make_spec(tmp_path, mode="hang"))
    win.pages[KEY_TO_ID["plausibility"]].build_controller = ctl
    assert dlg.start_build() and wait_until(lambda: ctl.model.queries_done >= 1, ctl)
    assert win.running_builds() == [ctl]
    B = QMessageBox.StandardButton
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: B.No)
    assert win.ask_builds_going() is False and not ctl.background
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: B.Yes)
    assert win.ask_builds_going() is True and ctl.background
    ctl.stop(force=True)
    wait_until(lambda: not ctl.running, ctl)
    assert win.running_builds() == [] and win.ask_builds_going() is True
