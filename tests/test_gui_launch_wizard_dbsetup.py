"""Set up databases: the Tutorial and Welcome buttons open the Set up databases page with a preset, the console follows the
chain's output, and a finished chain hands its registered databases to a new run.

Safety: no process is ever started. Both process seams of ``fillet.wizard.runctl`` (popen, run) are replaced by a recorder
and the chain's output is written into the console log by the test itself; the registry lives in a temporary file
(``FILLET_DB_REGISTRY``) and nothing is downloaded.
"""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from dbregistry_support import make_kraken, make_nt, make_taxonomy  # noqa: E402
from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.page_launch import LaunchPage  # noqa: E402
from fillet.gui.launch_wizard.page_prepare_dbs import PrepareDbsPage, STEP_TIMES  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import pagecore, runctl  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.profile import to_profile_dict  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _no_modal_boxes(monkeypatch):
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", lambda self, hints: False)    # the window stays open here


@pytest.fixture
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(dbregistry.ENV_VAR, str(path))
    return path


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


def fake_databases(tmp_path):
    """Three registered-looking databases below tmp/blastdb, tmp/taxdb and tmp/kraken (nothing real inside)."""
    nt = make_nt(tmp_path, "2026-07-20", manifest_date="2026-07-20")
    tax = make_taxonomy(tmp_path, "2026-06-11")
    kraken = make_kraken(tmp_path, "NT_2026-07-20", "2026-07-20", tax, tax_version="2026-06-09")
    return nt, tax, kraken


def register_all(nt, tax, kraken):
    return [dbregistry.register(str(p), how="built_by_fillet") for p in (tax, nt, kraken)]


# ----------------------------------------------------------------------------------- entry points and defaults

def test_tutorial_button_opens_the_prepare_page_with_a_fresh_state(make_window, regfile):
    win = make_window()
    page = win.pages[KEY_TO_ID["tutorial"]]
    assert page.setup_databases_button.isEnabled()
    page.setup_databases_button.click()
    settle()
    assert win.currentId() == KEY_TO_ID["prepare_dbs"]
    assert win.state.workflow == "prepare-databases" and win.state.name == "databases"
    prepare = win.pages[KEY_TO_ID["prepare_dbs"]]
    assert isinstance(prepare, PrepareDbsPage)
    root = os.path.expanduser(pagecore.DEFAULT_PREPARE_ROOT)
    assert prepare.nt.text() == os.path.join(root, "nt")
    assert prepare.tax.text() == os.path.join(root, "taxonomy")
    assert prepare.kraken.text() == os.path.join(root, "kraken") and prepare.chk_kraken.isChecked()
    assert prepare.autoname.isChecked()


def test_welcome_button_opens_the_same_flow(make_window, regfile):
    win = make_window()
    win.show()
    QApplication.processEvents()
    win.next()
    assert win.currentId() == KEY_TO_ID["welcome"]
    welcome = win.pages[KEY_TO_ID["welcome"]]
    welcome.setup_databases_button.click()
    settle()
    assert win.currentId() == KEY_TO_ID["prepare_dbs"] and win.state.workflow == "prepare-databases"


def test_the_flow_keeps_unsaved_changes_aside_instead_of_asking(make_window, regfile, monkeypatch):
    win = make_window()
    win._dirty = True
    answers = []
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: (answers.append(1), QMessageBox.StandardButton.Cancel)[1])
    before = win.state
    assert win.start_setup("prepare-databases") is True            # nothing is discarded, so nothing is asked
    assert answers == [] and win.state is not before and win.in_setup_subflow()
    assert win.return_from_setup() and win.state is before and win.is_dirty()
    assert win.start_setup("no-such-flow") is False


def test_prepare_page_prefills_from_the_registry(make_window, regfile, tmp_path):
    nt, tax, kraken = fake_databases(tmp_path)
    register_all(nt, tax, kraken)
    win = make_window()
    assert win.start_setup("prepare-databases")
    settle()
    prepare = win.pages[KEY_TO_ID["prepare_dbs"]]
    assert os.path.dirname(prepare.nt.text()) == str(tmp_path / "blastdb") and prepare.nt.text() != str(tmp_path / "blastdb")   # a new dated folder beside the registered copy
    assert prepare.tax.text() == str(tmp_path / "taxdb")
    assert prepare.kraken.text() == str(tmp_path / "kraken")
    assert os.path.dirname(win.state.options["prepare.outdir"]) == str(tmp_path / "blastdb")


def test_prefill_never_overwrites_a_chosen_folder(make_window, regfile, tmp_path):
    state = WizardState(workflow="prepare-databases", name="mine")
    state.set_option("prepare.outdir", str(tmp_path / "chosen"))
    win = make_window(state)
    win.restart()
    assert win.jump_to(KEY_TO_ID["prepare_dbs"])
    settle()
    prepare = win.pages[KEY_TO_ID["prepare_dbs"]]
    assert prepare.nt.text() == str(tmp_path / "chosen") and prepare.tax.text() == "" and not prepare.chk_kraken.isChecked()


def test_suggest_prepare_folders_without_a_registry_uses_the_home_folder_root(regfile):
    got = pagecore.suggest_prepare_folders([])
    root = os.path.expanduser("~/fillet_databases")
    assert got == {"prepare.outdir": root + "/nt", "prepare.taxonomy-outdir": root + "/taxonomy", "prepare.db-dir": root + "/kraken"}


def test_suggest_prepare_folders_takes_the_newest_registered_copy(regfile, tmp_path):
    first = dbregistry.register(str(make_nt(tmp_path, "2026-01-05", manifest_date="2026-01-05")))
    second = dbregistry.register(str(make_nt(tmp_path / "other", "2026-07-20", manifest_date="2026-07-20")))
    got = pagecore.suggest_prepare_folders([first, second], today="2026-11-13")
    assert got["prepare.outdir"] == str(tmp_path / "other" / "blastdb" / "2026-11-13")


def test_prepare_page_text_states_the_estimates(make_window, regfile):
    win = make_window()
    win.start_setup("prepare-databases")
    settle()
    prepare = win.pages[KEY_TO_ID["prepare_dbs"]]
    assert "resumes" in prepare.intro.text() and "Save and launch" in prepare.intro.text()
    for key, text in STEP_TIMES.items():
        assert prepare._steps[key]["time"].text() == "Time (estimate): %s" % text
    assert "memory" in prepare.tier.itemText(1) and "1400" in prepare.tier.itemText(1)


# ------------------------------------------------------------------------------------------ console progress

def test_console_bar_is_busy_without_a_step_count_and_determinate_with_one(make_window):
    page = LaunchPage()
    console = page.console
    console.clear()
    console.feed_line("[run ] Step 2: download the NT BLAST database")
    assert (console.bar.minimum(), console.bar.maximum()) == (0, 0)             # indeterminate
    console.set_step_count(4)
    console.clear()
    console.feed_line("[skip] Step 1: download the NCBI taxonomy: already present")
    assert (console.bar.minimum(), console.bar.maximum()) == (0, 1000) and console.bar.value() == 250
    assert console.stage_label.text().startswith("Step already done")
    console.feed_line("[run ] Step 2: download the NT BLAST database")
    console.feed_line("Real NT snapshot date (from BLAST DB metadata): 2026-06-11")
    assert console.progress.nt_snapshot_date == "2026-06-11"
    console.set_step_count(None)


# --------------------------------------------------------------------------------- the whole chain, faked

def _start_chain(win, tmp_path):
    """Click through the flow, fill the three folders and start the chain with the fake process seams."""
    assert win.start_setup("prepare-databases")
    settle()
    for option_id, folder in (("prepare.outdir", "blastdb"), ("prepare.taxonomy-outdir", "taxdb"), ("prepare.db-dir", "kraken")):
        win.state.set_option(option_id, str(tmp_path / folder))
    win.invalidate_page_cache()
    win.save_folder = str(tmp_path / "saved")
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    page = win.pages[KEY_TO_ID["launch"]]
    page.monitor_delay_ms = 0
    page.notify = lambda title, text: pytest.fail("unexpected notice: %s: %s" % (title, text))
    assert page.save_and_run() is True
    return page


def _finish_chain(page, tmp_path, lines, code=0):
    log = Path(runctl.console_log_path("", str(tmp_path / "saved"), "databases", "prepare-databases"))
    with open(log, "a", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    sdir = Path(runctl.state_dir(str(tmp_path / "saved"), "databases"))
    sdir.mkdir(parents=True, exist_ok=True)
    (sdir / "started").write_text("2026-01-01T00:00:00\n")
    (sdir / "exit_code").write_text("%d\n" % code)
    page.console._poll_attached()
    settle()


CHAIN_OUTPUT = [
    "[skip] Step 1: download the NCBI taxonomy: already present",
    "[run ] Step 2: download the NT BLAST database",
    "[1/1] Downloading NT via update_blastdb.pl -- this streams its own progress",
    "Real NT snapshot date (from BLAST DB metadata): 2026-07-20",
    "Next step: build the KrakenUniq screening database",
    "[run ] Step 3: build the NT accession index",
    "[run ] Step 4: check the NT database for damaged volumes",
    "[run ] Step 5: build the KrakenUniq screening database",
]


def test_fake_chain_registers_three_entries_and_hands_them_to_a_run(make_window, regfile, procs, tmp_path):
    nt, tax, kraken = fake_databases(tmp_path)
    win = make_window()
    state_before = None
    page = _start_chain(win, tmp_path)
    prepare_state = win.state
    script = str(tmp_path / "saved" / "prepare_databases_databases.sh")
    # the run was handed to the script through the fake seams only
    assert procs.popen_calls == []
    assert procs.run_calls == [["screen", "-ls"], ["bash", script, "--screen"]]
    assert os.path.isfile(script) and page.console.mode() == "attached"
    assert page.console.progress.prepare_steps == 5
    assert "Stopping a download or build is safe" in page.console.note.text()
    assert not page.handoff_button.isVisible() and not page.handoff_button.isVisibleTo(page)

    # the tools register their products as they finish (the script's own work, simulated here)
    entries = register_all(nt, tax, kraken)
    assert len(dbregistry.load().entries) == 3
    _finish_chain(page, tmp_path, CHAIN_OUTPUT)

    assert page.console.exit_code == 0 and page.console.progress.nt_snapshot_date == "2026-07-20"
    assert page.console.bar.value() == 1000
    text = page.registered_label.text()
    assert "NT nt-2026-07-20 (2026-07-20)" in text and "taxonomy tax-2026-06-11 (2026-06-09)" in text and "screening database" in text
    assert page.handoff_button.isVisibleTo(page) and page.handoff_button.text() == "Start a run with these databases"
    assert procs.popen_calls == []                                  # still no process of ours

    page.handoff_button.click()
    settle()
    assert win.state is not prepare_state and win.state.workflow == "batch"
    assert win.currentId() == KEY_TO_ID["databases"] and not win.in_setup_subflow()    # the run the set-up was opened from, not a new one
    nt_e, tax_e, kr_e = (next(e for e in entries if e.kind == k) for k in ("nt_blast", "taxonomy", "kraken"))
    options = win.state.options
    assert options["blast-db-dir"] == nt_e.path and options["kraken-db"] == kr_e.path
    assert options["nodes"] == os.path.join(tax_e.path, "nodes.dmp") and options["names"] == os.path.join(tax_e.path, "names.dmp")
    choice = win.state.provenance["db_choice"]
    assert (choice["nt_id"], choice["taxonomy_id"], choice["kraken_id"]) == (nt_e.id, tax_e.id, kr_e.id)
    assert choice["nt_snapshot_date"] == "2026-07-20" and choice["taxonomy_date"] == "2026-06-09"
    profile = to_profile_dict(win.state)
    assert profile["databases"]["blast-db-dir"] == nt_e.path and profile["databases"]["kraken-db"] == kr_e.path
    assert profile["databases"]["nodes"] == options["nodes"]
    # the Databases page shows the chosen set, and the offer does not follow the user into the new run
    assert win.jump_to(KEY_TO_ID["databases"])
    settle()
    assert win.pages[KEY_TO_ID["databases"]].help_topic()                      # the page was built for the new state
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    assert procs.popen_calls == [] and not page.handoff_button.isVisibleTo(page)


def test_the_launch_page_names_the_session_the_prepare_script_starts(make_window, regfile, procs, tmp_path):
    fake_databases(tmp_path)
    win = make_window()
    page = _start_chain(win, tmp_path)
    assert page.session_edit.text() == "fillet_prepare_databases"
    script = (tmp_path / "saved" / "prepare_databases_databases.sh").read_text(encoding="utf-8")
    assert "SESSION=fillet_prepare_databases" in script
    page.get_state(win.state)
    assert "session" not in win.state.launch               # the default is not stored as a choice


def test_the_follow_up_uses_the_folders_read_when_the_chain_started(make_window, regfile, procs, tmp_path):
    fake_databases(tmp_path)
    win = make_window()
    page = _start_chain(win, tmp_path)
    win.state.set_option("prepare.db-dir", str(tmp_path / "other_kraken"))          # edited while the chain runs
    assert page._prepare_capture["roots"] == [str(tmp_path / "blastdb"), str(tmp_path / "taxdb"), str(tmp_path / "kraken")]


def test_a_failed_chain_offers_no_hand_off(make_window, regfile, procs, tmp_path):
    fake_databases(tmp_path)
    win = make_window()
    page = _start_chain(win, tmp_path)
    _finish_chain(page, tmp_path, ["[run ] Step 2: download the NT BLAST database",
                                   "[FAIL] Step 2: download the NT BLAST database; the chain stops here."], code=1)
    assert page.console.exit_code == 1 and "failed" in page.console.stage_label.text().lower()
    assert not page.handoff_button.isVisibleTo(page) and not page.registered_label.isVisibleTo(page)
    assert (page.console.bar.minimum(), page.console.bar.maximum()) == (0, 1000)   # not left busy
    assert procs.popen_calls == []


def test_when_the_script_could_not_register_the_page_scans_the_folders(make_window, regfile, procs, tmp_path):
    fake_databases(tmp_path)                                         # on disk, but the registry is empty
    win = make_window()
    page = _start_chain(win, tmp_path)
    assert dbregistry.load().entries == []
    _finish_chain(page, tmp_path, CHAIN_OUTPUT + [
        "Note: the database registry was not updated (run: fillet db scan <folder> --register)."])
    assert {e.kind for e in dbregistry.load().entries} == {"nt_blast", "taxonomy", "kraken"}
    assert page.handoff_button.isVisibleTo(page) and "NT " in page.registered_label.text()
    assert procs.popen_calls == []


def test_a_chain_that_registered_nothing_says_so_without_a_hand_off(make_window, regfile, procs, tmp_path):
    win = make_window()
    page = _start_chain(win, tmp_path)
    _finish_chain(page, tmp_path, CHAIN_OUTPUT)
    assert "No database was registered" in page.registered_label.text() and not page.handoff_button.isVisibleTo(page)


def test_the_hand_off_is_refused_while_a_run_is_going_in_the_window(make_window, regfile, monkeypatch, tmp_path):
    win = make_window()
    monkeypatch.setattr(type(win), "run_in_progress", lambda self: True)
    before = win.state
    assert win.start_setup("prepare-databases") is False and win.state is before
    assert win.start_run_with_databases(None) is False
