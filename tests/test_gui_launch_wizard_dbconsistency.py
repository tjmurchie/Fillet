"""GUI tests (offscreen) of the saved-versus-run database status, the newer-database notices and the completion messages.

Fake folders and a temporary registry, paths file and launch records only: no real database is read or written."""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QPushButton  # noqa: E402

from fillet import dbregistry as R  # noqa: E402
from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.page_tutorial import TutorialPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.db_status_panel import RUN_MODE, SAVED_MODE, DbStatusPanel  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import completion, dbstatus, monitor, userconfig  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle() -> None:
    for _ in range(3):
        wait_for_tasks()
        QApplication.processEvents()


def _nt(root: Path, name: str, manifest: str = "") -> Path:
    d = root / "blastdb" / name
    d.mkdir(parents=True)
    (d / "nt.000.nhr").write_bytes(b"x")
    (d / "nt.000.nin").write_bytes(b"x")
    if manifest:
        (d / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": manifest}}))
    return d


def _tax(root: Path, name: str) -> Path:
    d = root / "taxdb" / name
    d.mkdir(parents=True)
    (d / "nodes.dmp").write_text("1\t|\t1\n")
    (d / "names.dmp").write_text("1\t|\troot\n")
    return d


def _kraken(root: Path, name: str, nt_date: str, tax: Path) -> Path:
    d = root / "kraken" / name
    d.mkdir(parents=True)
    for f in ("database.kdb", "database.idx", "taxDB"):
        (d / f).write_bytes(b"x")
    (d / "fillet_manifest.json").write_text(json.dumps(
        {"source": {"nt_snapshot_date": nt_date, "ncbi_taxonomy": {"path": str(tax)}}}))
    return d


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "user_paths.toml"))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))
    monkeypatch.setenv("FILLET_LAUNCHED_RUNS", str(tmp_path / "launched_runs.json"))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    return tmp_path


def _register(*items) -> None:
    reg = R.load()
    for kind, path in items:
        R.register(str(path), kind, how="built_by_fillet", registry=reg, save_now=False)
    R.save(reg)


def _buttons(panel, text):
    return [b for b in panel.findChildren(QPushButton) if b.text() == text]


def test_panel_shows_run_paths_or_saved_paths_and_says_which(env):
    old, new = _nt(env, "2026-07-20", "2026-07-20"), _nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    run = {"nt": str(new), "taxonomy": "", "kraken": ""}
    panel = DbStatusPanel(run_paths_fn=lambda: dict(run), with_notices=True)
    panel.refresh()
    settle()
    assert panel.mode == RUN_MODE and panel.title() == "Databases this run uses"
    assert "chosen on this page for this run" in panel.source_note.text()
    assert panel.status["nt"].path == str(new) and panel.status["nt"].get("snapshot") == "2026-09-14"
    assert "this run uses %s; saved on this machine: %s" % (new, old) in panel.diff_label.text()
    assert not panel.diff_label.isHidden()
    panel.set_mode(SAVED_MODE)
    settle()
    assert panel.title() == "Databases saved on this machine" and "saved on this machine" in panel.source_note.text()
    assert panel.status["nt"].path == str(old) and panel.status["nt"].get("snapshot") == "2026-07-20"
    assert not panel.copy_button.isHidden()


def test_copy_saved_to_run_fields_on_the_databases_page(env):
    tax = _tax(env, "2026-06-11")
    nt = _nt(env, "2026-07-20", "2026-07-20")
    userconfig.save_paths({"nt_blastdb": str(nt), "taxdb": str(tax)})
    state = WizardState(workflow="batch", name="b")
    state.profile_path = str(env / "x.fillet_run.toml")                 # not a fresh run: no prefill
    page = DatabasesPage()
    page.set_state(state)
    page.db_status.refresh()                                            # a hidden page is checked when it is shown
    settle()
    assert page.blast.text() == ""
    assert page.db_status.status["nt"].path == ""                       # the run has none yet
    page.db_status.set_mode(SAVED_MODE)
    settle()
    _buttons(page.db_status, "Copy saved to this run")[0].click()
    settle()
    assert page.blast.text() == str(nt) and page.nodes.text() == str(tax / "nodes.dmp")
    assert state.options["blast-db-dir"] == str(nt)
    assert page.db_status.mode == RUN_MODE and page.db_status.status["nt"].path == str(nt)


def test_newer_registered_database_is_offered_and_keep_leaves_everything(env):
    old, new = _nt(env, "2026-07-20", "2026-07-20"), _nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    _register(("nt_blast", old), ("nt_blast", new))
    panel = DbStatusPanel(with_notices=True)
    panel.refresh()
    settle()
    assert [n.part for n in panel.notices] == ["nt"]
    assert not panel.notice_box.isHidden()
    labels = [lab.text() for lab in panel.notice_box.findChildren(type(panel.source_note))]
    assert "A newer database was built (NT 2026-09-14): use it?" in labels
    assert panel.status["nt"].path == str(old)                          # shown, never switched
    assert any("not the newest registered one" in line for line in panel.differences)
    _buttons(panel, "Keep my saved paths")[0].click()
    settle()
    assert panel.notices == [] and panel.notice_box.isHidden()
    assert userconfig.load().get("nt_blastdb") == str(old)


def test_use_it_saves_the_newer_path_and_fills_the_run_field(env):
    old, new = _nt(env, "2026-07-20", "2026-07-20"), _nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    _register(("nt_blast", old), ("nt_blast", new))
    state = WizardState(workflow="batch", name="b")
    state.profile_path = str(env / "x.fillet_run.toml")
    page = DatabasesPage()
    page.set_state(state)
    page.db_status.refresh()
    settle()
    assert [n.part for n in page.db_status.notices] == ["nt"]
    _buttons(page.db_status, "Use it")[0].click()
    settle()
    assert userconfig.load().get("nt_blastdb") == str(new)
    assert page.blast.text() == str(new) and state.options["blast-db-dir"] == str(new)
    assert page.db_status.notices == []


def test_finished_build_message_on_pre_setup_and_dismiss(env, monkeypatch):
    monkeypatch.setenv("FILLET_SANDBOX", "1")
    nt = _nt(env, "2026-09-14", "2026-09-14")
    state_dir = env / "dbs.launch_state"
    state_dir.mkdir()
    completion.write_marker(str(state_dir), kind="prepare-databases", status="ok", name="dbs", remember=False,
                            built=[completion.built_item("nt", str(nt))])
    assert monitor.record_launch(name="dbs", workflow="prepare-databases", mode="screen", session="s", script=str(env / "a.sh"),
                                 state_dir=str(state_dir), log="", outdir="", folder=str(env))
    page = TutorialPage()
    page.db_status.refresh()
    settle()
    assert len(page.db_status.markers) == 1
    texts = [lab.text() for lab in page.db_status.notice_box.findChildren(type(page.db_status.source_note))]
    assert any("Database build 'dbs' finished" in t and "NT 2026-09-14" in t for t in texts)
    _buttons(page.db_status, "Dismiss")[0].click()
    settle()
    assert page.db_status.markers == [] and page.db_status.notice_box.isHidden()
    assert completion.scan_markers() == []


def test_pairing_line_shown_and_summary_warns_when_not_paired(env):
    tax = _tax(env, "2026-06-11")
    nt = _nt(env, "2026-09-14", "2026-09-14")
    kr = _kraken(env, "k", "2026-07-20", tax)
    panel = DbStatusPanel(run_paths_fn=lambda: {"nt": str(nt), "taxonomy": str(tax), "kraken": str(kr)})
    panel.refresh()
    settle()
    assert "NOT paired (NT 2026-09-14 vs Kraken built from 2026-07-20)" in panel.pairing_label.text()
    assert "not all from the same snapshot" in panel.summary.text()
    ok_nt = _nt(env, "2026-07-20", "2026-07-20")
    panel2 = DbStatusPanel(run_paths_fn=lambda: {"nt": str(ok_nt), "taxonomy": str(tax), "kraken": str(kr)})
    panel2.refresh()
    settle()
    assert "NT snapshot: paired" in panel2.pairing_label.text() and panel2.summary.text() == "Your databases are already set up"


def test_kraken_field_is_not_described_as_optional(env):
    page = DatabasesPage()
    assert "optional" not in page.kraken.edit.placeholderText().lower()
    assert "kraken 2" not in page.kraken.edit.placeholderText().lower() and "kraken2" not in page.kraken.edit.placeholderText().lower()
