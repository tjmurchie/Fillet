"""Offscreen tests: the Databases page fills in from the per-user paths file, and path options that have a supplied
file show 'Built in' instead of an empty field."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import userconfig as U  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def dbs(tmp_path):
    tax, nt, kr = tmp_path / "tax", tmp_path / "nt", tmp_path / "kr"
    for d in (tax, nt, kr):
        d.mkdir()
    (tax / "nodes.dmp").write_text("x")
    (tax / "names.dmp").write_text("x")
    return tax, nt, kr


def _page(workflow="batch", profile=None):
    state = WizardState(workflow=workflow, name="b")
    if profile:
        state.profile_path = profile
    page = DatabasesPage()
    page.set_state(state)
    assert wait_for_tasks(10)
    return page, state


def test_databases_page_prefills_from_the_user_file(tmp_path, monkeypatch, dbs):
    tax, nt, kr = dbs
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    U.save_paths({"taxdb": str(tax), "nt_blastdb": str(nt), "kraken_db": str(kr)})
    page, state = _page()
    assert page.nodes.text() == str(tax / "nodes.dmp")
    assert page.names.text() == str(tax / "names.dmp")
    assert page.blast.text() == str(nt)
    assert page.kraken.text() == str(kr)
    assert state.options["blast-db-dir"] == str(nt) and state.options["kraken-db"] == str(kr)


def test_user_file_wins_over_the_paths_settings(tmp_path, monkeypatch, dbs):
    from qtpy.QtCore import QSettings
    tax, nt, _ = dbs
    other = tmp_path / "other_nt"
    other.mkdir()
    s = QSettings("TackleBox", "Fillet")
    s.setValue("paths/blastDb", str(other))
    s.sync()
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    U.save_paths({"nt_blastdb": str(nt)})
    page, _state = _page()
    assert page.blast.text() == str(nt)


def test_a_missing_folder_in_the_user_file_is_not_filled_in(tmp_path, monkeypatch):
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    U.save_paths({"nt_blastdb": str(tmp_path / "gone"), "kraken_db": str(tmp_path / "gone2")})
    page, state = _page()
    assert page.blast.text() == "" and page.kraken.text() == ""
    assert "blast-db-dir" not in state.options


def test_no_user_file_leaves_the_page_empty(tmp_path):
    page, _state = _page()
    assert page.blast.text() == "" and page.nodes.text() == ""


def test_classify_does_not_get_a_screening_database(tmp_path, monkeypatch, dbs):
    _tax, nt, kr = dbs
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    U.save_paths({"nt_blastdb": str(nt), "kraken_db": str(kr)})
    page, state = _page("classify")
    assert page.blast.text() == str(nt)
    assert "kraken-db" not in state.options


def test_a_profile_is_not_overwritten_by_the_user_file(tmp_path, monkeypatch, dbs):
    _tax, nt, _kr = dbs
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    U.save_paths({"nt_blastdb": str(nt)})
    page, _state = _page(profile=str(tmp_path / "p.toml"))
    assert page.blast.text() == ""


@pytest.mark.parametrize("rid, shown", [("last-train-file", "Built in (nt_adna.train)"),
                                        ("captive-prone", "Built in (captive_prone.tsv)"),
                                        ("never-implausible", "Built in (never_implausible.tsv)")])
def test_empty_path_field_of_a_supplied_file_says_built_in(rid, shown):
    row = SettingRow(load_catalogue().get(rid), WizardState(workflow="batch"))
    editor = row.editor()
    assert editor.edit.text() == ""
    assert editor.edit.placeholderText() == shown
    assert shown in row.default_label.text()
