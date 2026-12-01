"""Offscreen tests of the Pre-setup card "Already have the databases? Enter their folders".

The paths file and the registry are redirected into ``tmp_path`` for every test (the real ``~/.config`` is never touched)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.page_tutorial import TutorialPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.existing_db_card import ExistingDbCard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import dbstatus, userconfig  # noqa: E402

from test_wizard_existing_databases import make_dbs  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture()
def env(tmp_path, monkeypatch):
    paths_file = tmp_path / "cfg" / "user_paths.toml"
    registry = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv("FILLET_USER_PATHS", str(paths_file))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(registry))
    return paths_file, registry


def settle(ms: int = 30):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def fill(card, nt, tax, kr):
    for part, folder in (("nt", nt), ("taxonomy", tax), ("kraken", kr)):
        card.fields[part].set_path(str(folder), emit=True)
        card.check_now(part)
    settle()


def test_each_folder_is_checked_and_the_save_button_follows(env, tmp_path):
    nt, tax, kr = make_dbs(tmp_path)
    card = ExistingDbCard()
    assert not card.save_button.isEnabled()
    fill(card, nt, tax, kr)
    assert card.ok == {"nt": True, "taxonomy": True, "kraken": True}
    assert card.field_status["taxonomy"].text().startswith("✓ ") and "2026-06-11" in card.field_status["taxonomy"].text()
    assert card.save_button.isEnabled()
    card.fields["taxonomy"].set_path(str(nt), emit=True)
    card.check_now("taxonomy")
    settle()
    assert card.ok["taxonomy"] is False and card.field_status["taxonomy"].text().startswith("✕ ")
    assert card.field_status["taxonomy"].property("role") == "error"


def test_save_and_register_writes_both_files_and_the_confirmation_shows_the_paths(env, tmp_path):
    paths_file, registry = env
    nt, tax, kr = make_dbs(tmp_path)
    card = ExistingDbCard()
    seen = []
    card.saved.connect(seen.append)
    fill(card, nt, tax, kr)
    card.save_button.click()
    settle()
    assert seen and seen[0].ok
    text = card.result_label.text()
    assert text.startswith("✓ ") and str(paths_file) in text and str(registry) in text
    assert card.result_label.property("role") == "ok"
    assert userconfig.load(paths_file).values["nt_blastdb"] == str(nt)
    assert len(dbregistry.load().entries) == 3


def test_a_damaged_paths_file_is_reported_and_left_alone(env, tmp_path):
    paths_file, _ = env
    paths_file.parent.mkdir(parents=True)
    paths_file.write_text("[[[ broken")
    nt, tax, kr = make_dbs(tmp_path)
    card = ExistingDbCard()
    fill(card, nt, tax, kr)
    card.save_button.click()
    settle()
    assert card.result_label.text().startswith("✕ ") and str(paths_file) in card.result_label.text()
    assert paths_file.read_text() == "[[[ broken"


def test_find_in_a_folder_fills_the_newest_of_each_kind(env, tmp_path):
    nt, tax, kr = make_dbs(tmp_path / "lab")
    card = ExistingDbCard()
    asked = []
    card.ask_folder = lambda: (asked.append(1), str(tmp_path / "lab"))[1]
    card.find_button.click()
    settle(60)
    assert asked == [1]
    assert card.paths() == {"nt": str(nt), "taxonomy": str(tax), "kraken": str(kr)}
    assert "Found" in card.result_label.text() and card.ok == {"nt": True, "taxonomy": True, "kraken": True}
    card.find_in_folder(str(tmp_path / "empty_place"))
    settle(60)
    assert "No databases found" in card.result_label.text()


def test_prefill_uses_the_saved_folders(env, tmp_path):
    nt, tax, kr = make_dbs(tmp_path)
    assert userconfig.save_existing_databases(str(nt), str(tax), str(kr)).ok
    card = ExistingDbCard()
    card.prefill()
    settle()
    assert card.paths() == {"nt": str(nt), "taxonomy": str(tax), "kraken": str(kr)}
    assert card.ok == {"nt": True, "taxonomy": True, "kraken": True}


def test_card_is_open_while_something_is_missing_and_collapses_when_all_valid():
    card = ExistingDbCard()
    assert card.is_open() and not card.body.isHidden() and card.header.text().startswith("▾ Already have")
    parts = {p: dbstatus.PartStatus(p, state=dbstatus.VALID) for p in dbstatus.PARTS}
    card.on_status(dbstatus.DbStatus(parts))
    assert not card.is_open() and card.header.text() == "▸ Use other database folders..."
    parts["nt"] = dbstatus.PartStatus("nt", state=dbstatus.MISSING)
    card.on_status(dbstatus.DbStatus(parts))
    assert card.is_open()
    card.set_open(False, user=True)                                         # the user's choice wins over later statuses
    card.on_status(dbstatus.DbStatus(parts))
    assert not card.is_open()


def test_the_tutorial_page_hosts_the_card_and_refreshes_the_status_after_saving(env, tmp_path):
    nt, tax, kr = make_dbs(tmp_path)
    page = TutorialPage()
    assert isinstance(page.existing, ExistingDbCard)
    refreshed = []
    page.db_status.refresh = lambda: refreshed.append(1)
    fill(page.existing, nt, tax, kr)
    page.existing.save_button.click()
    settle()
    assert refreshed == [1]
