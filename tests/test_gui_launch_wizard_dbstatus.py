"""Offscreen tests of the 'Databases set up on this machine' panel and its place on the Pre-setup and Databases pages."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import threading  # noqa: E402

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard import workers  # noqa: E402
from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.page_tutorial import TutorialPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets.db_status_panel import CHECKING_TEXT, READY_TEXT, DbStatusPanel  # noqa: E402
from fillet.wizard import dbstatus  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _status(**states):
    parts = {}
    for part in dbstatus.PARTS:
        st = dbstatus.PartStatus(part, state=states.get(part, dbstatus.VALID), path="/data/%s" % part)
        if st.state == dbstatus.VALID:
            st.fields = {"snapshot": "2026-07-20", "snapshot_source": "folder name", "accession_index": "present",
                         "file_date": "2026-06-12", "files": "nodes.dmp and names.dmp present", "built": "2026-09-09",
                         "build_id": "FILLET-KRAKEN-X", "sequences": "3,273,146", "size": "738.5 GB"}
        else:
            st.messages = ["not here"]
        if part == "taxonomy" and st.state == dbstatus.VALID:
            st.pairing = "paired with NT snapshot 2026-07-20 (recorded in the screening database manifest)"
        parts[part] = st
    return dbstatus.DbStatus(parts)


def test_all_valid_state():
    panel = DbStatusPanel(status_fn=lambda: _status())
    panel.set_status(_status())
    assert panel.summary.text() == READY_TEXT
    assert panel.summary.property("role") == "ok"
    assert not panel.new_button.isHidden() and panel.new_button.isFlat()
    assert not panel.new_button.isDefault()
    assert all(r.setup_button.isHidden() for r in panel.rows.values())
    assert "aired with NT snapshot 2026-07-20" in panel.rows["taxonomy"].details.text()
    assert "FILLET-KRAKEN-X" in panel.rows["kraken"].details.text()
    assert "3,273,146" in panel.rows["kraken"].details.text()


def test_missing_row_has_setup_button_and_opens_flow():
    calls = []

    from qtpy.QtWidgets import QVBoxLayout, QWidget

    class Window(QWidget):
        def start_setup(self, kind):
            calls.append(kind)
            return True

    win = Window()
    QVBoxLayout(win)
    panel = DbStatusPanel(win)
    win.layout().addWidget(panel)
    panel.set_status(_status(kraken=dbstatus.MISSING))
    assert panel.new_button.isHidden()
    assert not panel.rows["kraken"].setup_button.isHidden()
    assert panel.rows["nt"].setup_button.isHidden()
    assert panel.summary.text().startswith("1 of 3")
    panel.rows["kraken"].setup_button.click()
    assert calls == ["prepare-databases"]


def test_unreadable_row_is_amber_without_setup_button():
    panel = DbStatusPanel()
    panel.set_status(_status(nt=dbstatus.UNREADABLE))
    assert panel.rows["nt"].glyph.property("role") == "warn"
    assert panel.rows["nt"].setup_button.isHidden()
    assert panel.rows["nt"].details.property("role") == "warn"
    assert panel.summary.property("role") == "warn"


def test_checking_state_then_result():
    release = threading.Event()

    def slow():
        release.wait(5)
        return _status()

    panel = DbStatusPanel(status_fn=slow)
    panel.refresh()
    assert panel.checking and panel.summary.text() == CHECKING_TEXT
    assert not panel.refresh_button.isEnabled()
    assert CHECKING_TEXT in panel.rows["nt"].details.text()
    release.set()
    assert workers.wait_for_tasks(10)
    assert not panel.checking and panel.summary.text() == READY_TEXT
    assert panel.refresh_button.isEnabled()


def test_failed_check_is_shown_not_raised():
    def boom():
        raise RuntimeError("storage gone")

    panel = DbStatusPanel(status_fn=boom)
    panel.refresh()
    assert workers.wait_for_tasks(10)
    assert panel.status is not None and not panel.status.all_valid
    assert panel.rows["nt"].glyph.property("role") == "warn"


def test_result_after_panel_destroyed_is_dropped():
    release = threading.Event()
    panel = DbStatusPanel(status_fn=lambda: (release.wait(5), _status())[1])
    panel.refresh()
    panel.deleteLater()
    del panel
    QApplication.processEvents()
    release.set()
    assert workers.wait_for_tasks(10)


def test_taxonomy_row_tooltip_explains_pairing():
    panel = DbStatusPanel()
    tip = panel.rows["taxonomy"].title.toolTip()
    assert "separate NCBI download" in tip and "not tied to a taxdump" in tip and "pairing" in tip


def test_every_button_has_a_tooltip():
    panel = DbStatusPanel()
    for b in (panel.refresh_button, panel.new_button, *[r.setup_button for r in panel.rows.values()]):
        assert b.toolTip().strip()


def test_panel_is_on_both_pages_and_covered_by_tips():
    from fillet.wizard.state import WizardState
    tut = TutorialPage()
    dbp = DatabasesPage()
    dbp.set_state(WizardState(workflow="batch", name="x"))
    for page in (tut, dbp):
        assert isinstance(page.db_status, DbStatusPanel)
        page.apply_control_tips()
        assert not control_tips.uncovered(page, frozenset(("Next", "Back")))


def test_showing_a_page_runs_the_check(monkeypatch):
    seen = []
    monkeypatch.setattr(dbstatus, "check_all", lambda *a, **k: (seen.append(1), _status())[1])
    panel = DbStatusPanel()                      # picks check_all at construction
    panel.show()
    assert workers.wait_for_tasks(10)
    assert seen and panel.summary.text() == READY_TEXT
