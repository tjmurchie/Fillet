"""W96: the Plausibility page's status line, 'Check plausibility setup' button and one-click fallbacks (offscreen Qt).

No test here touches the network: the probe is always a fake."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_plausibility import PlausibilityPage  # noqa: E402
from fillet.wizard import plauscheck as pc, plausmodel as pm  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _ok_probe():
    return pc.ProbeResult(True, "", "HTTP 200", 0.1)


def _page():
    page = PlausibilityPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    return page, state


def test_page_shows_status_and_helpers_on_failed_check():
    page, state = _page()
    assert "ON" in page.status_label.text()
    assert page.helpers_box.isHidden()                          # nothing offered before a check shows trouble
    page._on_setup_checked(pc.checks_for(state, probe=lambda: pc.ProbeResult(False, "no-network", "mock"),
                                         flyguide=lambda: "/fg", free_gb=lambda p: 9.0), None)
    assert not page.helpers_box.isHidden()
    assert "GBIF cannot be reached" in page.setup_result.text()
    page._on_setup_checked(pc.checks_for(state, probe=_ok_probe, flyguide=lambda: "/fg", free_gb=lambda p: 9.0), None)
    assert page.helpers_box.isHidden() == (not pc.trouble(page.setup_checks))


def test_page_skip_fallback_asks_then_records(monkeypatch):
    page, state = _page()
    monkeypatch.setattr(page, "confirm", lambda *a, **k: False)
    assert page.take_fallback(pc.FB_SKIP) is False and pm.mode_of(state) == pm.MODE_PER_SAMPLE
    monkeypatch.setattr(page, "confirm", lambda *a, **k: True)
    assert page.take_fallback(pc.FB_SKIP) is True
    assert pm.mode_of(state) == pm.MODE_NONE and pc.fallback_of(state)["kind"] == pc.FB_SKIP
    assert "OFF" in page.status_label.text() and "Fallback" in page.status_label.text()
    assert not page.fallback_label.isHidden()


def test_page_regional_fallback_switches_mode():
    page, state = _page()
    assert page.take_fallback(pc.FB_REGIONAL) is True
    assert pm.mode_of(state) == pm.MODE_REGIONAL and pc.fallback_of(state)["kind"] == pc.FB_REGIONAL
    assert page.radio_regional.isChecked()


def test_page_palaeo_fallback_refuses_when_db_missing_and_is_loud(monkeypatch, tmp_path):
    page, state = _page()
    monkeypatch.setattr(pc, "palaeo_db_path", lambda: tmp_path / "gone.sqlite")
    assert page.take_fallback(pc.FB_PALAEO) is False
    assert "THE BUNDLED PALAEO DATABASE IS MISSING" in page.setup_result.text()
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE


def test_page_palaeo_fallback_builds_without_gbif(monkeypatch):
    page, state = _page()
    seen = {}
    monkeypatch.setattr(page, "build_now", lambda use_gbif=True: seen.setdefault("gbif", use_gbif))
    assert page.take_fallback(pc.FB_PALAEO) is True
    assert seen["gbif"] is False and pc.fallback_of(state)["kind"] == pc.FB_PALAEO


def test_page_check_button_runs_checks_without_starting_anything(monkeypatch):
    page, state = _page()
    submitted = []
    monkeypatch.setattr(page._tasks, "submit", lambda name, fn, cb: submitted.append((name, fn, cb)))
    assert page.check_setup() is True and submitted[0][0] == "setup-check"
    monkeypatch.setattr(pc, "default_network_probe", lambda *a, **k: pc.ProbeResult(True, "", "mock", 0.0))
    result = submitted[0][1]()
    assert isinstance(result, list) and any(c.key == "palaeo_db" for c in result)
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE                              # nothing changed

