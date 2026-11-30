"""Plausibility page: the Recommended badge on the regional option, its position, and the per-sample banner for new runs."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import plausmodel as pm, sitegeo  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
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


def _open(state):
    win = FilletLaunchWizard(state, validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.resize(1280, 900)
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(state)
    QTest.qWait(40)
    wait_for_tasks(10)
    return win, page


@pytest.fixture
def made():
    wins = []
    yield wins
    for w in wins:
        w.close_forced()


def test_badge_sits_beside_the_regional_radio_which_is_listed_first(made):
    win, page = _open(WizardState(workflow="batch", name="demo"))
    made.append(win)
    assert page.recommended_badge.text() == "Recommended" and page.recommended_badge.toolTip()
    assert page.radio_regional.property("recommended") is True
    order = [page.radio_regional, page.radio_per, page.radio_none]
    ys = [r.mapTo(page.mode_block, r.rect().topLeft()).y() for r in order]
    assert ys == sorted(ys), ys
    assert page.recommended_badge.parentWidget() is page.radio_regional.parentWidget()
    assert page.mode() == pm.MODE_PER_SAMPLE                    # the program default is still what a new run starts with


def _fake_table(tmp_path):
    from types import SimpleNamespace
    path = tmp_path / "regional.tsv"
    path.write_text("taxon\tstatus\nUrsus arctos\tplausible\n")
    return SimpleNamespace(id="site-demo", notes="", path=str(path), kind=sitegeo.REGISTRY_KIND)


def test_banner_without_a_regional_table_has_no_button_and_says_when_you_have_one(made):
    win, page = _open(WizardState(workflow="batch", name="demo"))
    made.append(win)
    assert page.banner_wanted() and not page.per_sample_banner.isHidden()
    text = page.per_sample_banner.label.text()
    assert "when you have a curated regional table" in text and "FlyGuide" in text
    assert page.use_regional_button.isHidden() and not page.regional_table_available()


def test_banner_with_a_registered_table_offers_the_button_and_the_regional_mode_warns_until_a_table_is_chosen(made, monkeypatch, tmp_path):
    monkeypatch.setattr(pm, "registered_site_tables", lambda: [_fake_table(tmp_path)])
    win, page = _open(WizardState(workflow="batch", name="demo"))
    made.append(win)
    assert page.banner_wanted() and not page.per_sample_banner.isHidden()
    assert "validated route" in page.per_sample_banner.label.text() and "FlyGuide" in page.per_sample_banner.label.text()
    assert not page.use_regional_button.isHidden() and page.use_regional_button.text() == "Use regional table"
    assert page.use_regional_button.toolTip()
    page.use_regional_button.click()
    assert page.mode() == pm.MODE_REGIONAL and page.radio_regional.isChecked()
    assert page.per_sample_banner.isHidden()
    assert not page.regional_warning.isHidden() and "no plausibility" in page.regional_warning.label.text()
    assert pm.regional_table_missing(page._state)
    page.use_selected_site_table()
    assert page.regional_warning.isHidden() and not pm.regional_table_missing(page._state)
    page.radio_per.setChecked(True)
    assert not page.per_sample_banner.isHidden() and page.regional_warning.isHidden()


def test_banner_is_not_shown_for_a_saved_run_or_other_modes(made, tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.profile_path = str(tmp_path / "demo.fillet_run.toml")
    win, page = _open(state)
    made.append(win)
    assert not page.banner_wanted() and page.per_sample_banner.isHidden()
    win2, page2 = _open(WizardState(workflow="batch", name="other"))
    made.append(win2)
    page2.radio_none.setChecked(True)
    assert page2.per_sample_banner.isHidden()
