"""W92 fixes: inert --ref-mode choices hidden, new-run plausibility default constant, licence/NOTICE text, measured numbers."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

from fillet.wizard import optionrows as rows  # noqa: E402
from fillet.wizard import plausmodel as pm  # noqa: E402
from fillet.wizard import sitemap_data  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def test_inert_ref_mode_choices_are_hidden_but_legal():
    rec = load_catalogue().find("ref-mode")
    assert set(rows.inert_choices(rec)) == {"organelles-only", "organelles-markers", "full"}
    offered = rows.selectable_choices(rec)
    assert "organelles-prokaryotes" in offered and "organelles-prokaryotes-no-plant-mito" in offered
    assert not set(offered) & {"organelles-only", "organelles-markers", "full"}
    assert "full" in rows.selectable_choices(rec, "full")                     # a loaded value still shows
    assert "full" in rows.effective_choices(rec)                              # still legal for the command line
    assert rows.inert_choices(load_catalogue().find("min-length")) == {}


def test_new_run_default_is_per_sample_and_a_noop():
    assert pm.NEW_RUN_DEFAULT_MODE == pm.MODE_PER_SAMPLE
    state = WizardState(workflow="batch", name="t")
    assert pm.apply_new_run_default(state) is False
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE


def test_new_run_default_regional_applies_once_to_fresh_runs_only(monkeypatch):
    monkeypatch.setattr(pm, "NEW_RUN_DEFAULT_MODE", pm.MODE_REGIONAL)
    fresh = WizardState(workflow="batch", name="t")
    assert pm.apply_new_run_default(fresh) is True
    assert pm.mode_of(fresh) == pm.MODE_REGIONAL
    pm.apply_mode(fresh, pm.MODE_PER_SAMPLE)                                   # the user changes it back ...
    assert pm.apply_new_run_default(fresh) is False                            # ... and it is not applied again
    assert pm.mode_of(fresh) == pm.MODE_PER_SAMPLE
    opened = WizardState(workflow="batch", name="t")
    opened.profile_path = "/p.toml"
    assert pm.apply_new_run_default(opened) is False                           # a saved profile is never touched


def test_ecoregion_licence_text_is_correct():
    readme = (ROOT / "src" / "fillet" / "data" / "map" / "README.md").read_text(encoding="utf-8")
    assert "CC BY 4.0" in readme and "Dinerstein" in readme
    assert "free to use with" not in readme
    notice = (ROOT / "NOTICE").read_text(encoding="utf-8")
    for needle in ("Natural Earth", "ETOPO1", "RESOLVE Ecoregions 2017", "CC BY 4.0", "public domain"):
        assert needle in notice
    layer = [t for t in sitemap_data.LAYERS if t[0] == sitemap_data.LAYER_ECOREGIONS] if hasattr(sitemap_data, "LAYERS") else []
    if layer:
        assert "CC BY 4.0" in layer[0][2]


def test_presetup_text_carries_measured_numbers():
    page = (ROOT / "src" / "fillet" / "data" / "help" / "pages" / "tutorial.md").read_text(encoding="utf-8")
    assert "Measured on a 128-core, 2 TB RAM Linux server" in page
    assert "740 GB" in page and "40 to 48 hours" in page and "450 to 560 GB" in page
    from fillet.gui.launch_wizard.page_prepare_dbs import STEP_TIMES
    assert "13 hours" in STEP_TIMES["nt"] and "20 hours" in STEP_TIMES["kraken"]


def test_welcome_page_has_a_flyguide_row():
    pytest.importorskip("qtpy")
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    assert app is not None
    from fillet.gui.launch_wizard.page_welcome import WelcomePage
    page = WelcomePage()
    page.refresh_tools()
    assert page._flyguide_row["name"].text() == "FlyGuide"
    assert page._flyguide_row["detail"].text()


def test_status_panel_path_label_elides_instead_of_widening():
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    assert app is not None
    from fillet.gui.launch_wizard.widgets.db_status_panel import _ElidedLabel
    lab = _ElidedLabel("/mnt/" + "very_long_folder_name/" * 12 + "2026-06-11")
    assert lab.minimumSizeHint().width() == 0
    assert lab.text().endswith("2026-06-11")                                   # the full text is kept
