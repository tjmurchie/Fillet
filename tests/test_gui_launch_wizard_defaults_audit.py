"""Audit (GUI): the initial value of every wizard control is the Fillet default, and the 'changed' dot and Reset behave."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QCheckBox, QComboBox, QLineEdit  # noqa: E402

from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.page_prepare_dbs import PrepareDbsPage  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.page_site import SitePage  # noqa: E402
from fillet.gui.launch_wizard.widgets.path_field import PathField, PathListField  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.wizard import defaults as D  # noqa: E402
from fillet.wizard import optionrows as rows  # noqa: E402
from fillet.wizard import sitegeo  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.state import WizardState, values_equal  # noqa: E402

WORKFLOWS = ("batch", "metagenome", "classify", "prepare-databases", "prepare-site")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _editor_value(row: SettingRow):
    ed = row.editor()
    kind = row._kind
    if kind == "bool":
        return ed.isChecked()
    if kind == "choice":
        return ed.currentData()
    if kind in ("int", "float", "text", "str_list"):
        return ed.text()
    if isinstance(ed, PathField):
        return ed.text()
    if isinstance(ed, PathListField):
        return ed.paths()
    return None


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_fresh_rows_show_the_default_and_no_changed_marker(workflow):
    cat = load_catalogue()
    table = D.effective_defaults(workflow)
    n = 0
    for rec in cat.records:
        if rec.scope == "sample" or not rec.applies_to(workflow):
            continue
        state = WizardState(workflow=workflow, name="audit")
        row = SettingRow(rec, state)
        default = table[rec.id]
        info = row.info()
        assert not info.changed and row.dot.text() == "" and row.reset_button.isHidden(), rec.id
        shown = _editor_value(row)
        kind = row._kind
        if default.source in ("auto", "runtime") or default.value is None:
            assert shown in ("", [], None, False) or kind in ("threads", "choice"), (rec.id, shown)
        elif kind == "bool":
            assert shown is bool(rows.to_display(rec, default.value)), (rec.id, shown)
        elif kind == "choice":
            assert str(shown) == str(default.value), (rec.id, shown)
        elif kind in ("int", "float"):
            assert float(shown) == float(default.value), (rec.id, shown)
        elif kind == "text":
            assert shown == str(default.value), (rec.id, shown)
        n += 1
    assert n > 20


def test_reset_marker_and_button_follow_a_change():
    cat = load_catalogue()
    state = WizardState(workflow="batch", name="audit")
    rec = cat.find("min-length")
    row = SettingRow(rec, state)
    default = D.effective_defaults("batch")["min-length"].value
    row.editor().setText(str(int(default) + 3))
    row._commit_text()
    assert row.info().changed and row.dot.text() != "" and not row.reset_button.isHidden()
    assert "min-length" in state.options
    row.reset_button.click()
    assert not row.info().changed and row.dot.text() == "" and row.reset_button.isHidden()
    assert "min-length" not in state.options and row.editor().text() == str(int(default))


def test_typing_the_default_clears_the_marker():
    state = WizardState(workflow="batch", name="audit")
    row = SettingRow(load_catalogue().find("min-length"), state)
    default = D.effective_defaults("batch")["min-length"].value
    row.editor().setText(str(int(default) + 1))
    row._commit_text()
    assert row.info().changed
    row.editor().setText(str(int(default)))
    row._commit_text()
    assert not row.info().changed and "min-length" not in state.options


# ---------------------------------------------------------------- controls that are not setting rows

def test_databases_page_starts_at_the_defaults():
    table = D.effective_defaults("batch")
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"                    # no per-user path fill
    page = DatabasesPage()
    page.set_state(state)
    assert page.screener.currentText() == str(table["screener"].value)
    assert page.radio_shared.isChecked() is bool(table["shared-db"].value)
    assert not page.radio_reuse.isChecked() and table["skip-build-db"].value is False
    assert not state.options                          # showing the page writes nothing


def test_samples_page_custom_controls_start_at_the_defaults():
    table = D.effective_defaults("classify")
    page = SamplesPage()
    state = WizardState(workflow="classify", name="c")
    page.set_state(state)
    assert page.polyg.isChecked() is bool(table["poly-g-trim"].value) if "poly-g-trim" in table else not page.polyg.isChecked()
    assert page.sim_check.isChecked() is bool(table["simulation"].value)
    assert not hasattr(page, "sim_fraction")          # the minimum resolution fraction is on the Simulation page (Stage 1b)
    assert page.platform.currentText() == ""


def test_site_page_starts_at_the_defaults():
    table = D.effective_defaults("prepare-site")
    page = SitePage()
    state = WizardState(workflow="prepare-site", name="s")
    page.set_state(state)
    assert page.precision.currentData() == table["site.precision"].value
    assert {k for k, b in page.group_boxes.items() if b.isChecked()} == set(table["site.taxa"].value)
    assert tuple(table["site.taxa"].value) == tuple(sitegeo.DEFAULT_TAXA)
    assert page.chk_gbif.isChecked() is table["site.gbif"].value
    assert page.chk_palaeo.isChecked() is table["site.palaeo"].value


def test_prepare_page_steps_start_on_and_the_tier_is_the_default():
    table = D.effective_defaults("prepare-databases")
    page = PrepareDbsPage()
    state = WizardState(workflow="prepare-databases", name="p")
    state.profile_path = "/p.toml"
    page.set_state(state)
    assert page.tier.currentData() == table["prepare.build-tier"].value
    for chk, opt in ((page.chk_tax, "prepare.skip-taxonomy"), (page.chk_index, "prepare.skip-index"),
                     (page.chk_check, "prepare.skip-healthcheck")):
        assert chk.isChecked() is (not table[opt].value), opt        # a ticked step is a skip flag left at its default
    for opt in ("prepare.skip-taxonomy", "prepare.skip-index", "prepare.skip-healthcheck"):
        assert opt not in state.options
