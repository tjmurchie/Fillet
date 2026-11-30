"""Kraken2 is an advanced, warned choice: a casual click cannot select it, a loaded profile that names it still works."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.wizard import optionrows as rows  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _items(combo):
    return [combo.itemText(i) for i in range(combo.count())]


def _page(**options):
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    for key, value in options.items():
        state.set_option(key.replace("_", "-"), value)
    page = DatabasesPage()
    page.set_state(state)
    return page, state


# ---------------------------------------------------------------- the facts behind the warning

def test_warning_text_matches_the_code():
    """The claim is that Kraken2 reports are filtered by read count only; check it against the parsers."""
    import inspect

    from fillet import krakenutils
    uniq = inspect.signature(krakenutils.parse_krakenuniq_report).parameters
    two = inspect.signature(krakenutils.parse_kraken2_report).parameters
    assert "min_unique_kmers" in uniq and "max_dup_rate" in uniq
    assert "min_unique_kmers" not in two and "max_dup_rate" not in two
    assert uniq["min_unique_kmers"].default == 50
    assert "unique k-mer" in rows.KRAKEN2_WARNING and "50" in rows.KRAKEN2_WARNING


def test_guarded_choice_model():
    rec = load_catalogue().find("screener")
    assert set(rows.guarded_choices(rec)) == {"kraken2"}
    assert "kraken2" not in rows.selectable_choices(rec)
    assert "kraken2" in rows.selectable_choices(rec, "kraken2")
    assert rows.selectable_choices(rec) == ["auto", "krakenuniq"]
    assert rows.guarded_choices(load_catalogue().find("min-length")) == {}


# ---------------------------------------------------------------- Databases page

def test_default_is_auto_and_kraken2_is_not_offered():
    page, state = _page()
    assert page.screener.currentText() == "auto"
    assert _items(page.screener) == ["auto", "krakenuniq"]
    assert page.adv_kraken2.isChecked() is False and page.kraken2_box.isHidden()
    page.screener.setCurrentText("kraken2")                 # not an item: the combo ignores it
    assert "screener" not in state.options


def test_advanced_tick_shows_warning_but_does_not_select():
    page, state = _page()
    page.adv_kraken2.setChecked(True)
    assert not page.kraken2_box.isHidden()
    assert "Kraken2 does not report unique k-mer counts" in page.kraken2_warning.text()
    assert "screener" not in state.options and page.screener.currentText() == "auto"


def test_acknowledgement_selects_kraken2_and_clearing_it_returns_to_auto():
    page, state = _page()
    page.adv_kraken2.setChecked(True)
    page.kraken2_ack.setChecked(True)
    assert state.options["screener"] == "kraken2" and page.screener.currentText() == "kraken2"
    page.kraken2_ack.setChecked(False)
    assert "screener" not in state.options and page.screener.currentText() == "auto"
    assert "kraken2" not in _items(page.screener)


def test_closing_the_advanced_section_withdraws_kraken2():
    page, state = _page()
    page.adv_kraken2.setChecked(True)
    page.kraken2_ack.setChecked(True)
    page.adv_kraken2.setChecked(False)
    assert "screener" not in state.options and page.kraken2_box.isHidden() and not page.kraken2_ack.isChecked()


def test_profile_naming_kraken2_loads_and_opens_the_advanced_section():
    page, state = _page(screener="kraken2")
    assert state.options["screener"] == "kraken2"            # loading never rewrites the stored choice
    assert page.screener.currentText() == "kraken2"
    assert page.adv_kraken2.isChecked() and page.kraken2_ack.isChecked() and not page.kraken2_box.isHidden()
    # loading a different state afterwards closes the section again
    other = WizardState(workflow="batch", name="c")
    other.profile_path = "/q.toml"
    page.set_state(other)
    assert page.screener.currentText() == "auto" and not page.adv_kraken2.isChecked()
    assert "kraken2" not in _items(page.screener)


def test_switching_the_combo_away_from_kraken2_clears_the_acknowledgement():
    page, state = _page(screener="kraken2")
    page.screener.setCurrentText("krakenuniq")
    assert state.options["screener"] == "krakenuniq" and not page.kraken2_ack.isChecked()
    assert "kraken2" not in _items(page.screener)


def test_screener_widgets_have_tooltips():
    page, _ = _page()
    for widget in (page.screener, page.adv_kraken2, page.kraken2_ack):
        assert "What it does." in widget.toolTip()


# ---------------------------------------------------------------- the option row (Key decisions, Advanced)

def test_row_does_not_list_kraken2_by_default():
    state = WizardState(workflow="batch", name="b")
    row = SettingRow(load_catalogue().find("screener"), state)
    combo = row.editor()
    assert _items(combo) == ["auto", "krakenuniq"]
    assert "Databases page" in row.toolTip()


def test_row_with_a_loaded_kraken2_shows_it_with_the_warning_and_drops_it_after_reset():
    state = WizardState(workflow="batch", name="b")
    state.set_option("screener", "kraken2")
    row = SettingRow(load_catalogue().find("screener"), state)
    assert row.editor().currentText() == "kraken2"
    assert "Kraken2 does not report unique k-mer counts" in row.message_label.text()
    row.reset()
    assert "screener" not in state.options
    assert _items(row.editor()) == ["auto", "krakenuniq"]
    assert row.message_label.text() == "" or "Kraken2 does not report" not in row.message_label.text()
