"""The template bar and its use on the Samples, Fossil and Plausibility pages (offscreen)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QUrl  # noqa: E402
from qtpy.QtGui import QDesktopServices  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox, QWidget  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.page_fossil import FossilPage  # noqa: E402
from fillet.gui.launch_wizard.page_plausibility import PlausibilityPage  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets import template_bar as tb  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import templates as tp  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    for name in ("warning", "information", "question"):
        monkeypatch.setattr(QMessageBox, name, lambda *a, **k: QMessageBox.StandardButton.No)
    remembered = {"folder": ""}
    monkeypatch.setattr(tb.TemplateBar, "remembered_folder", lambda self: remembered["folder"])
    monkeypatch.setattr(tb.TemplateBar, "remember_folder", lambda self, f: remembered.update(folder=f))
    monkeypatch.setattr(tb, "save_dialog", lambda parent, caption, default, flt, **k: (default, ""))   # Save as: accept the default


class Host(QWidget):
    PAGE_KEY = "samples"


def bar(template_id, profile="", handler=None):
    return tb.TemplateBar(template_id, profile_provider=lambda: profile, load_handler=handler)


def test_bar_has_every_control_with_a_tooltip(tmp_path):
    host = Host()
    b = bar("metadata")
    b.setParent(host)
    b.write_in(str(tmp_path))
    control_tips.apply_control_tips(host)
    assert not control_tips.uncovered(host)
    captions = {control_tips.caption_of(w) for w in control_tips.controls(host)}
    assert {tb.WRITE_TEXT, tb.LOAD_TEXT, tb.OPEN_TEXT, tb.COPY_TEXT, tb.EXAMPLE_TEXT, tb.GUIDE_TEXT, "Template columns",
            "Template file path"} <= captions


def test_variant_choice_only_for_metadata(tmp_path):
    meta, fossil = bar("metadata"), bar("fossil")
    assert [meta.variant_combo.itemData(i) for i in range(meta.variant_combo.count())] == ["Essential", "Ecology", "Full"]
    assert meta.variant_combo.isHidden() is False and fossil.variant_combo.isHidden() is True
    meta.set_variant("Full")
    path = meta.write_in(str(tmp_path))
    assert open(path, encoding="utf-8").readline().rstrip("\n").split("\t") == tp.get("metadata").columns("Full")


def test_write_shows_the_path_and_the_next_step(tmp_path):
    b = bar("fossil", profile=str(tmp_path / "run.fillet_run.toml"))
    seen = []
    b.written.connect(seen.append)
    assert not b.path_row.isVisibleTo(b)
    path = b.write_clicked()
    assert path == str(tmp_path / "fossil_table_template.tsv") and os.path.isfile(path) and seen == [path]
    assert b.path_row.isVisibleTo(b) and b.path_edit.text() == path and b.path_edit.isReadOnly()
    assert path in b.info.text() and tp.FILL_IN_TEXT in b.info.text()
    assert "live" in b.hint.text()


def test_second_write_never_overwrites(tmp_path):
    b = bar("plausible-taxa", profile=str(tmp_path / "x.toml"))
    first = b.write_clicked()
    second = b.write_clicked()
    assert first != second and second.endswith("_1.tsv") and os.path.isfile(first)


def test_column_guide_option_writes_the_readme(tmp_path):
    b = bar("captive-prone")
    b.guide_check.setChecked(True)
    path = b.write_in(str(tmp_path))
    assert b.readme_path == tp.readme_path_for(path) and os.path.isfile(b.readme_path)
    assert b.readme_path in b.info.text()
    b2 = bar("captive-prone")
    b2.example_check.setChecked(False)
    assert len(open(b2.write_in(str(tmp_path)), encoding="utf-8").read().splitlines()) == 1


def test_save_as_starts_in_the_profile_folder_then_the_remembered_one_and_the_typed_name_is_used(tmp_path, monkeypatch):
    from fillet.gui.launch_wizard.widgets import saved_notice
    asked = []
    chosen = tmp_path / "chosen"
    chosen.mkdir()
    typed = chosen / "my_fossils.tsv"
    monkeypatch.setattr(tb, "save_dialog", lambda parent, caption, default, flt, **k: (asked.append((caption, default, flt)) or str(typed), ""))
    saved_notice.CALLS.clear()
    b = bar("fossil")
    assert b.write_clicked() == str(typed) and os.path.isfile(typed)
    assert asked[0][0] == "Save the template as" and asked[0][1].endswith("fossil_table_template.tsv")
    assert saved_notice.CALLS and saved_notice.CALLS[-1][1][0] == str(typed)      # the path is confirmed
    b.write_clicked()
    assert os.path.dirname(asked[1][1]) == str(chosen)                            # remembered folder is the next start
    other = tmp_path / "run"
    other.mkdir()
    b2 = bar("fossil", profile=str(other / "p.toml"))
    b2.write_clicked()
    assert os.path.dirname(asked[2][1]) == str(other)


def test_cancelled_save_as_writes_nothing(tmp_path, monkeypatch):
    monkeypatch.setattr(tb, "save_dialog", lambda *a, **k: ("", ""))
    b = bar("fossil", profile=str(tmp_path / "p.toml"))
    assert b.write_clicked() == "" and b.written_path == "" and list(tmp_path.iterdir()) == []


def test_unwritable_folder_shows_an_error(tmp_path):
    b = bar("fossil")
    assert b.write_in(str(tmp_path / "missing")) == ""
    assert "could not be written" in b.status.text() and b.status.isVisibleTo(b)


def test_copy_path_and_open_folder(tmp_path, monkeypatch):
    b = bar("fossil")
    assert not b.copy_path() and not b.open_folder()
    path = b.write_in(str(tmp_path))
    assert b.copy_path() and QApplication.clipboard().text() == path
    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url.toLocalFile()) or True)
    assert b.open_folder() and opened == [str(tmp_path)]


def test_loading_a_bad_file_shows_the_problem_and_loads_nothing(tmp_path):
    got = []
    b = bar("captive-prone", handler=got.append)
    bad = tmp_path / "bad.tsv"
    bad.write_text("taxon\trank\treason\tnote\nGinkgo\tgenus\t\t\n", encoding="utf-8")
    res = b.load_file(str(bad))
    assert not res.ok and got == []
    assert "cannot be used yet" in b.status.text() and "no reason" in b.status.text()
    assert b.status.property("role") == "error"


def test_loading_a_good_file_hands_it_over_and_warns_about_the_example(tmp_path):
    got, loaded = [], []
    b = bar("plausible-taxa", handler=got.append)
    b.loaded.connect(loaded.append)
    path = b.write_in(str(tmp_path))
    res = b.load_file(path)
    assert res.ok and got == [path] and loaded == [path]
    assert "example row" in b.status.text()
    fine = tmp_path / "fine.tsv"
    fine.write_text("name\tplausible_from_ka_BP\nZea mays\t2\n", encoding="utf-8")
    assert b.load_file(str(fine)).ok and b.status.property("role") == ""


def test_load_button_uses_the_file_chooser(tmp_path, monkeypatch):
    got = []
    b = bar("plausible-taxa", handler=got.append)
    fine = tmp_path / "fine.tsv"
    fine.write_text("name\nZea mays\n", encoding="utf-8")
    monkeypatch.setattr(tb.TemplateBar, "choose_file", lambda self: str(fine))
    assert b.load_clicked().ok and got == [str(fine)]
    monkeypatch.setattr(tb.TemplateBar, "choose_file", lambda self: "")
    assert b.load_clicked() is None


# ---------------------------------------------------------------------------------------------- the pages

def settle():
    assert wait_for_tasks(10)
    QApplication.processEvents()


def test_samples_page_template_bar_writes_and_loads_metadata(tmp_path):
    page = SamplesPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    assert page.template_bar.template.id == "metadata"
    assert not hasattr(page, "template_button")
    page.template_bar.set_variant("Ecology")
    path = page.template_bar.write_in(str(tmp_path))
    filled = tmp_path / "filled.tsv"
    assert open(path, encoding="utf-8").readline().rstrip("\n").split("\t") == tp.get("metadata").columns("Ecology")
    cols = tp.get("metadata").columns("Ecology")
    row = {"library_id": "L1", "platform": "NextSeq1000", "r1_path": "/data/a.fastq.gz", "latitude": "54.5", "longitude": "-3.2",
           "age_BP": "9000", "site_name": "Cave"}
    filled.write_text("\t".join(cols) + "\n" + "\t".join(row.get(c, "") for c in cols) + "\n", encoding="utf-8")
    res = page.template_bar.load_file(str(filled))
    settle()
    assert res.ok
    assert state.options["metadata"] == str(filled) and page.metadata_field.text() == str(filled)
    assert page._model.sheet().rows and page._model.sheet().rows[0][cols.index("site_name")] == "Cave"


def test_fossil_page_uses_the_shared_bar_and_keeps_its_template_method(tmp_path):
    page = FossilPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    assert page.template_bar.template.id == "fossil" and page.template_button is page.template_bar.write_button
    target = page.write_template(str(tmp_path / "tmpl.tsv"))
    assert target == str(tmp_path / "tmpl.tsv") and target in page.template_message and target in page.template_bar.info.text()
    again = page.write_template(str(tmp_path / "tmpl.tsv"))
    assert again == str(tmp_path / "tmpl_1.tsv")
    filled = tmp_path / "filled.tsv"
    filled.write_text("taxon\tsite_name\n9900\tCave A\n", encoding="utf-8")
    assert page.template_bar.load_file(str(filled)).ok
    settle()
    assert state.options["fossil-table"] == str(filled)
    assert page._model.sheet().rows and page._model.sheet().rows[0][0] == "9900"


def test_plausibility_page_has_a_bar_for_each_override_file_but_not_the_fossil_row(tmp_path):
    page = PlausibilityPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    for option in ("plausible-taxa", "never-implausible", "captive-prone", "regional-taxa"):
        found = page.template_bar_for(option)
        assert found is not None and found.template.id == option, option
    assert page.template_bar_for("fossil-table") is None
    assert len(page.findChildren(tb.TemplateBar)) == 4


def test_plausibility_page_loads_a_filled_override_as_the_option(tmp_path):
    page = PlausibilityPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    bar_ = page.template_bar_for("never-implausible")
    path = bar_.write_in(str(tmp_path))
    changed = []
    page.state_changed.connect(lambda *a: changed.append(a))
    assert bar_.load_file(path).ok
    assert state.options["never-implausible"] == path and changed
    bad = tmp_path / "bad.tsv"
    bad.write_text("colour\nred\n", encoding="utf-8")
    assert not page.template_bar_for("plausible-taxa").load_file(str(bad)).ok
    assert not state.options.get("plausible-taxa")


def test_plausibility_page_tooltips_cover_the_bars():
    page = PlausibilityPage()
    page.set_state(WizardState(workflow="batch", name="t"))
    page.apply_control_tips()
    assert not [m for m in control_tips.uncovered(page) if "emplate" in m or "Copy path" in m or "Open folder" in m]
