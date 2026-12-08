"""The wizard's Save buttons ask for a FILE NAME (Save as), write the other run files next to it and say what was written."""
from __future__ import annotations

import os
import re
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

import wizard_golden_support as gold  # noqa: E402
from fillet.gui.launch_wizard import window as window_module  # noqa: E402
from fillet.gui.launch_wizard import page_simulation as ps  # noqa: E402
from fillet.gui.launch_wizard.widgets import saved_notice, sim_files  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard  # noqa: E402
from fillet.wizard import simtable as st  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402

PASTE = ("scientific_name\ttaxid\tgroup\taccessions\tread_pairs\tpct_of_library\tdamage\n"
         "Bison bison\t5\ttissue\tNC_012346.1; NC_012347.1\t600000\t60\ton\n")
SRC = Path(window_module.__file__).parent


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def win():
    w = FilletLaunchWizard(gold.batch_minimal(), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    w.resize(1280, 800)
    w.restart()
    yield w
    w.close_forced()


@pytest.fixture(autouse=True)
def _calls():
    saved_notice.CALLS.clear()


def test_save_dialog_gets_the_default_name_title_and_filter(win, tmp_path, monkeypatch):
    seen = []
    win.save_folder = str(tmp_path)

    def fake(parent, title, default, flt, **kw):
        seen.append((title, default, flt))
        return "", ""

    monkeypatch.setattr(window_module, "save_dialog", fake)
    assert win.save() is None
    title, default, flt = seen[0]
    assert title == "Save the run profile as"
    assert default == str(tmp_path / "minimal.fillet_run.toml")
    assert "*.fillet_run.toml" in flt and "*.toml" in flt and flt.startswith("Run profiles")


def test_cancel_writes_nothing_and_confirms_nothing(win, tmp_path, monkeypatch):
    win.save_folder = str(tmp_path)
    monkeypatch.setattr(window_module, "save_dialog", lambda *a, **k: ("", ""))
    assert win.save() is None and list(tmp_path.iterdir()) == [] and saved_notice.CALLS == []


def test_typed_name_controls_every_artifact_name_and_every_path_is_confirmed(win, tmp_path, monkeypatch):
    target = tmp_path / "chosen"
    monkeypatch.setattr(window_module, "save_dialog", lambda *a, **k: (str(target / "my_analysis.fillet_run.toml"), ""))
    paths = win.save()
    names = sorted(os.path.basename(p) for p in paths)
    assert names == sorted(["my_analysis.fillet_run.toml", "launch_my_analysis.sh", "my_analysis.README.md",
                            "my_analysis.fillet_run.manifest.json"])
    assert all(os.path.isfile(p) and os.path.dirname(p) == str(target) for p in paths)
    assert win.state.name == "my_analysis" and win.state.profile_path == str(target / "my_analysis.fillet_run.toml")
    title, shown = saved_notice.CALLS[-1]
    assert title == "Run saved" and shown == [os.path.abspath(p) for p in paths]
    assert str(target / "my_analysis.fillet_run.toml") in win.last_save_message


def test_plain_toml_suffix_is_also_stripped(win, tmp_path, monkeypatch):
    monkeypatch.setattr(window_module, "save_dialog", lambda *a, **k: (str(tmp_path / "other.toml"), ""))
    paths = win.save()
    assert os.path.basename(paths[0]) == "other.fillet_run.toml"


def test_existing_files_of_another_run_still_ask_and_no_keeps_the_old_name(win, tmp_path, monkeypatch):
    monkeypatch.setattr(window_module, "save_dialog", lambda *a, **k: (str(tmp_path / "dup.fillet_run.toml"), ""))
    assert win.save() is not None
    other = gold.batch_minimal()
    other.name = "something_else"
    win.state.profile_path = ""                      # a different run, not the one saved above
    win.state.name = "something_else"
    asked = []
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: asked.append(a[1]) or QMessageBox.StandardButton.No))
    saved_notice.CALLS.clear()
    assert win.save() is None
    assert asked == ["Replace existing files?"] and saved_notice.CALLS == []
    assert win.state.name == "something_else"        # the typed name was rolled back
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    assert win.save() is not None and saved_notice.CALLS


def test_show_saved_dialog_lists_paths_and_buttons_never_raise(tmp_path, monkeypatch):
    f = tmp_path / "a.txt"
    f.write_text("x")
    dlg = saved_notice.show_saved(None, [str(f)], "T")
    assert dlg.open_button.text() == "Open folder" and dlg.copy_button.text() == "Copy path"
    monkeypatch.setattr(saved_notice, "QDesktopServices", type("D", (), {"openUrl": staticmethod(lambda u: 1 / 0)}))
    assert saved_notice.open_folder(str(tmp_path)) is False        # guarded
    dlg.copy_button.click()
    assert QApplication.clipboard().text() == str(f)
    assert saved_notice.open_folder(str(tmp_path / "missing")) is False
    assert saved_notice.show_saved(None, [], "T") is None


def test_status_note_sets_text_and_full_path_tooltip(tmp_path):
    from qtpy.QtWidgets import QLabel
    lab = QLabel()
    saved_notice.mark_saved(lab, "saved", str(tmp_path / "f.tsv"))
    assert lab.text() == "saved" and lab.toolTip() == str(tmp_path / "f.tsv")


# ------------------------------------------------------------------------------------------ template and manifest saves

def test_simulation_template_save_confirms_the_paths(tmp_path, monkeypatch):
    from qtpy.QtWidgets import QWidget
    target = tmp_path / "my_manifest.csv"
    monkeypatch.setattr(sim_files, "save_dialog", lambda *a, **k: (str(target), ""))
    got = sim_files.create_template(QWidget(), "manifest")
    assert got == str(target) and os.path.isfile(got)
    title, shown = saved_notice.CALLS[-1]
    assert title == "Template saved" and shown[0] == str(target) and len(shown) == 2       # the README beside it too


def _page(tmp_path):
    from test_gui_launch_wizard_simulation import make_page
    return make_page(tmp_path)


def test_unsaved_table_asks_for_the_manifest_file_name_and_writes_the_design_next_to_it(tmp_path, monkeypatch):
    page, state = _page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path("", emit=True)
    asked = []
    out = tmp_path / "chosen"
    out.mkdir()
    monkeypatch.setattr(ps, "save_dialog", lambda parent, title, default, flt, **k: (asked.append((title, default)) or str(out / "bison_ground_truth_manifest.csv"), ""))
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Save))
    assert page.confirm_unsaved() is True
    assert asked[0][0] == "Save the manifest as" and asked[0][1].endswith("_ground_truth_manifest.csv")
    assert (out / "bison_ground_truth_manifest.csv").is_file() and (out / ("bison" + st.DESIGN_SUFFIX)).is_file()
    assert page.planned_paths() == (str(out / "bison_ground_truth_manifest.csv"), str(out / ("bison" + st.DESIGN_SUFFIX)))
    title, shown = saved_notice.CALLS[-1]
    assert title == "Simulation files saved" and str(out / "bison_ground_truth_manifest.csv") in shown
    page.close()


def test_manifest_save_as_cancel_writes_nothing(tmp_path, monkeypatch):
    page, state = _page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path("", emit=True)
    monkeypatch.setattr(ps, "save_dialog", lambda *a, **k: ("", ""))
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Save))
    assert page.confirm_unsaved() is False and saved_notice.CALLS == []
    page.close()


def test_paths_for_manifest_uses_the_typed_stem():
    m, d = st.paths_for_manifest("/x/foo_ground_truth_manifest.csv")
    assert (m, d) == ("/x/foo_ground_truth_manifest.csv", "/x/foo" + st.DESIGN_SUFFIX)
    m, d = st.paths_for_manifest("/x/plain.csv")
    assert d == "/x/plain" + st.DESIGN_SUFFIX


# ------------------------------------------------------------------------------------------ source-level guards

@pytest.mark.parametrize("rel", ["window.py", "widgets/template_bar.py", "page_simulation.py"])
def test_no_folder_chooser_remains_in_the_save_paths(rel):
    text = (SRC / rel).read_text(encoding="utf-8")
    assert "getExistingDirectory" not in text


def test_every_remaining_folder_chooser_is_a_choose_a_folder_not_a_save():
    allowed = {"widgets/path_field.py", "widgets/registry_box.py", "widgets/existing_db_card.py"}
    for p in SRC.rglob("*.py"):
        rel = str(p.relative_to(SRC))
        if "getExistingDirectory" in p.read_text(encoding="utf-8"):
            assert rel in allowed, rel


def test_every_save_file_dialog_has_a_confirmation_path():
    """Each module that opens a Save as dialog also tells the user what was written (status line with a path, or the shared notice)."""
    for rel in ("window.py", "widgets/template_bar.py", "page_simulation.py", "widgets/sim_files.py", "page_fossil.py", "page_map.py",
                "page_samples.py", "page_launch.py"):
        text = (SRC / rel).read_text(encoding="utf-8")
        assert re.search(r"saved_notice|saved to|Saved the|Commands saved|exported to", text), rel
