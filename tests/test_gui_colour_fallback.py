"""Grey-tree guard: a saved 'Simulation truth' colour mode must not paint a file that has no simulation data all grey.
Run in its own process (Qt).  Settings are isolated in a temp dir; the real ~/.config is never touched."""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    cfg = tmp_path_factory.mktemp("cfg_colour_fallback")
    os.environ["XDG_CONFIG_HOME"] = str(cfg)
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(cfg))
    QSettings.setPath(QSettings.IniFormat, QSettings.UserScope, str(cfg))
    return QApplication.instance() or QApplication([])


def _pump(secs: float = 0.2) -> None:
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


def _wait(cond, timeout: float = 30.0) -> bool:
    t = time.time()
    while time.time() - t < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


def _plain_file(tmp_path) -> Path:
    from w41a_fixture import build_fixture
    return build_fixture(tmp_path / "plain.fillet", 20)


def _sim_file(tmp_path) -> Path:
    import test_simulation_explorer as T
    from fillet.viewer_sqlite import write_viewer_sqlite
    p = tmp_path / "sim.fillet"
    write_viewer_sqlite(
        p, T._make_tax(), [T._assignment("2", read_id="a"), T._assignment("3", read_id="b")], [],
        simulation_sample_id="S1",
        simulation_read_rows=[T._sim_read_row(f"a{i}", "2", "2", category="TP_exact") for i in range(5)],
        simulation_taxon_rows=[T._sim_taxon_row("2", n_simulated=5, n_TP_exact=5, n_unclassified=0)])
    return p


def _set_saved(mode: str) -> None:
    s = QSettings("TackleBox", "Fillet")
    s.setValue("defaults/colorBy", mode)
    s.sync()


def _saved() -> str:
    s = QSettings("TackleBox", "Fillet")
    s.sync()
    return str(s.value("defaults/colorBy", ""))


def _open(w, path) -> None:
    w.open_db(str(path))
    assert _wait(lambda: getattr(w, "_db", None) is not None and w._db_path == str(path)
                 if hasattr(w, "_db_path") else getattr(w, "_db", None) is not None)
    _pump(0.8)


def _read_nodes(w):
    out, stack = [], [w._tree_widget._root]
    while stack:
        n = stack.pop()
        if n is None:
            continue
        out.append(n)
        stack.extend(n.children)
    return [n for n in out if n.reads > 0]


def _new_window():
    from fillet.gui.explainer_widgets import ExplainerHub
    from fillet.gui.main_window import FilletMainWindow
    ExplainerHub.reset_instance()
    w = FilletMainWindow()
    w.resize(1400, 900)
    w.show()
    _pump(0.3)
    return w


def _close(w) -> None:
    w.hide()
    w.deleteLater()
    _pump(0.3)


@pytest.mark.parametrize("mode", ["simulation", "simulation_flat"])
def test_saved_sim_mode_on_file_without_sim_data_falls_back_to_tier(tmp_path, mode):
    from fillet.gui.tree_graphics import C_BORDER, _metric_color
    _set_saved(mode)
    w = _new_window()
    try:
        assert w._color_by_combo.currentData() == mode          # restored verbatim before any file is open
        _open(w, _plain_file(tmp_path))
        assert w._db.has_simulation_data() is False
        assert w._color_by_combo.currentData() == "tier"
        assert w._tree_widget._color_by == "tier"
        assert w._legend_panel._colour_by_combo.currentData() == "tier"
        assert w._legend_panel._color_mode == "tier"
        nodes = _read_nodes(w)
        assert nodes
        colours = {_metric_color(n, w._tree_widget._color_by).name() for n in nodes}
        assert colours != {C_BORDER.name()}                      # not an all-grey tree
        # the fallback is not persisted: closing keeps the saved preference
        w._save_toolbar_settings()
        assert _saved() == mode
    finally:
        _close(w)


def test_saved_preference_is_restored_and_selectable_on_a_simulation_file(tmp_path):
    _set_saved("simulation")
    w = _new_window()
    try:
        _open(w, _plain_file(tmp_path))
        assert w._color_by_combo.currentData() == "tier"
        for key in ("simulation", "simulation_flat"):
            i = w._color_by_combo.findData(key)
            assert not w._color_by_combo.model().item(i).isEnabled()
        _open(w, _sim_file(tmp_path))
        assert w._db.has_simulation_data() is True
        for key in ("simulation", "simulation_flat"):
            i = w._color_by_combo.findData(key)
            assert w._color_by_combo.model().item(i).isEnabled()
            j = w._legend_panel._colour_by_combo.findData(key)
            assert w._legend_panel._colour_by_combo.model().item(j).isEnabled()
        assert w._color_by_combo.currentData() == "simulation"      # saved preference came back
        assert w._tree_widget._color_by == "simulation"
        assert w._legend_panel._colour_by_combo.currentData() == "simulation"
        # and the user can pick the other simulation mode
        w._legend_panel._colour_by_combo.setCurrentIndex(w._legend_panel._colour_by_combo.findData("simulation_flat"))
        assert w._tree_widget._color_by == "simulation_flat"
    finally:
        _close(w)


def test_manual_choice_after_fallback_supersedes_the_saved_preference(tmp_path):
    _set_saved("simulation")
    w = _new_window()
    try:
        _open(w, _plain_file(tmp_path))
        w._color_by_combo.setCurrentIndex(w._color_by_combo.findData("damage"))
        w._save_toolbar_settings()
        assert _saved() == "damage"
        _open(w, _sim_file(tmp_path))
        assert w._color_by_combo.currentData() == "damage"          # not yanked back to simulation
    finally:
        _close(w)


def test_gate_falls_back_for_any_disabled_selected_mode():
    from types import SimpleNamespace
    from qtpy.QtWidgets import QComboBox
    from fillet.gui.main_window import _apply_colour_mode_fallback
    QApplication.instance() or QApplication([])
    combo = QComboBox()
    combo.addItem("Tier", "tier")
    combo.addItem("Other", "other")
    combo.setCurrentIndex(1)
    combo.model().item(1).setEnabled(False)
    owner = SimpleNamespace()
    _apply_colour_mode_fallback(owner, combo)
    assert combo.currentData() == "tier" and owner._color_fallback_from == "other"
    combo.model().item(1).setEnabled(True)
    _apply_colour_mode_fallback(owner, combo)
    assert combo.currentData() == "other" and owner._color_fallback_from is None
