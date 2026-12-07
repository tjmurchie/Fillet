"""W39: compact default side-dock widths and the Taxon-details value column that sits right beside its row header."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtWidgets import QApplication, QGridLayout, QLabel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


_NODE = {
    "taxid": "9999", "name": "Urocitellus parryii", "rank": "species", "flags": [], "children": [],
    "metrics": {
        "by_sample": {"a_really_long_sample_identifier_for_the_per_sample_block": {"hard_reads": 5, "mean_damage_score": 0.1}},
        "hard_reads": 28944, "direct_hard_reads": 28944, "weighted_reads": 27000.5,
        "mean_damage_score": 0.109,
        "simulation_n_simulated": 4230, "simulation_called": {"TP_exact": 1637, "near_TP": 12},
        "simulation_n_TP_exact": 1637, "simulation_n_pTP": 2112, "simulation_recall": 0.9,
        "simulation_divergence": 0.0, "simulation_mean_tas": 0.8, "rpm": 12.5,
    },
    "deconvolution": [{"name": "Urocitellus parryii plesius with a very long subspecies name", "proportion": 0.6,
                       "ci_low": 0.5, "ci_high": 0.7, "bayes_factor": 12.0}],
}


def _panel(width: int):
    from fillet.gui.main_window import TaxonDetailPanel
    p = TaxonDetailPanel()
    p.resize(width, 700)
    p.show_node(_NODE)
    p.show()
    QApplication.processEvents()
    inner = p._inner
    inner.resize(p._scroll.viewport().width(), 1500)
    QApplication.processEvents()
    return p


def _rows(p):
    """(label_widget, value_widget) for every two-column metric grid row in the details table."""
    out = []
    lay = p._inner.layout()
    for i in range(lay.count()):
        sub = lay.itemAt(i).layout()
        if isinstance(sub, QGridLayout):
            for r in range(sub.rowCount()):
                a, b = sub.itemAtPosition(r, 0), sub.itemAtPosition(r, 1)
                if a is not None and b is not None and a.widget() is not None and b.widget() is not None:
                    out.append((a.widget(), b.widget()))
    return out


def test_long_label_is_elided_with_full_text_available():
    from fillet.gui.main_window import _ElidedLabel
    p = _panel(300)
    lbl = p._field_labels["Reads called here by outcome"]
    assert isinstance(lbl, _ElidedLabel)
    assert lbl.full_text() == "Reads called here by outcome"
    assert lbl.is_elided()
    assert lbl.width() <= p.LABEL_MAX_W
    # the full text is what the tooltip shows (paintEvent elides; tooltips come from full_text())
    lbl.setExtraTip("extra")
    assert lbl.full_text() in "Reads called here by outcome"
    p.close()


def test_short_label_not_elided_and_keeps_registered_tip():
    p = _panel(300)
    lbl = p._field_labels["Direct reads"]
    assert not lbl.is_elided()
    assert lbl._extra_tip  # field tip registered for the hover text
    p.set_tips_enabled(False)
    assert lbl._extra_tip == ""
    p.close()


@pytest.mark.parametrize("width", [240, 300, 380])
def test_value_column_is_adjacent_to_label_and_left_aligned(width):
    p = _panel(width)
    rows = _rows(p)
    assert len(rows) > 15
    for lab, val in rows:
        lab_right = lab.mapTo(p._inner, lab.rect().topRight()).x()
        val_left = val.mapTo(p._inner, val.rect().topLeft()).x()
        assert val_left - lab_right <= 24, (lab.text(), val.text(), val_left - lab_right)
        assert val.alignment() & Qt.AlignLeft
        assert not (val.alignment() & Qt.AlignRight)
    p.close()


@pytest.mark.parametrize("width", [240, 300])
def test_no_horizontal_scrollbar_needed(width):
    p = _panel(width)
    assert p._scroll.horizontalScrollBar().maximum() == 0
    # long values wrap rather than stretch the panel
    long_vals = [v for _l, v in _rows(p) if "drives node colour" in v.text()]
    assert long_vals and long_vals[0].wordWrap()
    p.close()


def test_default_dock_widths_are_a_modest_fraction_of_the_window():
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w.resize(1390, 900)
    w.show()
    for _ in range(4):
        QApplication.processEvents()
    total = w.width()
    # 1.1.1: both docks default to ~19.5% of the window (300-420 px), so the tree stays dominant (was 17% / 15%, 230-290 px)
    assert w._detail_dock.width() <= 0.25 * total, w._detail_dock.width()
    assert w._sample_dock.width() <= 0.25 * total, w._sample_dock.width()
    assert w._detail_dock.width() >= 200          # sane minimum kept
    assert w._detail_dock.minimumSizeHint().width() <= 0.20 * total   # no tab page forces the right dock wide
    w.close()


def test_default_widths_clamped():
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    lo_l, lo_r = w.default_dock_widths(600)
    hi_l, hi_r = w.default_dock_widths(5000)
    assert (lo_l, lo_r) == (w.LEFT_DOCK_MIN, w.RIGHT_DOCK_MIN)
    assert (hi_l, hi_r) == (w.LEFT_DOCK_MAX, w.RIGHT_DOCK_MAX)
    w.close()


def test_layout_version_applies_once_and_respects_saved_state(monkeypatch):
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    calls = []
    monkeypatch.setattr(w, "apply_default_dock_widths", lambda: calls.append(1))
    # first run / older layout version: defaults applied and the version recorded
    w._settings.remove(w.DOCK_LAYOUT_KEY)
    w._settings.setValue("mainWindow/state", w.saveState(3))
    w._restore_geometry()
    assert calls and int(w._settings.value(w.DOCK_LAYOUT_KEY)) == w.DOCK_LAYOUT_VERSION
    # later launches with a saved state at the current version: the user's own sizes win
    calls.clear()
    w._restore_geometry()
    assert not calls
    w.close()


def test_software_tab_buttons_do_not_force_width():
    from fillet.gui.main_window import SoftwareVersionsPanel
    p = SoftwareVersionsPanel()
    assert p.minimumSizeHint().width() < 230
    p.close()
