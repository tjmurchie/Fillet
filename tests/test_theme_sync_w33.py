"""W33: default theme, whole-GUI theme sync (style sheets, matplotlib figures, rich text) and the spider hover label
that disappeared on a light page."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtCore import QSettings, QPointF  # noqa: E402
from qtpy.QtGui import QImage, QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    return QApplication.instance() or QApplication([])


_WIDGETS: list = []     # parentless widgets made by a test: destroyed explicitly (left to the GC they crashed a
                        # later test's main-window teardown in the same process)


@pytest.fixture(autouse=True)
def _restore_navy():
    yield
    while _WIDGETS:
        w = _WIDGETS.pop()
        try:
            w.hide()
            w.deleteLater()
        except Exception:
            pass
    QApplication.sendPostedEvents(None, 0)
    QApplication.processEvents()
    from fillet.gui.main_window import apply_theme
    from fillet.gui.spider_widget import apply_spider_palette
    from fillet.gui import main_window as mw
    apply_theme("Dark Navy")
    apply_spider_palette(mw.C_PANEL.name(), mw.C_BORDER.name(), mw.C_TEXT.name(), mw.C_DIM.name())


def _activate(theme: str):
    from fillet.gui import main_window as mw
    from fillet.gui.spider_widget import apply_spider_palette
    mw.apply_theme(theme)
    apply_spider_palette(mw.C_PANEL.name(), mw.C_BORDER.name(), mw.C_TEXT.name(), mw.C_DIM.name())
    return mw


# ── default theme ──────────────────────────────────────────────────────────────

def test_default_theme_is_solarized_dark_and_registered():
    from fillet.gui.main_window import DEFAULT_THEME, THEMES
    assert DEFAULT_THEME == "Solarized Dark"
    assert DEFAULT_THEME in THEMES


def test_fresh_profile_gets_solarized_dark_and_saved_choice_wins(tmp_path):
    from fillet.gui import main_window as mw
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(tmp_path))
    s = QSettings("TackleBox", "FilletW33Test")
    s.clear()
    assert s.value("display/theme", mw.DEFAULT_THEME) == "Solarized Dark"
    mw.apply_theme(s.value("display/theme", mw.DEFAULT_THEME))
    assert mw.C_BG.name() == "#002b36"
    s.setValue("display/theme", "Light Classic")
    mw.apply_theme(s.value("display/theme", mw.DEFAULT_THEME))
    assert mw.C_BG.name() == "#ffffff"
    s.clear()


def test_unknown_theme_name_falls_back_to_default_not_navy():
    from fillet.gui import main_window as mw
    mw.apply_theme("No Such Theme")
    assert mw.C_BG.name() == mw.THEMES[mw.DEFAULT_THEME]["C_BG"].lower()


# ── stylesheet / colour remapping ──────────────────────────────────────────────

def test_remap_is_identity_under_dark_navy():
    _activate("Dark Navy")
    from fillet.gui.theme_sync import remap_stylesheet
    ss = "QFrame { background: #131a28; color: #e6edf3; border: 1px solid #2c3a4a; } QLabel { color: #7890a0; }"
    assert remap_stylesheet(ss) == ss


@pytest.mark.parametrize("theme", ["Light Classic", "Solarized Light", "Solarized Dark", "Dracula", "Dark Graphite"])
def test_remap_roles_follow_the_active_theme(theme):
    mw = _activate(theme)
    from fillet.gui.theme_sync import remap_stylesheet
    out = remap_stylesheet("QFrame { background: #131a28; color: #e6edf3; border: 1px solid #2c3a4a; }")
    assert mw.C_PANEL.name() in out and mw.C_TEXT.name() in out and mw.C_BORDER.name() in out
    assert "#131a28" not in out


def test_accent_chip_groups_are_left_alone_so_text_stays_paired_with_its_background():
    _activate("Light Classic")
    from fillet.gui.theme_sync import remap_stylesheet
    chip = "QPushButton { background:#1d3550; color:#e6edf3; border:1px solid #3d6a95; }"
    assert remap_stylesheet(chip) == chip
    chip2 = "QPushButton { background: rgba(30,45,65,200); color: #dde8f0; }"
    assert remap_stylesheet(chip2) == chip2


def test_chromatic_text_is_made_legible_on_a_light_page_but_kept_on_dark():
    from fillet.export_theme import contrast
    import matplotlib.colors as mc
    from fillet.gui.theme_sync import remap_stylesheet
    mw = _activate("Light Classic")
    out = remap_stylesheet("QLabel { color: #c8a010; }")
    col = out.split("#")[1][:6]
    assert contrast(mc.to_rgb("#" + col), mc.to_rgb(mw.C_PANEL.name())) >= 3.4
    _activate("Solarized Dark")
    assert remap_stylesheet("QLabel { color: #c8a010; }") == "QLabel { color: #c8a010; }"


def test_html_rich_text_is_remapped_too():
    mw = _activate("Light Classic")
    from fillet.gui.theme_sync import remap_stylesheet
    out = remap_stylesheet('<div style="margin:4px; color:#e6edf3;">x</div>')
    assert "#e6edf3" not in out and mw.C_TEXT.name() in out


def test_sync_widget_remembers_the_original_so_switching_back_is_exact():
    from qtpy.QtWidgets import QLabel
    from fillet.gui.theme_sync import sync_widget
    lab = QLabel("x")
    lab.setStyleSheet("background:#131a28; color:#e6edf3;")
    _activate("Light Classic")
    sync_widget(lab)
    assert "#131a28" not in lab.styleSheet()
    _activate("Dark Navy")
    sync_widget(lab)
    assert lab.styleSheet() == "background:#131a28; color:#e6edf3;"


# ── matplotlib figures ─────────────────────────────────────────────────────────

def test_figure_follows_theme_and_restores_original_colours():
    import matplotlib
    matplotlib.use("Agg", force=False)
    from matplotlib.figure import Figure
    from fillet.gui.theme_sync import recolour_figure
    fig = Figure()
    fig.set_facecolor("#0d1220")
    ax = fig.add_subplot(111)
    ax.set_facecolor("#131a28")
    ax.plot([0, 1], [0, 1], color="#e03838")
    ax.tick_params(colors="#e8f0fa")
    ax.set_title("t", color="#7890a0")
    mw = _activate("Light Classic")
    recolour_figure(fig)
    assert fig.get_facecolor()[:3] == pytest.approx(QColor(mw.C_BG).getRgbF()[:3], abs=0.01)
    assert ax.get_facecolor()[:3] == pytest.approx(QColor(mw.C_PANEL).getRgbF()[:3], abs=0.01)
    import matplotlib.colors as mc
    assert mc.to_hex(ax.lines[0].get_color()) == "#e03838"          # data colours are never touched
    _activate("Dark Navy")
    recolour_figure(fig)
    assert matplotlib.colors.to_hex(fig.get_facecolor()) == "#0d1220"
    assert matplotlib.colors.to_hex(ax.get_facecolor()) == "#131a28"


def test_colours_the_code_sets_later_are_not_overwritten_by_the_remembered_original():
    from matplotlib.figure import Figure
    import matplotlib.colors as mc
    from fillet.gui.theme_sync import recolour_figure
    fig = Figure()
    ax = fig.add_subplot(111)
    ax.set_facecolor("#131a28")
    _activate("Light Classic")
    recolour_figure(fig)
    ax.set_facecolor("#ff00ff")          # the panel deliberately recolours the axes afterwards
    recolour_figure(fig)
    assert mc.to_hex(ax.get_facecolor()) == "#ff00ff"


# ── spider: palette, hover label legible on every theme ────────────────────────

def _spider_with_data():
    from fillet.gui.spider_widget import SpiderGraphWidget
    w = SpiderGraphWidget()
    w.resize(560, 420)
    metrics = dict(taxid="12", name="n", rank="species", direct_hard_reads=6000, cumulative_hard_reads=6000,
                   mean_posterior=0.97, evidence_reads=6000, best_reference_breadth=0.07, coverage_gini=0.9,
                   coverage_terms_available=True, windows_ratio=0.95, terminus_ct_5p=0.19, terminus_ga_3p=0.18,
                   terminus_ct_n=9000, terminus_ga_n=9000, interior_ct_rate=0.01, interior_ga_rate=0.01,
                   mean_pident=98.0, mean_qcov=1.0, mean_entropy=1.0, mean_hit_uniqueness=0.8,
                   blank_rate_ratio=0.05, mean_aligned_len=47, authenticity_tier=2)
    w.set_node(metrics, "n")
    _WIDGETS.append(w)
    return w


def _label_box(w, name):
    import math
    from qtpy.QtGui import QFontMetrics
    from fillet.gui import spider_widget as sw
    W, H = float(w.width()), float(w.height())
    cx, cy, R = w._geometry(W, H)
    i = sw._SPOKE_NAMES.index(name)
    f = sw._qf(sw._chart_pt(R), True)
    tw = QFontMetrics(f).horizontalAdvance(name)
    lx, ly = sw._spoke_xy(cx, cy, R + sw._LPAD, i)
    lx += math.cos(sw._spoke_angle(i)) * tw / 2
    return lx - tw / 2 - 3, ly - 9, tw + 6, 18


@pytest.mark.parametrize("theme", ["Dark Navy", "Dark Graphite", "Solarized Dark", "Dracula", "Light Classic",
                                   "Solarized Light"])
def test_hovered_spoke_label_stays_legible_on_every_theme(theme):
    from fillet.export_theme import contrast
    import matplotlib.colors as mc
    mw = _activate(theme)
    w = _spider_with_data()
    w._set_hover("Coverage")
    img = w.grab().toImage().convertToFormat(QImage.Format_RGB32)
    x, y, bw, bh = _label_box(w, "Coverage")
    bg = mc.to_rgb(mw.C_PANEL.name())
    best = 0.0
    for px in range(max(0, int(x)), min(img.width(), int(x + bw))):
        for py in range(max(0, int(y)), min(img.height(), int(y + bh))):
            c = QColor(img.pixel(px, py))
            best = max(best, contrast((c.redF(), c.greenF(), c.blueF()), bg))
    assert best >= 4.5, f"hovered label not legible on {theme} (best contrast {best:.2f})"


@pytest.mark.parametrize("theme", ["Dark Navy", "Solarized Dark", "Light Classic", "Solarized Light", "Dracula"])
def test_spider_background_and_hover_ink_follow_the_theme(theme):
    from fillet.gui import spider_widget as sw
    from fillet.export_theme import contrast
    import matplotlib.colors as mc
    mw = _activate(theme)
    assert sw._C_BG.name() == mw.C_PANEL.name()
    ink = sw._HOVER_OUTLINE
    assert contrast((ink.redF(), ink.greenF(), ink.blueF()), mc.to_rgb(mw.C_PANEL.name())) >= 7.0
    img = _spider_with_data().grab().toImage()
    assert QColor(img.pixel(3, 200)).name() == mw.C_PANEL.name()       # the page, not a stale white


def test_empty_spider_draws_no_red_wedges():
    from fillet.gui.spider_widget import SpiderGraphWidget
    _activate("Light Classic")
    w = SpiderGraphWidget()
    _WIDGETS.append(w)
    w.resize(560, 420)
    img = w.grab().toImage()
    cx, cy = img.width() // 2, (img.height() + 44) // 2
    c = QColor(img.pixel(cx + 40, cy - 20))
    assert abs(c.red() - c.green()) < 40, "empty state must not fill red 0.0 wedges"
