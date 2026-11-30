"""W67: Authentication tab layout (three columns, two plot choosers), x-metric selector, single tooltip owner, dot size,
empty-state / log-axis fixes and the coverage descriptors behind the data audit."""
from __future__ import annotations

import math
import os
import random
import warnings

import pytest

os.environ.setdefault("MPLBACKEND", "Agg")
pytest.importorskip("qtpy")
np = pytest.importorskip("numpy")

from fillet import auth_plots as ap  # noqa: E402

_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    if _APP is None:
        _APP = QApplication.instance() or QApplication([])
    return _APP


@pytest.fixture(autouse=True)
def isolated_settings(tmp_path):
    """Never touch the user's real Fillet settings."""
    _app()
    from qtpy.QtCore import QSettings
    for fmt in (QSettings.NativeFormat, QSettings.IniFormat):
        QSettings.setPath(fmt, QSettings.UserScope, str(tmp_path))
    QSettings("TackleBox", "Fillet").clear()
    yield
    QSettings("TackleBox", "Fillet").clear()


@pytest.fixture
def gui_theme():
    _app()
    from fillet.gui import main_window as mw
    yield mw.apply_theme
    mw.apply_theme("Dark Navy")


def synth_points(n=80, seed=3):
    rng = random.Random(seed)
    out = []
    nan = float("nan")
    for i in range(n):
        reads = int(10 ** rng.uniform(1, 4))
        out.append(ap.AuthPoint(
            taxid=str(2000 + i), name=f"Taxon {i}", rank="species", kingdom=rng.choice(["Bacteria", "Animals"]),
            reads=reads, direct_reads=reads, breadth=rng.random() * 0.3, damage=abs(rng.gauss(0.06, 0.04)),
            posterior=0.5 + rng.random() * 0.5, c=rng.random(), a=rng.random(), tier=rng.choice([1, 2, 3, 6]),
            spokes=tuple(rng.random() for _ in range(7)), cov_bins=rng.random(), cov_ratio=rng.random() * 1.2,
            depth=10 ** rng.uniform(-3, 0.5), exp_breadth=rng.random() * 0.2))
    return out


def _node(name="Serinicoccus marinus", taxid="1123251"):
    sm = {"hard_reads": 5470, "direct_hard_reads": 5470, "evidence_reads": 5470, "mean_posterior": 0.9998,
          "best_reference_breadth": 0.0765, "terminus_ct_5p": 0.094, "mean_damage_score": 0.085,
          "authenticity_tier": 2, "effective_ref_length": 3420275, "median_frag_len": 51.0,
          "windows_ratio": 0.976, "coverage_terms_available": True, "mean_windows_per_ref": 5129.0,
          "coverage_gini": 0.929, "stack_concentration": 0.0005, "unique_references": 1}
    return {"taxid": taxid, "name": name, "rank": "species", "metrics": dict(sm, by_sample={"S1": sm})}


def _panel(width=1500, height=520, mode=None):
    """The panel inside a host widget, like the real GUI (a child of a tab, not a top-level window)."""
    from qtpy.QtWidgets import QVBoxLayout, QWidget
    from fillet.gui.auth_panel import AuthenticationPanel
    host = QWidget()
    lay = QVBoxLayout(host)
    lay.setContentsMargins(0, 0, 0, 0)
    p = AuthenticationPanel()
    lay.addWidget(p)
    host.resize(width, height)
    p.set_profile_points(synth_points())
    host.show()
    p.load_node(_node())
    _app().processEvents()
    p._host = host
    return p


def _close(p):
    p._host.close()


# ── layout: three columns, no splitter between halves, divider handles ───────

def test_three_columns_in_one_row_and_no_profile_strip(gui_theme):
    p = _panel()
    try:
        assert p._main_split.count() == 2                  # text column | plots
        assert len(p.slots) == 2 and p._slots_split.count() == 2
        assert not hasattr(p, "_vsplit")                   # no top/bottom split any more
        assert p._strip is None                            # the gallery is opt-in ("More plots...")
        # one row: left column, then the two plots, left to right
        xs = [p._main_split.widget(0).mapTo(p, p._main_split.widget(0).rect().topLeft()).x(),
              p.slots[0].mapTo(p, p.slots[0].rect().topLeft()).x(), p.slots[1].mapTo(p, p.slots[1].rect().topLeft()).x()]
        assert xs == sorted(xs) and len(set(xs)) == 3
        ys = {p.slots[0].mapTo(p, p.slots[0].rect().topLeft()).y(), p.slots[1].mapTo(p, p.slots[1].rect().topLeft()).y()}
        assert len(ys) == 1
    finally:
        _close(p)


def test_dividers_are_visible_draggable_and_remembered(gui_theme):
    from fillet.gui.auth_panel import _GripHandle
    p = _panel()
    try:
        for sp in (p._main_split, p._slots_split):
            assert sp.handleWidth() >= 6
            assert isinstance(sp.handle(1), _GripHandle)
        p._main_split.setSizes([500, 900])
        p._slots_split.setSizes([300, 600])
        p._main_split.splitterMoved.emit(500, 1)
        p._slots_split.splitterMoved.emit(300, 1)
        q = _panel()
        try:
            q._apply_saved_split()
            q._restore_slots_split()
            _app().processEvents()
            sz = q._slots_split.sizes()
            assert sz[1] > sz[0]                              # the 1:2 split of the first panel came back
        finally:
            _close(q)
        # the grip paints dots without error
        img = p._main_split.handle(1).grab().toImage()
        assert img.width() >= 6
    finally:
        _close(p)


# ── header: order, wrapping, compacting ──────────────────────────────────────

def test_header_controls_order_and_single_row_when_wide(gui_theme):
    p = _panel(width=1900)
    try:
        lay = p._ctl.layout()
        order = [lay.itemAt(i).widget() for i in range(lay.count())]
        pos = {w: i for i, w in enumerate(order)}
        assert pos[p._color_combo] < pos[p._left_combo] < pos[p._right_combo] < pos[p._mode_combo]
        assert pos[p._mode_combo] < pos[p._btn_more] < pos[p._btn_export]
        assert pos[p._btn_dot_minus] < pos[p._btn_dot_plus] < pos[p._btn_export]
        st = p.header_layout_state()
        assert st["single_row"] and st["size_buttons"]
        # the species + tier text is to the LEFT of the controls, on the same row
        tb, ct = p._title_box.geometry(), p._ctl.geometry()
        assert tb.right() <= ct.left() + 2 and abs(tb.top() - ct.top()) < 12
        # no separate 'Colour:' row any more: the view row is hidden for a single node
        assert p._view_row.isHidden()
        assert p._color_combo.parent() is p._ctl
    finally:
        _close(p)


def test_header_compacts_and_wraps_when_narrow(gui_theme):
    p = _panel(width=1900)
    try:
        wide = p.header_layout_state()
        p._host.resize(1000, 520)
        _app().processEvents()
        mid = p.header_layout_state()
        assert not (mid["single_row"] and mid["labels"] == 2 and mid["size_buttons"])      # something gave way
        p._host.resize(640, 520)
        _app().processEvents()
        narrow = p.header_layout_state()
        assert not narrow["single_row"] and not narrow["size_buttons"]
        assert p._btn_size_menu.isVisibleTo(p) and not p._size_btns[0].isVisibleTo(p)
        # every control stays reachable and inside the panel width in the wrapped layout
        assert p._ctl.geometry().right() <= p.width() + 2
        p._host.resize(1900, 520)
        _app().processEvents()
        assert p.header_layout_state() == wide
    finally:
        _close(p)


# ── left / right plot choosers ───────────────────────────────────────────────

def test_plot_choosers_list_every_plot_grouped_and_default(gui_theme):
    p = _panel()
    try:
        for combo in (p._left_combo, p._right_combo):
            keys = [combo.itemData(i) for i in range(combo.count()) if combo.itemData(i)]
            assert keys == [c.key for g in ap.CARD_GROUPS for c in ap.CARDS if c.group == g]
            headers = [combo.itemText(i) for i in range(combo.count()) if not combo.itemData(i)]
            assert [h.strip("— ") for h in headers] == list(ap.CARD_GROUPS)
        assert p.main_plot_keys() == ("posterior_reads", "damage_breadth")
        assert [c.spec.key for c in p.slots] == ["posterior_reads", "damage_breadth"]
        needed = {"posterior_reads", "damage_breadth", "c_vs_a", "damage_coverage", "posterior_robustness",
                  "reads_identity", "blank_damage", "heatstrip", "radars", "profile_damage_breadth",
                  "profile_posterior_reads", "profile_c_a"}
        assert needed <= set(ap.CARD_BY_KEY)
    finally:
        _close(p)


def test_choosing_plots_changes_slots_is_remembered_and_renders_every_card(gui_theme):
    from fillet.gui.auth_panel import AuthenticationPanel
    p = _panel()
    try:
        for key in ap.CARD_BY_KEY:
            p.set_main_plots(key, "c_vs_a" if key != "c_vs_a" else "heatstrip")
            assert p.slots[0].spec.key == key
            assert p.slots[0].info is not None
            assert ap.find_overlaps(p.slots[0].figure) == [], key
        p.set_main_plots("radars", "profile_damage_breadth")
        from qtpy.QtCore import QSettings
        import json
        saved = json.loads(str(QSettings("TackleBox", "Fillet").value("auth/view_cfg")))
        assert saved["left_plot"] == "radars" and saved["right_plot"] == "profile_damage_breadth"
        q = AuthenticationPanel()
        try:
            assert q.main_plot_keys() == ("radars", "profile_damage_breadth")
            assert q._left_combo.currentData() == "radars"
        finally:
            q.deleteLater()
        # the same plot may be shown on both sides; whole-profile plots ignore the single-node selection
        p.set_main_plots("c_vs_a", "c_vs_a")
        assert [c.spec.key for c in p.slots] == ["c_vs_a", "c_vs_a"]
    finally:
        _close(p)


def test_export_both_writes_two_files(gui_theme, tmp_path):
    p = _panel()
    try:
        out = p.export_both(str(tmp_path / "pair.png"), "png")
        assert [os.path.basename(o) for o in out] == ["pair_left.png", "pair_right.png"]
        assert all(os.path.getsize(o) > 1000 for o in out)
        pdf = p.slots[1].export_to(str(tmp_path / "one.pdf"))
        assert os.path.getsize(pdf) > 1000
    finally:
        _close(p)


# ── x-metric selector and the honest captions ────────────────────────────────

def test_x_metric_options_default_and_effect(gui_theme):
    p = _panel()
    try:
        assert [p._x_combo.itemData(i) for i in range(p._x_combo.count())] == [
            "coverage_spoke", "breadth", "bin_evenness", "breadth_ratio", "depth"]
        assert p._x_combo.currentData() == "coverage_spoke" == ap.ViewConfig().x_metric
        assert not p._x_combo.isHidden()                       # a damage plot is on screen
        ax = p.slots[1].figure.axes[0]
        assert "Coverage spoke" in ax.get_xlabel()
        text = " ".join(t.get_text() for t in ax.texts)
        assert "poor coverage" not in text and "weak coverage" in text
        for key, word in (("breadth", "breadth"), ("breadth_ratio", "expected"), ("depth", "depth")):
            p._x_combo.setCurrentIndex(p._x_combo.findData(key))
            ax = p.slots[1].figure.axes[0]
            assert word in ax.get_xlabel().lower(), key
        p.set_main_plots("posterior_reads", "c_vs_a")
        assert p._x_combo.isHidden()                           # no damage plot: no x selector
    finally:
        _close(p)


def test_footnote_names_the_metric_under_the_plot(gui_theme):
    style = ap.export_style("light")
    for key, x in ap.XMETRICS.items():
        fig = ap.new_figure(6, 4, style)
        ap.render_scatter(fig, synth_points(), "damage_breadth", ap.ViewConfig(x_metric=key), style)
        titles = [" ".join(lg.get_title().get_text().split()) for lg in fig.legends]       # a long note wraps
        assert x.foot in titles, key
        assert ap.find_overlaps(fig) == [], key
        assert len(x.foot) < 130


def test_x_metric_fallback_to_breadth_when_unavailable():
    style = ap.export_style("light")
    nan = float("nan")
    pts = [ap.AuthPoint(taxid=str(i), name=f"t{i}", rank="species", kingdom="x", reads=100, direct_reads=100,
                        breadth=0.1 * (i + 1), damage=0.05, posterior=0.9, c=0.5, a=0.5, tier=2,
                        spokes=(nan,) * 7) for i in range(3)]
    fig = ap.new_figure(6, 4, style)
    info = ap.render_scatter(fig, pts, "damage_breadth", ap.ViewConfig(x_metric="coverage_spoke"), style)
    assert info.n_plotted == 3 and "breadth" in fig.axes[0].get_xlabel().lower()
    assert any("not available" in lg.get_title().get_text() for lg in fig.legends)


def test_zone_colours_follow_the_chosen_metric():
    spoke = ap.XMETRICS["coverage_spoke"]
    p = ap.AuthPoint(taxid="1", name="a", rank="species", kingdom="x", reads=10, direct_reads=10, breadth=0.01,
                     damage=0.15, posterior=0.9, c=0.9, a=0.9, tier=1, spokes=(0.9, 0.8, 0.9, 1.0, float("nan"), 1.0, 0.8))
    assert ap.damage_zone_fn(ap.XMETRICS["breadth"])(p) == "#e0c040"        # damaged, low breadth
    assert ap.damage_zone_fn(spoke)(p) == "#50b840"                         # damaged, good coverage evidence
    assert ap.damage_zone_fn(ap.XMETRICS["depth"])(p) == ap.COL_NA          # no depth value for this point: grey
    # captions never claim 'poor coverage' for the spoke, and name low breadth for breadth
    assert "poor coverage" not in (spoke.lo_word + spoke.hi_word)
    assert ap.XMETRICS["breadth"].lo_word == "low breadth"


def test_coverage_descriptors_match_the_random_placement_expectation():
    m = {"evidence_reads": 5470, "median_frag_len": 51.0, "effective_ref_length": 3420275.0,
         "best_reference_breadth": 0.0765, "windows_ratio": 0.9756, "coverage_terms_available": True}
    d = ap.coverage_descriptors(m, 0.0765)
    lam = 5470 * 51 / 3420275
    assert d["depth"] == pytest.approx(lam)
    assert d["expected"] == pytest.approx(1 - math.exp(-lam)) and 0.078 < d["expected"] < 0.079
    assert d["ratio"] == pytest.approx(0.9756)                              # the classifier's own ratio wins
    m2 = dict(m, windows_ratio=0, coverage_terms_available=False)
    d2 = ap.coverage_descriptors(m2, 0.0765)
    assert d2["ratio"] == pytest.approx(0.0765 / d["expected"]) and 0.97 < d2["ratio"] < 0.99
    assert math.isnan(d2["bins"])                                           # no coarse terms in this file
    m3 = dict(m, coarse_terms_available=True, coarse_expected_200=1.0, coarse_breadth_200=0.97)
    assert ap.coverage_descriptors(m3, 0.0765)["bins"] == pytest.approx(0.97)
    assert all(math.isnan(v) for v in ap.coverage_descriptors({}, float("nan")).values())


# ── tooltip ownership ────────────────────────────────────────────────────────

def _qpos_of_dot(card, i=0):
    from qtpy.QtCore import QPoint
    layer = card.info.hover[0]
    dx, dy = layer.ax.transData.transform(layer.xy[i])
    dpr = getattr(card.canvas, "device_pixel_ratio", 1.0) or 1.0
    return QPoint(int(round(dx / dpr)), int(round((card.figure.bbox.height - dy) / dpr)))


def test_single_tooltip_owner_dot_vs_help(gui_theme, monkeypatch):
    from qtpy.QtCore import QEvent, QPoint
    from qtpy.QtGui import QHelpEvent
    from qtpy.QtWidgets import QToolTip
    from fillet.gui import auth_plot_cards as cards
    p = _panel()
    try:
        p.set_view_mode("top_reads")
        _app().processEvents()
        for card in p.slots:
            assert card.canvas.toolTip() == ""                  # no widget-level tooltip to overwrite the dot tip
            assert isinstance(card.tip_owner, cards.CanvasTipOwner)
            pos = _qpos_of_dot(card, 2)
            kind, text = card.tip_owner.tip_at(pos)
            assert kind == "dot" and "tier" in text and card.info.hover[0].taxids[2] != ""
            kind, text = card.tip_owner.tip_at(QPoint(2, 2))     # an empty corner: plot-level help
            assert kind == "help" and card.spec.title in text
        shown = []
        monkeypatch.setattr(QToolTip, "showText", staticmethod(lambda pt, t, w=None, *a: shown.append(t)))
        card = p.slots[1]
        pos = _qpos_of_dot(card, 1)
        ev = QHelpEvent(QEvent.ToolTip, pos, card.canvas.mapToGlobal(pos))
        assert cards.CanvasTipOwner.eventFilter(card.tip_owner, card.canvas, ev) is True     # consumed
        assert shown and "tier" in shown[-1]
        ev2 = QHelpEvent(QEvent.ToolTip, QPoint(2, 2), card.canvas.mapToGlobal(QPoint(2, 2)))
        assert card.tip_owner.eventFilter(card.canvas, ev2) is True
        assert shown[-1] == cards.plot_help_text(card.spec, card.cfg)
        # a real mouse-move over a dot shows the dot tip immediately (synthetic matplotlib event)
        layer = card.info.hover[0]
        px, py = layer.ax.transData.transform(layer.xy[0])

        class _E:
            inaxes, x, y, button = layer.ax, px, py, 1
        card._on_motion(_E())
        assert shown[-1] == layer.tips[0] + "\n(click to select this taxon)"
    finally:
        _close(p)


def test_every_gallery_card_has_a_single_tip_owner(gui_theme):
    p = _panel()
    try:
        p._open_gallery()
        for c in p._strip.cards:
            assert c.canvas.toolTip() == "" and c.tip_owner is not None
            assert c.tip_owner.help_fn()
    finally:
        _close(p)


# ── dot size ─────────────────────────────────────────────────────────────────

def test_dot_sizes_function_modes_and_range():
    pts = synth_points(20)
    base = ap.dot_sizes(pts, ap.ViewConfig())
    assert np.allclose(base, ap._sizes(pts))                              # default 8 = the long-standing look
    big = ap.dot_sizes(pts, ap.ViewConfig(dot_size=16))
    assert np.allclose(big, base * 4)
    fixed = ap.dot_sizes(pts, ap.ViewConfig(dot_size=10, dot_mode="fixed"))
    assert np.allclose(fixed, 100.0)
    assert np.allclose(ap.dot_sizes(pts, ap.ViewConfig(dot_size=1, dot_mode="fixed")), 4.0)       # clamped to 2 pt
    assert np.allclose(ap.dot_sizes(pts, ap.ViewConfig(dot_size=99, dot_mode="fixed")), 1600.0)   # clamped to 40 pt


def test_global_dot_control_applies_to_both_plots_and_is_remembered(gui_theme):
    from qtpy.QtCore import QSettings
    from fillet.gui.auth_panel import AuthenticationPanel
    p = _panel()
    try:
        p._btn_dot_mode.setChecked(True)
        assert p.view_config().dot_mode == "fixed"
        for _ in range(4):
            p._btn_dot_plus.click()
        assert p.view_config().dot_size == 12
        for card in p.slots:
            sizes = card.figure.axes[0].collections[0].get_sizes()
            assert np.allclose(sizes, 144.0), (card.spec.key, sizes)
            assert card.cfg.dot_size == 12
        for _ in range(60):
            p._btn_dot_minus.click()
        assert p.view_config().dot_size == 2
        for _ in range(60):
            p._btn_dot_plus.click()
        assert p.view_config().dot_size == 40
        assert int(QSettings("TackleBox", "Fillet").value("auth/dot_size")) == 40
        q = AuthenticationPanel()
        try:
            assert q.view_config().dot_size == 40 and q.view_config().dot_mode == "fixed" and q._btn_dot_mode.isChecked()
        finally:
            q.deleteLater()
    finally:
        _close(p)


def test_per_plot_dot_size_menu_and_export_uses_it(gui_theme, tmp_path):
    p = _panel()
    try:
        card = p.slots[1]
        assert "dots" in card.spec.uses
        sub = {a.text(): a for a in card._btn_set.menu().actions() if a.menu()}
        assert "Dot size (pt)" in sub and "Size by" in sub and "X axis (coverage measure)" in sub
        acts = {a.text(): a for a in sub["Dot size (pt)"].menu().actions()}
        assert set(map(str, (2, 40))) <= set(acts)
        acts["20"].trigger()
        assert card.cfg.dot_size == 20
        assert np.allclose(card.figure.axes[0].collections[0].get_sizes(), _expected_reads_size(card, 20))
        # the other plot is unchanged until the global control is used
        assert p.slots[0].cfg.dot_size == 8
        svg = card.export_to(str(tmp_path / "dots.svg"))
        assert os.path.getsize(svg) > 1000
    finally:
        _close(p)


def _expected_reads_size(card, d):
    pts = card._plot_points()
    return ap.dot_sizes(pts, ap.ViewConfig(dot_size=d), "reads")


# ── W66 visual defects ───────────────────────────────────────────────────────

def test_node_without_per_sample_data_still_plots_one_point(gui_theme):
    p = _panel()
    try:
        nd = _node("No samples sp.", "777")
        nd["metrics"] = {k: v for k, v in nd["metrics"].items() if k != "by_sample"}
        p.load_node(nd)
        _app().processEvents()
        assert all(c.info.n_plotted == 1 for c in p.slots[:2])
        for c in p.slots:
            texts = " ".join(t.get_text() for t in c.figure.findobj(__import__("matplotlib.text", fromlist=["Text"]).Text))
            assert "No per-sample data" not in texts
        assert p._plot_scroll.isVisible()
    finally:
        _close(p)


def test_no_log_axis_warning_and_no_clipped_text(gui_theme):
    style = ap.export_style("light")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for key in ("posterior_reads", "damage_breadth"):
            for x in ap.X_METRIC_KEYS:
                fig = ap.new_figure(6, 4, style)
                ap.render_scatter(fig, synth_points(), key, ap.ViewConfig(x_metric=x), style)
                assert ap.find_overlaps(fig) == [], (key, x)
        for card in ap.CARDS:
            fig = ap.new_figure(5, 3, style)
            card.render(fig, ap.filter_for_cards(synth_points(), ap.ViewConfig(rank="all")), ap.ViewConfig(rank="all"), style)
            assert ap.find_overlaps(fig) == [], card.key
        # one point and many points on the log reads axis
        fig = ap.new_figure(6, 4, style)
        ap.render_scatter(fig, synth_points(1), "posterior_reads", ap.ViewConfig(), style)


@pytest.mark.parametrize("theme", ("Solarized Dark", "Light Classic"))
@pytest.mark.parametrize("width", (1900, 1280))
def test_panel_plots_have_no_overlap_at_both_widths_and_themes(gui_theme, theme, width):
    gui_theme(theme)
    p = _panel(width=width)
    try:
        p.refresh_theme()
        for pair in (("posterior_reads", "damage_breadth"), ("c_vs_a", "heatstrip"), ("radars", "profile_damage_breadth")):
            p.set_main_plots(*pair)
            _app().processEvents()
            for c in p.slots:
                assert ap.find_overlaps(c.figure) == [], (theme, width, c.spec.key)
        # the slots keep a sensible size: neither is squashed to a sliver
        for c in p.slots:
            assert c.width() > 250 and c.height() > 200
    finally:
        _close(p)


def test_gallery_cards_follow_the_viewport_height(gui_theme):
    p = _panel()
    try:
        p._open_gallery()
        _app().processEvents()
        strip = p._strip
        strip.parent().resize(1200, 260)
        _app().processEvents()
        strip._fit_card_height()
        hs = {c.height() for c in strip.cards}
        assert len(hs) == 1 and hs.pop() <= strip.viewport().height()
        assert not strip.verticalScrollBar().isVisible()
    finally:
        _close(p)
