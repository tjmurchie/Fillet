"""W55 GUI fixes: themed alternating rows, QSettings isolation, coverage gutter, one posterior scheme,
resizable auth detail columns."""
from __future__ import annotations

import os
import re
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("qtpy")

GUI_DIR = Path(__file__).resolve().parents[1] / "src" / "fillet" / "gui"


_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    if _APP is None:
        _APP = QApplication.instance() or QApplication([])   # keep a reference: a dropped QApplication segfaults
    return _APP


def _lum(c) -> float:
    def ch(v):
        v /= 255.0
        return v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4
    return 0.2126 * ch(c.red()) + 0.7152 * ch(c.green()) + 0.0722 * ch(c.blue())


def _contrast(a, b) -> float:
    la, lb = _lum(a), _lum(b)
    hi, lo = max(la, lb), min(la, lb)
    return (hi + 0.05) / (lo + 0.05)


# ── 1. QSettings isolation ───────────────────────────────────────────────────────────

def test_qsettings_never_touches_the_real_user_conf(tmp_path):
    """Tests (and offscreen renders) must write QSettings into a private dir, never ~/.config/TackleBox."""
    from qtpy.QtCore import QSettings
    _app()
    s = QSettings("TackleBox", "Fillet")
    s.setValue("w55/probe", "x")
    s.sync()
    real = Path.home() / ".config" / "TackleBox" / "Fillet.conf"
    here = Path(s.fileName()).resolve()
    assert here != real.resolve(), "QSettings points at the real user config file"
    assert real.resolve().parent not in here.parents, f"QSettings under the real config dir: {here}"
    if real.exists():
        assert "w55/probe" not in real.read_text(errors="replace") and "probe=x" not in real.read_text(errors="replace")


def test_gui_package_isolates_offscreen_settings_by_itself():
    """Importing fillet.gui under QT_QPA_PLATFORM=offscreen redirects QSettings (render scripts need no boilerplate)."""
    src = (GUI_DIR / "__init__.py").read_text()
    assert "offscreen" in src and "setPath" in src and "FILLET_ALLOW_REAL_SETTINGS" in src


# ── 2. alternating rows follow the theme ─────────────────────────────────────────────

def _row_pixels(table):
    table.resize(320, 200)
    table.show()
    _app().processEvents()
    img = table.viewport().grab().toImage()
    out = []
    for r in range(2):
        y = table.rowViewportPosition(r) + table.rowHeight(r) - 3
        out.append(img.pixelColor(img.width() - 6, y))
    return out


def _mk_table():
    from qtpy.QtWidgets import QTableWidget, QTableWidgetItem
    t = QTableWidget(4, 2)
    t.setAlternatingRowColors(True)
    for r in range(4):
        t.setItem(r, 0, QTableWidgetItem(f"row {r}"))
    return t


def test_alternating_rows_follow_every_theme():
    from fillet.gui.main_window import THEMES, apply_theme
    app = _app()
    for name, t in THEMES.items():
        apply_theme(name)
        tbl = _mk_table()
        base, alt = _row_pixels(tbl)
        text = app.palette().text().color()
        assert _contrast(text, base) >= 4.5, (name, "base row unreadable")
        assert _contrast(text, alt) >= 4.5, (name, "alternate row unreadable", alt.name(), text.name())
        # an alternate row never jumps to the opposite luminance family of the theme
        assert abs(_lum(alt) - _lum(base)) < 0.2, (name, base.name(), alt.name())
        tbl.close()


@pytest.mark.parametrize("prev", ["Light Classic", "Solarized Light", "Dark Navy"])
def test_colours_preset_switch_does_not_leave_stale_alternate_base(prev):
    """The reported bug: Colours-dialog / saved colours overrode Base+Text but not AlternateBase, so after a theme
    change the alternate rows kept the previous theme's (near-white) colour with pale text."""
    from fillet.gui import colours_dialog as cd
    from fillet.gui.main_window import THEMES, apply_theme
    app = _app()
    for target in ("Solarized Dark", "Dracula", "Dark Graphite", "Light Classic"):
        apply_theme(prev)
        t = THEMES[target]
        cd._apply_custom_colours({k: t[k] for k in ("C_BG", "C_PANEL", "C_BORDER", "C_TEXT", "C_DIM",
                                                     "qt_high", "qt_btn", "qt_tip")})
        tbl = _mk_table()
        base, alt = _row_pixels(tbl)
        text = app.palette().text().color()
        assert _contrast(text, alt) >= 4.5, (prev, target, alt.name(), text.name())
        assert abs(_lum(alt) - _lum(base)) < 0.2, (prev, target, base.name(), alt.name())
        tbl.close()
    apply_theme("Dark Navy")


def test_software_panel_rows_follow_the_theme():
    from fillet.gui.main_window import SoftwareVersionsPanel, THEMES, apply_theme
    app = _app()
    for name in THEMES:
        apply_theme(name)
        p = SoftwareVersionsPanel()
        p._populate_table({"fillet": {"version": "1.0.0", "path": "/x"}, "python": {"version": "3.12"},
                           "lastdb": {"version": "1650"}, "blastn": {"version": "2.16"}})
        base, alt = _row_pixels(p._table)
        text = app.palette().text().color()
        assert _contrast(text, alt) >= 4.5 and _contrast(text, base) >= 4.5, (name, base.name(), alt.name())
        p.close()


def test_no_hardcoded_light_alternate_background_in_gui_sources():
    """Every 'alternate-background-color: #hex' literal must be one of the dark role colours theme_sync re-maps."""
    from fillet.gui import theme_sync
    roles = set(theme_sync._ROLE)
    bad = []
    for f in GUI_DIR.glob("*.py"):
        if "_before_" in f.name:
            continue
        for m in re.finditer(r"alternate-background-color\s*:\s*(#[0-9a-fA-F]{6})", f.read_text(errors="replace")):
            if m.group(1).lower() not in roles:
                bad.append((f.name, m.group(1)))
    assert not bad, f"alternate rows with a literal colour theme_sync cannot re-map: {bad}"


# ── 3. coverage panel gutter ─────────────────────────────────────────────────────────

def _cov_subjects():
    import random
    rnd = random.Random(3)
    out = []
    for name, slen in (("Urocitellus parryii mitochondrion, complete genome - a really long reference title", 16460),
                       ("Urocitellus parryii", 502)):
        ivs = [{"a": s, "b": s + 49, "posterior": 0.9, "read_id": f"r{s}"}
               for s in (rnd.randint(1, slen - 50) for _ in range(300))]
        out.append({"name": name, "subject_id": name[:8], "slen": slen, "intervals": ivs})
    return out


@pytest.mark.parametrize("width", [700, 1000, 1900])
def test_coverage_gutter_text_never_overlaps_tracks_or_itself(width):
    from qtpy.QtWidgets import QGraphicsTextItem
    from fillet.gui import coverage_panel as cp
    app = _app()
    v = cp.CoverageGraphicsView()
    v.resize(width, 600)
    v.show()
    app.processEvents()
    v.load_coverage(_cov_subjects(), "Urocitellus parryii " + "x" * 80)
    app.processEvents()
    assert v.transform().m11() == pytest.approx(1.0), "view must not be horizontally scaled (gutter is fixed px)"
    # 1.1.1: the per-reference text lives in the LEFT column's own scene (a fixed-px column; zero document margins)
    gutter = []
    for it in v._left_scene.items():
        if not isinstance(it, QGraphicsTextItem) or not (it.flags() & it.ItemIgnoresTransformations):
            continue
        x = it.pos().x()
        r = it.boundingRect()
        gutter.append((it, x, x + r.width(), it.pos().y(), it.pos().y() + r.height()))
    assert len(gutter) >= 6
    for it, x0, x1, *_ in gutter:
        assert x1 <= v._lw + 0.5, f"details text runs out of the left column: {it.toPlainText()!r} ends at {x1}"
    for i, a in enumerate(gutter):
        for b in gutter[i + 1:]:
            ox = min(a[2], b[2]) - max(a[1], b[1])
            oy = min(a[4], b[4]) - max(a[3], b[3])
            assert not (ox > 1 and oy > 1.0), f"overlapping detail labels {a[0].toPlainText()!r} / {b[0].toPlainText()!r}"
    v.close()


def test_coverage_long_name_is_elided_with_full_text_in_tooltip():
    from qtpy.QtWidgets import QGraphicsTextItem
    from fillet.gui import coverage_panel as cp
    _app()
    v = cp.CoverageGraphicsView()
    v.load_coverage(_cov_subjects(), "T")
    long_ = [i for i in v._left_scene.items() if isinstance(i, QGraphicsTextItem) and i.toPlainText().endswith("…")
             and "Urocitellus" in i.toPlainText()]
    assert long_ and "really long reference title" in long_[0].toolTip()


# ── 4. one posterior scheme; auth tab columns ────────────────────────────────────────

def test_posterior_thresholds_have_a_single_source():
    from fillet import posterior_zones as pz
    from fillet.gui import auth_panel as ap, coverage_panel as cp, tree_graphics as tg
    from fillet import authenticity_spokes as S
    from fillet.gui import spider_widget as sw
    # taxon mean posterior: ONE scale = the RELIC Posterior spoke and its zones (colour == wedge colour everywhere)
    for p in (0.99, 0.96, 0.95, 0.92, 0.916, 0.90, 0.89, 0.88, 0.84, 0.83, 0.70, 0.0):
        wedge = sw._zone_solid(S.posterior_spoke_value(p)).name().lower()
        assert ap._posterior_color(p).lower() == wedge == pz.posterior_hex(p).lower(), p
        node = SimpleNamespace(reads=5, data={"metrics": {"mean_posterior": p}})
        assert tg._metric_color(node, "posterior").name().lower() == wedge, p
    # per-READ posteriors (coverage stripes) keep their own read-level cut-offs
    assert (pz.READ_HIGH_MIN, pz.READ_MODERATE_MIN, pz.READ_LOW_MIN) == (0.90, 0.70, 0.50)
    for p in (0.99, 0.90, 0.89, 0.70, 0.69, 0.50, 0.49, 0.0):
        want = (cp.C_GREEN if p >= 0.9 else cp.C_YELLOW if p >= 0.7 else cp.C_ORANGE if p >= 0.5 else cp.C_RED)
        assert cp._posterior_color(p).name() == want.name()


def test_posterior_plot_colour_equals_relic_wedge_colour_for_panthera_like_taxon():
    """Panthera: mean posterior 0.916 -> spoke 0.58; the plot dot must be the wedge's colour, not 'green'."""
    from fillet import auth_plots as AP, authenticity_spokes as S
    from fillet.gui import spider_widget as sw
    v = S.posterior_spoke_value(0.916)
    assert abs(v - 0.58) < 1e-9
    assert S.zone_for(v) != "green"
    pt = SimpleNamespace(posterior=0.916)
    assert AP.zone_color_posterior(pt).lower() == sw._zone_solid(v).name().lower()
    # and a second spoke touched: the Damage-vs-Coverage spoke plots use the same zone palette as the wedge
    for sv in (0.05, 0.3, 0.5, 0.7, 0.95):
        assert AP.zone_color_spoke(sv).lower() == sw._zone_solid(sv).name().lower()


def test_posterior_band_edges_are_the_raw_equivalents_of_the_spoke_zone_edges():
    from fillet import authenticity_spokes as S, posterior_zones as pz
    edges = [lo for lo, _w, _c in pz.POSTERIOR_BANDS[:-1]]
    assert [round(e, 3) for e in edges] == [0.96, 0.92, 0.88, 0.84]
    for (zone, sv), (lo, _w, col) in zip(S.ZONE_LOWER_BOUNDS, pz.POSTERIOR_BANDS):
        assert abs(S.posterior_spoke_value(lo) - sv) < 1e-6 or sv == 0.0
        assert col == pz.ZONE_HEX[zone]
    # each side of every edge lands in the zone the spoke says
    for e, (zone, _sv) in zip(edges, S.ZONE_LOWER_BOUNDS):
        assert pz.posterior_zone(e + 1e-6) == zone
    assert pz.TIER_PASS_MARK == 0.90 and pz.LEGEND_TITLE.startswith("Posterior (RELIC scale")


def test_auth_zone_lines_match_dot_colour_thresholds():
    from fillet import posterior_zones as pz
    from fillet.gui import auth_panel as ap
    app = _app()
    panel = ap.AuthenticationPanel()
    node = {"taxid": "9", "name": "Test sp.", "metrics": {
        "authenticity_tier": 1, "mean_posterior": 0.875, "hard_reads": 100,
        "by_sample": {"s1": {"hard_reads": 100, "mean_posterior": 0.875, "best_reference_breadth": 0.4,
                             "mean_damage_score": 0.1, "terminus_ct_5p": 0.15}}}}
    panel.load_node(node)
    ax1 = panel._fig.axes[0]
    ys = sorted(float(l.get_ydata()[0]) for l in ax1.lines if len(set(l.get_ydata())) == 1 and l.get_linestyle() == "--")
    # the dashed lines are the RELIC zone edges at their raw-posterior equivalents
    assert [round(y, 2) for y in ys] == [0.84, 0.88, 0.92, 0.96]
    cols = {round(float(l.get_ydata()[0]), 2): l.get_color() for l in ax1.lines
            if len(set(l.get_ydata())) == 1 and l.get_linestyle() == "--"}
    assert [cols[0.96], cols[0.92], cols[0.88], cols[0.84]] == [b[2] for b in pz.POSTERIOR_BANDS[:4]]
    # the evidence tier's 0.90 pass mark is a separate DOTTED line with its own label
    dotted = [float(l.get_ydata()[0]) for l in ax1.lines if len(set(l.get_ydata())) == 1 and l.get_linestyle() == ":"]
    assert 0.90 in [round(y, 2) for y in dotted]
    texts = " ".join(t.get_text() for t in ax1.texts)
    assert "tier pass mark (default 0.90)" in texts
    # W62: the legend is a figure legend OUTSIDE the axes; the band entries come first, then the size note
    legend = [t.get_text() for lg in panel._fig.legends for t in lg.get_texts()]
    assert legend[:5] == [pz.band_label(i) for i in range(5)]
    assert any(lg.get_title().get_text().startswith("Posterior (RELIC scale: 0.80 = 0, 1.00 = 1)")
               for lg in panel._fig.legends)
    from fillet.gui.auth_plot_cards import plot_help_text
    _help = plot_help_text(panel.slots[0].spec, panel.slots[0].cfg)
    assert "0.90" in _help and "RELIC Posterior spoke" in _help


def test_auth_detail_columns_are_user_resizable_and_never_cut_off():
    from qtpy.QtCore import Qt
    from fillet.gui import auth_panel as ap
    app = _app()
    panel = ap.AuthenticationPanel()
    panel.resize(1100, 420)
    panel.show()
    panel.load_node({"taxid": "9", "name": "Urocitellus parryii", "metrics": {
        "authenticity_tier": 1, "mean_posterior": 0.875, "hard_reads": 10, "by_sample": {}}})
    app.processEvents()
    # the left pane is not fixed width any more
    pane = panel._main_split.widget(0)
    assert pane.maximumWidth() > 10_000 and pane.minimumWidth() < 400
    # the label column has a draggable divider; dragging re-widths every label
    assert panel._cols_split.count() == 2
    before = {w.width() for w in panel._label_widgets}
    panel.set_label_column_width(210)
    assert {w.width() for w in panel._label_widgets} == {210} and before != {210}
    panel.set_label_column_width(70)
    assert {w.width() for w in panel._label_widgets} == {70}
    # long label text is elided (not clipped) and carries the full text in its tooltip; values wrap and keep text()
    lab = next(w for w in panel._label_widgets if w.text().startswith("Mean damage score"))
    assert isinstance(lab, ap._ElideLabel) and "Mean damage score" in lab.toolTip()
    from qtpy.QtWidgets import QLabel
    tier_val = next(w for w in panel.findChildren(QLabel) if w.text().startswith("⬢ T1") and w.wordWrap())
    assert tier_val.toolTip().startswith(tier_val.text())
    panel.close()
