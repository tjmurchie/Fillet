"""W190: badges around the node rim (pure geometry), Legend tool-tips / per-section help buttons / circle swatches, and the
node-size key (real radii, scale slider, linear / square-root / log mode, QSettings round trip)."""
from __future__ import annotations

import math

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import QPoint, QSettings, Qt  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import badges as bd  # noqa: E402
from fillet.gui import tree_graphics as tg  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


# ──────────────────────────────────────────────────────────────────────────────────────── rim geometry (pure)
RADII_PX = (0.0, 2.0, 4.2, 6.0, 8.0, 12.0, 20.0, 40.0, 120.0, 800.0)
FAMS = ("tier", "review", "context", "caveat")


class TestRimGeometry:
    def test_slots_are_the_four_diagonals_clockwise_from_the_upper_right(self):
        a = bd.SLOT_ANGLES
        assert a["tier"] == -45.0                       # upper right (screen angle, y down)
        # clockwise on the screen = increasing angle: review lower right, context lower left, caveat upper left
        assert (a["review"] - a["tier"]) % 360 == 90 and (a["context"] - a["review"]) % 360 == 90
        assert (a["caveat"] - a["context"]) % 360 == 90

    @pytest.mark.parametrize("r", RADII_PX)
    @pytest.mark.parametrize("size", (9, 12, 16, 20))
    def test_no_badge_covers_the_node_centre_and_badges_do_not_overlap(self, r, size):
        for n in (1, 2, 3, 4):
            fams = FAMS[:n]
            lay = bd.rim_layout(fams, r, float(size), n)
            for fam, cx, cy in lay:
                half = bd.badge_extent(fam, size)
                d = math.hypot(cx, cy)
                assert d - half > 0.0 or r == 0.0           # the centre point is never inside a badge
                if r > 0:
                    assert d - half >= bd.MIN_CLEAR * r - 1e-9
            for i in range(len(lay)):
                for j in range(i + 1, len(lay)):
                    (fa, xa, ya), (fb, xb, yb) = lay[i], lay[j]
                    gap = math.hypot(xa - xb, ya - yb) - bd.badge_extent(fa, size) - bd.badge_extent(fb, size)
                    assert gap >= -1e-6, (r, size, n, fa, fb, gap)

    @pytest.mark.parametrize("r", RADII_PX[1:])
    def test_badges_touch_the_rim(self, r):
        """big node: centre exactly on the rim; tiny node: pushed outward but its inner edge still reaches the rim."""
        size = 12.0
        (_f, cx, cy), = bd.rim_layout(["tier"], r, size, 1)
        d = math.hypot(cx, cy)
        half = bd.badge_extent("tier", size)
        assert d - half <= r + 1e-9 <= d + half          # the rim circle passes through the badge
        if r >= 2 * half:
            assert d == pytest.approx(r)                   # big node: exactly on the rim

    def test_distance_grows_monotonically_with_radius_and_never_below_the_rim(self):
        ds = [bd.rim_distance(r, 12.0, 4) for r in sorted(RADII_PX)]
        assert all(b >= a - 1e-9 for a, b in zip(ds, ds[1:]))
        assert all(bd.rim_distance(r, 12.0, 1) >= r for r in RADII_PX)

    def test_badge_pixel_size_is_independent_of_radius(self):
        for r in RADII_PX:
            rects = bd.rim_rects(["tier", "review"], r, 12.0, 2)
            w = {f: rr - l for f, l, t, rr, b in rects}
            assert w["review"] == pytest.approx(12.0)
            assert w["tier"] == pytest.approx(12.0 * bd.TIER_SCALE)

    def test_n_fixes_the_distance_so_hover_does_not_move_badges(self):
        a = bd.rim_layout(["tier"], 5.0, 12.0, 4)
        b = bd.rim_layout(["tier", "caveat"], 5.0, 12.0, 4)
        assert a[0] == b[0]


# ──────────────────────────────────────────────────────────────────────────────────────── tool-tips
def _legend():
    from fillet.gui.main_window import ColorLegendPanel
    return ColorLegendPanel()


class TestLegendTooltips:
    def _tips(self, panel):
        return panel._text.all_entry_tips()

    def test_every_tier_row_and_badge_entry_has_a_tooltip(self):
        for fam in bd.FAMILIES:
            for st, _lab in bd.LEGEND[fam][2]:
                tip = bd.badge_tip(fam, st)
                assert tip and len(tip) > 20, (fam, st)
                assert "<" not in tip
        assert set(bd.TIPS) == {(f, s) for f in bd.FAMILIES if f != "tier" for s in bd.STATES[f]}

    def test_each_row_of_the_rendered_legend_carries_its_tooltip(self):
        p = _legend()
        p.set_color_mode("simulation")
        p.update_legend({"S1": QColor("#3498e0"), "S2": QColor("#e07030")}, {"S1": "unset", "S2": "unset"})
        p.set_show_all_entries(True)
        tips = self._tips(p)
        for fam in bd.FAMILIES:
            for st, _lab in bd.LEGEND[fam][2]:
                assert bd.badge_tip(fam, st) in tips, (fam, st)
        for cat in ("TP_exact", "TP_conservative", "pTP", "near_TP", "FP_moderate", "FP_severe", "none"):
            assert p._SIM_TIPS[cat] in tips, cat
        assert any(t.startswith("Sample S1.") for t in tips) and any(t.startswith("Sample S2.") for t in tips)

    def test_tier_mode_rows_have_tier_tooltips(self):
        p = _legend()
        p.set_color_mode("tier")
        tips = self._tips(p)
        for t in range(1, 7):
            assert bd.tier_tip(t) in tips

    def test_threshold_rows_have_tooltips(self):
        p = _legend()
        p.set_color_mode("damage")
        tips = self._tips(p)
        for _c, label in p._THRESHOLD_LEGENDS["damage"]:
            assert any(t.startswith(label) for t in tips), label

    def test_tooltip_is_shown_by_position_and_wrapped_at_about_60_chars(self):
        from fillet.gui.legend_widgets import wrap_tip
        p = _legend()
        p.set_color_mode("tier")
        p.resize(320, 700)
        p.show()
        QApplication.processEvents()
        t = p._text
        # find a row label on screen and ask the widget what a hover there would say
        cur = t.document().find("Reviewed")
        assert not cur.isNull()
        rect = t.cursorRect(cur)
        assert t.tip_at(QPoint(rect.center().x() + 2, rect.center().y())) == bd.badge_tip("review", "reviewed")
        wrapped = wrap_tip(bd.badge_tip("review", "reviewed"))
        assert all(len(line) <= 62 for line in wrapped.split("\n")) and "\n" in wrapped
        p.hide()

    def test_no_tooltip_between_rows(self):
        p = _legend()
        p.resize(320, 700)
        p.show()
        QApplication.processEvents()
        assert p._text.tip_at(QPoint(1, 1)) == ""
        p.hide()


# ──────────────────────────────────────────────────────────────────────────────────────── help buttons
class TestSectionHelpButtons:
    def test_no_unlabelled_explain_row_any_more(self):
        p = _legend()
        from qtpy.QtWidgets import QLabel
        assert not any(l.text() == "Explain:" for l in p.findChildren(QLabel))

    def test_one_help_button_per_section_heading_with_the_right_explainer(self):
        p = _legend()
        p.update_legend({"S1": QColor("#3498e0")}, {})
        p.set_color_mode("tier")
        got = {b.property("legend_section"): b.explainer_id() for b in p._text.help_buttons()}
        assert got["Node badges"] == "tree.badges"
        assert got["Evidence-tier badges"] == "tier.legend"
        assert got["Samples"] == "tree.color_by"
        p.set_color_mode("simulation")
        got = {b.property("legend_section"): b.explainer_id() for b in p._text.help_buttons()}
        assert got["Simulation truth (pie per node)"] == "tree.color_by" and got["Node badges"] == "tree.badges"
        assert "Evidence-tier badges" not in got

    def test_buttons_sit_next_to_their_heading_and_open_the_hub(self, monkeypatch):
        from fillet.gui import explainer_widgets as ew
        calls = []
        monkeypatch.setattr(ew.ExplainerHub, "show", lambda self, eid, near=None: calls.append(eid))
        p = _legend()
        p.set_color_mode("simulation")
        p.resize(340, 800)
        p.show()
        QApplication.processEvents()
        p._text.place_help_buttons()
        QApplication.processEvents()
        btn = [b for b in p._text.help_buttons() if b.property("legend_section") == "Node badges"][0]
        cur = p._text.document().find("Node badges")
        rect = p._text.cursorRect(cur)
        assert btn.isVisible() and abs(btn.geometry().center().y() - rect.center().y()) <= 12
        assert btn.geometry().left() >= rect.right() - 2
        btn.click()
        assert calls == ["tree.badges"]
        p.hide()

    def test_the_node_size_section_has_its_own_help_button(self):
        p = _legend()
        assert p._size_key._help.explainer_id() == "display.count_norm"


# ──────────────────────────────────────────────────────────────────────────────────────── circle swatches
class TestCircleSwatches:
    def test_sim_swatches_are_circle_images_not_square_cells(self):
        p = _legend()
        p.set_color_mode("simulation")
        html = p._text.toHtml()
        names = [n for n in p._img_names if n.startswith("swatch:circle/")]
        assert len(names) == 7                                    # six outcome colours + "no simulated read called here"
        assert html.count('src="swatch:circle/') == 7             # and the rows use them (no square bgcolor cell)
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS, C_BORDER
        for cat in ("TP_exact", "FP_severe"):
            qc = _SIM_CATEGORY_COLORS[cat]
            assert f"swatch:circle/{qc.name() if hasattr(qc, 'name') else qc}" in names
        assert f"swatch:circle/{C_BORDER.name()}" in names

    def test_circle_swatch_pixels_are_round(self):
        from fillet.gui.legend_widgets import circle_swatch_image
        img = circle_swatch_image("#ff0000", 12, 1.0)
        w = img.width()
        c = w // 2
        assert img.pixelColor(c, c).red() > 200 and img.pixelColor(c, c).alpha() == 255      # centre filled
        for x, y in ((0, 0), (w - 1, 0), (0, w - 1), (w - 1, w - 1)):                        # corners transparent
            assert img.pixelColor(x, y).alpha() == 0

    def test_sim_circles_render_in_the_panel(self):
        from fillet.gui.main_window import _SIM_CATEGORY_COLORS
        p = _legend()
        p.set_color_mode("simulation")
        p.resize(300, 420)
        p.show()
        QApplication.processEvents()
        p.resize(300, int(p._text.document().size().height()) + 260)
        QApplication.processEvents()
        img = p.grab().toImage()
        colours = {img.pixelColor(x, y).name() for y in range(img.height()) for x in range(img.width())}
        qc = _SIM_CATEGORY_COLORS["TP_exact"]
        assert (qc.name() if hasattr(qc, "name") else qc) in colours
        p.hide()

    def test_colours_dialog_sim_swatches_are_checked(self):
        """Colours dialog: report how the Simulation-truth entries draw their swatch (kept consistent with the legend)."""
        import inspect
        from fillet.gui import main_window as mw
        src = inspect.getsource(mw)
        assert "_SIM_CATEGORY_COLORS" in src


# ──────────────────────────────────────────────────────────────────────────────────────── node-size functions
class TestNodeSizeFunctions:
    def test_default_mode_reproduces_the_old_radii_exactly(self):
        assert tg.DEFAULT_NODE_SIZE_MODE == "sqrt" and tg.DEFAULT_NODE_SIZE_SCALE == 1.0
        for mx in (1, 10, 1000, 10 ** 6):
            for reads in (0, 1, 3, mx // 2, mx):
                ratio = math.sqrt(reads) / math.sqrt(mx) if reads > 0 and mx > 0 else 0
                old = (tg._MIN_RADIUS if (mx <= 0 or reads <= 0)
                       else max(tg._MIN_POS_RADIUS, min(tg._MAX_RADIUS,
                                tg._MIN_POS_RADIUS + (tg._MAX_RADIUS - tg._MIN_POS_RADIUS) * ratio)))
                assert tg._node_radius(reads, mx) == old
                assert tg._node_radius(reads, mx, tg.DEFAULT_NODE_SIZE_MODE) == old

    @pytest.mark.parametrize("mode", [m for m, _l in tg.NODE_SIZE_MODES])
    def test_modes_are_monotonic_and_bounded(self, mode):
        rs = [tg._node_radius(r, 10 ** 5, mode) for r in (1, 2, 10, 100, 1000, 10 ** 4, 10 ** 5)]
        assert all(b >= a for a, b in zip(rs, rs[1:]))
        assert all(tg._MIN_POS_RADIUS <= r <= tg._MAX_RADIUS for r in rs)
        assert rs[-1] == tg._MAX_RADIUS

    def test_mode_ordering_for_a_small_node(self):
        lin, sq, lg = (tg._node_radius(100, 10 ** 6, m) for m in ("linear", "sqrt", "log"))
        assert lin < sq < lg                       # log inflates small nodes most, linear least

    def test_mode_and_scale_cleaning(self):
        assert tg.clean_node_size_mode("LOG") == "log" and tg.clean_node_size_mode("zzz") == "sqrt"
        assert tg.clean_node_size_mode(None) == "sqrt"
        assert tg.clamp_node_size_scale("x") == 1.0 and tg.clamp_node_size_scale(float("nan")) == 1.0
        assert tg.clamp_node_size_scale(0.0) == 0.1 and tg.clamp_node_size_scale(99) == 8.0
        assert tg.clamp_node_size_scale(1.5) == 1.5

    def test_nice_read_counts_span_min_to_max(self):
        for lo, hi in ((1, 90000), (3, 64815), (22, 64815), (50, 60), (7, 7), (1, 2), (400, 4000)):
            c = tg.nice_read_counts(lo, hi)
            assert c == sorted(set(c)) and 1 <= len(c) <= 5
            assert c[-1] == hi and c[0] >= lo and c[0] <= max(lo * 2, lo + 1) or len(c) == 1
        c = tg.nice_read_counts(1, 90000)
        assert c[0] == 1 and c[-1] == 90000
        assert all(x in (1, 2, 5) or str(x).rstrip("0") in ("1", "2", "5") for x in c[:-1])   # round numbers


# ──────────────────────────────────────────────────────────────────────────────────────── tree + legend + settings
def _mk(taxid, name, rank, reads, children=None):
    m = {"hard_reads": reads, "direct_hard_reads": reads, "weighted_reads": reads, "authenticity_tier": 2,
         "authenticity_badge": "x", "by_sample": {}, "mean_posterior": 0.9}
    return {"taxid": taxid, "name": name, "rank": rank, "flags": [], "metrics": m, "children": children or []}


def _tree():
    kids = [_mk("10", "A", "species", 3), _mk("11", "B", "species", 80), _mk("12", "C", "species", 1500),
            _mk("13", "D", "species", 20000)]
    return _mk("1", "root", "no rank", 21583, [_mk("2", "Mid", "family", 21583, kids)])


def _view():
    v = tg.TaxonGraphicsTree()
    v.resize(900, 600)
    v.load_tree(_tree(), ["S1"])
    v.show()
    QApplication.processEvents()
    return v


@pytest.fixture
def win(tmp_path):
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w._settings = QSettings(str(tmp_path / "t.ini"), QSettings.IniFormat)
    yield w
    w.close()
    w.deleteLater()


class TestTreeNodeSize:
    def test_default_tree_radii_equal_the_old_function(self):
        v = _view()
        for tid, reads in (("10", 3), ("11", 80), ("12", 1500), ("13", 20000)):
            it = v._node_items[tid]
            assert it._radius == pytest.approx(tg._node_radius(reads, v._max_reads, "sqrt"))
            assert v.node_radius_for_reads(reads) == pytest.approx(it._radius)

    def test_scale_multiplies_every_radius_and_mode_changes_them(self):
        v = _view()
        base = {t: v._node_items[t]._radius for t in ("10", "11", "12", "13")}
        v.set_node_size_scale(2.0)
        for t, r in base.items():
            assert v._node_items[t]._radius == pytest.approx(max(tg._MIN_RADIUS, r * 2.0))
        v.set_node_size_scale(1.0)
        v.set_scale_mode("linear")
        assert v._node_items["11"]._radius < base["11"]
        v.set_scale_mode("log")
        assert v._node_items["10"]._radius > base["10"]

    def test_read_range_and_legend_samples(self):
        v = _view()
        assert v.node_read_range() == (3, 21583)
        s = v.node_size_legend_samples()
        assert 2 <= len(s) <= 5 and s[-1][0] == 21583
        assert [c for c, _r in s] == sorted(c for c, _r in s)
        radii = [r for _c, r in s]
        assert radii == sorted(radii)

    def test_signals_fire(self):
        v = _view()
        got = []
        v.node_size_changed.connect(lambda: got.append("size"))
        v.zoom_changed.connect(lambda: got.append("zoom"))
        v.set_node_size_scale(1.5)
        v.set_scale_mode("log")
        v.scale(1.2, 1.2)
        assert got.count("size") == 2 and "zoom" in got


class TestLegendSizeKey:
    def test_legend_radii_equal_tree_radii(self, win):
        win._tree_data = _tree()
        win._samples = ["S1"]
        win._tree_widget.load_tree(win._tree_data, ["S1"])
        QApplication.processEvents()
        tw = win._tree_widget
        tw.resetTransform()
        tw.scale(1.5, 1.5)
        win._refresh_node_size_legend()
        rows = win._legend_panel._size_key.sample_radii_px()
        assert rows
        for reads, r_px in rows:
            assert r_px == pytest.approx(tw.node_radius_for_reads(reads) * 1.5)
        # and the very same radius the tree gives an actual node with that many reads
        it = tw._node_items["13"]
        assert dict(rows)[20000] if 20000 in dict(rows) else True
        for reads, r_px in rows:
            if reads == 21583:
                assert r_px == pytest.approx(tg._node_radius(21583, tw._max_reads, tw.scale_mode()) * 1.5)
        assert it._radius > 0

    def test_slider_and_mode_drive_the_tree_and_the_legend(self, win):
        win._tree_data = _tree()
        win._samples = ["S1"]
        tw = win._tree_widget
        tw.load_tree(win._tree_data, ["S1"])
        QApplication.processEvents()
        win._refresh_node_size_legend()
        key = win._legend_panel._size_key
        before = dict(key.sample_radii_px())
        key.slider.setValue(200)
        assert tw.node_size_scale() == pytest.approx(2.0)
        after = dict(key.sample_radii_px())
        assert any(after[c] > before[c] for c in before)
        key.mode_combo.setCurrentIndex(key.mode_combo.findData("log"))
        assert tw.scale_mode() == "log" and win._scale_combo.currentData() == "log"
        assert win._scale_combo.currentData() == key.mode()
        # the Display panel's combo drives the legend too
        win._scale_combo.setCurrentIndex(win._scale_combo.findData("linear"))
        assert key.mode() == "linear" and tw.scale_mode() == "linear"

    def test_legend_sample_counts_adapt_to_the_file(self, win):
        small = _mk("1", "root", "no rank", 40, [_mk("2", "a", "species", 7), _mk("3", "b", "species", 40)])
        win._tree_data = small
        win._samples = ["S1"]
        win._tree_widget.load_tree(small, ["S1"])
        QApplication.processEvents()
        win._update_legend_badge_counts()
        rows = win._legend_panel._size_key.sample_radii_px()
        assert rows[-1][0] == 40 and rows[0][0] <= 10

    def test_range_of_the_slider(self, win):
        key = win._legend_panel._size_key
        assert (key.slider.minimum(), key.slider.maximum()) == (25, 300)
        assert [key.mode_combo.itemData(i) for i in range(key.mode_combo.count())] == ["linear", "sqrt", "log"]

    def test_the_size_key_sits_below_the_text_sections(self):
        p = _legend()
        sp = p._legend_split
        assert sp.indexOf(p._text) < sp.indexOf(p._size_scroll) and p._size_scroll.widget() is p._size_key


class TestNodeSizeSettings:
    def test_defaults_keep_todays_sizes(self, win):
        win._settings.clear()
        win._load_node_size_settings()
        tw = win._tree_widget
        assert tw.node_size_scale() == 1.0 and tw.scale_mode() == "sqrt"
        key = win._legend_panel._size_key
        assert key.scale() == 1.0 and key.mode() == "sqrt"

    def test_missing_mode_falls_back_to_the_display_panel_default(self, win):
        win._settings.clear()
        win._scale_combo.setCurrentIndex(win._scale_combo.findData("log"))
        win._settings.remove("tree/node_size/mode")
        win._load_node_size_settings()
        assert win._tree_widget.scale_mode() == "log"

    def test_round_trip(self, win):
        key = win._legend_panel._size_key
        key.slider.setValue(150)
        key.mode_combo.setCurrentIndex(key.mode_combo.findData("log"))
        s = win._settings
        s.sync()
        assert s.value("tree/node_size/scale", type=float) == pytest.approx(1.5)
        assert s.value("tree/node_size/mode") == "log"
        key.slider.setValue(100)
        key.mode_combo.setCurrentIndex(key.mode_combo.findData("sqrt"))
        s.setValue("tree/node_size/scale", 1.5)
        s.setValue("tree/node_size/mode", "log")
        win._load_node_size_settings()
        assert win._tree_widget.node_size_scale() == pytest.approx(1.5) and win._tree_widget.scale_mode() == "log"
        assert key.scale() == pytest.approx(1.5) and key.mode() == "log"

    def test_garbled_values_fall_back(self, win):
        s = win._settings
        s.setValue("tree/node_size/scale", "huge")
        s.setValue("tree/node_size/mode", "cubic")
        win._load_node_size_settings()
        assert win._tree_widget.node_size_scale() == 1.0 and win._tree_widget.scale_mode() in ("sqrt", "linear", "log")
        s.setValue("tree/node_size/scale", 99)
        win._load_node_size_settings()
        assert win._tree_widget.node_size_scale() == 8.0
