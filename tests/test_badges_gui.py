"""Badge strip on the tree (fixed screen size, beside the node, level of detail), hover caption card, Display controls
and their QSettings round trip, and the Legend entries = entries present in a small fixture file."""
from __future__ import annotations

import os

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication, QGraphicsItem  # noqa: E402

from fillet import badges as bd  # noqa: E402
from fillet.gui.tree_graphics import TaxonGraphicsTree, _BadgeStripItem, _NodeItem  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _mk(taxid, name, rank, tier, reads, children=None, **extra):
    m = {"hard_reads": reads, "direct_hard_reads": reads, "weighted_reads": reads, "authenticity_tier": tier,
         "authenticity_badge": "x", "by_sample": {}, "mean_posterior": 0.9}
    m.update(extra.pop("metrics", {}))
    d = {"taxid": taxid, "name": name, "rank": rank, "flags": [], "metrics": m, "children": children or []}
    d.update(extra)
    return d


def _fixture_tree():
    """A small file: tiers 1, 2, 3; one regional, one flagged, one conflicted, one deconvolved; NO fossil node."""
    kids = [
        _mk("10", "Reg", "species", 1, 3000, metrics={"eco_support": True}),
        _mk("11", "Flag", "species", 3, 40, metrics={"eco_implausibility_flag": True, "eco_implausibility_weight": 0.3}),
        _mk("12", "Conf", "species", 2, 400, metrics={"direct_conflicted_fraction": 0.8}),
        _mk("13", "Dec", "species", 3, 200, deconvolution_sensitivity="high"),
    ]
    return _mk("1", "root", "no rank", 1, 4000, [_mk("33208", "Metazoa", "kingdom", 2, 3700, kids)])


def _view(tree=None, size=(900, 600)):
    v = TaxonGraphicsTree()
    v.resize(*size)
    v.load_tree(tree or _fixture_tree(), ["S1"])
    v.show()
    QApplication.processEvents()
    return v


def _strip(view, taxid):
    return view._node_items[taxid]._strip


# ---------------------------------------------------------------------------------------------- strip item structure
class TestStripItem:
    def test_strip_is_a_child_that_ignores_transformations(self):
        v = _view()
        s = _strip(v, "10")
        assert isinstance(s, _BadgeStripItem)
        assert s.parentItem() is v._node_items["10"]
        assert s.flags() & QGraphicsItem.ItemIgnoresTransformations
        assert s.acceptedMouseButtons() == Qt.NoButton       # clicks go through the view's own hit-testing

    def test_every_node_with_reads_has_a_strip_and_unbadged_nodes_have_none(self):
        v = _view()
        assert all(_strip(v, t) is not None for t in ("1", "10", "11", "12", "13"))
        d = _fixture_tree()
        d["children"][0]["children"][0]["metrics"].update({"authenticity_badge": "", "eco_support": False})
        v2 = _view(d)
        assert _strip(v2, "10") is None

    def test_strip_holds_exactly_the_nodes_badges(self):
        v = _view()
        assert [b.key for b in v._node_items["11"].badge_list()] == [("tier", 3), ("context", "flagged")]
        assert [b.key for b in v._node_items["13"].badge_list()] == [("tier", 3), ("caveat", "deconvolved")]

    def test_no_badge_is_painted_by_the_node_itself(self):
        from unittest.mock import MagicMock
        v = _view()
        p = MagicMock()
        v._node_items["10"]._paint_impl(p)
        assert p.drawText.call_count == 0

    def test_node_bounding_rect_no_longer_inflated_for_badges(self):
        v = _view()
        it = v._node_items["10"]
        assert it.boundingRect().width() <= it._radius * 2 + 14


# ---------------------------------------------------------------------------------------------- placement
class TestNoOverlap:
    def test_strip_is_centred_on_the_node_and_badges_sit_on_the_rim(self):
        """the strip item's origin is the node centre; the tier symbol is anchored on the rim at the upper right."""
        import math
        v = _view()
        v.set_badge_detail("all")
        for tid in ("10", "11", "12"):
            it = v._node_items[tid]
            s = it._strip
            assert s.pos().x() == 0.0 and s.pos().y() == 0.0
            cs = s.centres()
            tier = [(b, cx, cy) for b, cx, cy in cs if b.family == "tier"][0]
            ang = math.degrees(math.atan2(tier[2], tier[1]))
            assert ang == pytest.approx(bd.SLOT_ANGLES["tier"])                 # upper right (screen angle -45)
            d = math.hypot(tier[1], tier[2])
            assert d == pytest.approx(bd.rim_distance(s.rim_px(), 12.0, s._n_total()))
            assert d >= s.rim_px() - 1e-6                                       # never inside the rim

    def test_collapsed_node_badges_do_not_cover_the_collapse_triangle(self):
        """the triangle sits on the east (left-to-right) or south side; badges use the diagonals."""
        import math
        d = _fixture_tree()
        v = _view(d)
        node = v._node_items["33208"].layout_node
        node.collapsed = True
        v._relayout()
        it = v._node_items["33208"]
        for b, cx, cy in it._strip.centres():
            assert abs(math.degrees(math.atan2(cy, cx))) % 90.0 == pytest.approx(45.0)

    def test_no_badge_pixels_near_the_node_centre(self):
        """Caveat amber exists nowhere else: at several zooms the caveat badge (upper left of the node) is rendered, and
        no amber pixel lies at the node centre."""
        import math
        for z in (0.6, 1.0, 2.0):
            v = _view()
            v.set_badge_detail("all")
            v.resetTransform()
            v.scale(z, z)
            v.centerOn(v._node_items["12"])
            QApplication.processEvents()
            it = v._node_items["12"]
            c = v.mapFromScene(it.scenePos())
            R = it._radius * z + 16
            img = v.viewport().grab().toImage()
            pts = [(x, y) for y in range(max(0, int(c.y() - R)), min(img.height(), int(c.y() + R)))
                   for x in range(max(0, int(c.x() - R)), min(img.width(), int(c.x() + R)))
                   if _is_amber(img.pixelColor(x, y))]
            assert pts, f"no caveat badge pixels at zoom {z}"
            assert all(math.hypot(x - c.x(), y - c.y()) > 0.25 * it._radius * z for x, y in pts), z
            assert sum(x for x, _ in pts) / len(pts) < c.x() and sum(y for _, y in pts) / len(pts) < c.y()   # upper left


def _is_amber(c: QColor) -> bool:
    t = QColor(bd.CAVEAT_COLORS["conflicted"])
    return abs(c.red() - t.red()) < 12 and abs(c.green() - t.green()) < 12 and abs(c.blue() - t.blue()) < 12


def _amber_bbox(v, it):
    """bbox (w, h) in view pixels of the amber badge pixels on the row of node ``it`` (other nodes carry amber too)."""
    img = v.viewport().grab().toImage()
    c = v.mapFromScene(it.scenePos())
    R = int(it._radius * v.transform().m11() + 14)
    pts = [(x, y) for y in range(max(0, c.y() - R), min(img.height(), c.y() + R + 1))
           for x in range(max(0, c.x() - R), min(img.width(), c.x() + R + 1))
           if _is_amber(img.pixelColor(x, y))]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return (max(xs) - min(xs) + 1, max(ys) - min(ys) + 1) if pts else (0, 0)


# ---------------------------------------------------------------------------------------------- constant pixel size
class TestConstantScreenSize:
    def test_badge_pixel_size_is_independent_of_zoom(self):
        sizes = {}
        for z in (0.5, 1.0, 2.0):
            v = _view()
            v.set_badge_detail("all")
            v.resetTransform()
            v.scale(z, z)
            v.centerOn(v._node_items["12"])
            QApplication.processEvents()
            sizes[z] = _amber_bbox(v, v._node_items["12"])
        w = [s[0] for s in sizes.values()]
        assert max(w) - min(w) <= 2, sizes
        assert all(7 <= x <= 14 for x in w), sizes          # ~12 px disc (halo/outline excluded)

    def test_badge_pixel_size_is_independent_of_node_radius(self):
        """a 7-unit node and a 30-unit node get the same fixed-size badge (the old badge was 0.42 * radius)."""
        t = _fixture_tree()
        big = _mk("14", "BigConf", "species", 3, 90000, metrics={"direct_conflicted_fraction": 0.9})
        t["children"][0]["children"].append(big)
        small_w = big_w = None
        v = _view(t)
        v.set_badge_detail("all")
        v.resetTransform()
        for tid in ("12", "14"):
            v.centerOn(v._node_items[tid])
            QApplication.processEvents()
            w = _amber_bbox(v, v._node_items[tid])[0]
            if tid == "12":
                small_w = w
            else:
                big_w = w
        assert v._node_items["14"]._radius > v._node_items["12"]._radius + 5
        assert small_w and big_w and abs(small_w - big_w) <= 2, (small_w, big_w)

    def test_size_setting_changes_the_pixel_size(self):
        v = _view()
        v.set_badge_detail("all")
        v.centerOn(v._node_items["12"])
        QApplication.processEvents()
        w12 = _amber_bbox(v, v._node_items["12"])[0]
        v.set_badge_size(20)
        v.centerOn(v._node_items["12"])
        QApplication.processEvents()
        w20 = _amber_bbox(v, v._node_items["12"])[0]
        assert w20 >= w12 + 5


# ---------------------------------------------------------------------------------------------- level of detail
class TestLevelOfDetail:
    def _node_with_many(self):
        t = _fixture_tree()
        t["children"][0]["children"][0]["metrics"].update({"direct_conflicted_fraction": 0.0})
        return t

    def test_overview_shows_tier_and_warnings_only(self):
        v = _view()
        v.resetTransform()
        v.scale(0.5, 0.5)
        QApplication.processEvents()
        assert [b.key for b in _strip(v, "10").shown()] == [("tier", 1)]                  # regional context hides
        assert [b.key for b in _strip(v, "11").shown()] == [("tier", 3), ("context", "flagged")]   # warning stays
        assert [b.key for b in _strip(v, "12").shown()] == [("tier", 2), ("caveat", "conflicted")]

    def test_zoomed_in_shows_the_full_strip(self):
        v = _view()
        v.resetTransform()
        v.scale(1.5, 1.5)
        assert [b.key for b in _strip(v, "10").shown()] == [("tier", 1), ("context", "regional")]

    def test_selection_forces_the_full_strip_when_zoomed_out(self):
        v = _view()
        v.resetTransform()
        v.scale(0.5, 0.5)
        it = v._node_items["10"]
        assert len(it._strip.shown()) == 1
        it._selected_override = True
        assert len(it._strip.shown()) == 2
        it._selected_override = False
        it._multi_selected = True
        assert len(it._strip.shown()) == 2

    def test_hover_forces_the_full_strip(self):
        v = _view()
        v.resetTransform()
        v.scale(0.5, 0.5)
        it = v._node_items["10"]
        it._hovered = True
        assert len(it._strip.shown()) == 2

    def test_overview_strip_is_slightly_smaller(self):
        v = _view()
        s = _strip(v, "10")
        v.resetTransform()
        v.scale(0.5, 0.5)
        small = s.badge_px()
        v.resetTransform()
        v.scale(1.5, 1.5)
        assert small == pytest.approx(12 * bd.OVERVIEW_SCALE) and s.badge_px() == 12

    def test_detail_modes_on_the_tree(self):
        v = _view()
        v.resetTransform()
        v.scale(0.5, 0.5)
        v.set_badge_detail("all")
        assert len(_strip(v, "10").shown()) == 2
        v.set_badge_detail("hidden")
        assert _strip(v, "10").shown() == [] and _strip(v, "11").shown() == []
        v.set_badge_detail("warnings")
        v.resetTransform()
        v.scale(2, 2)
        assert [b.key for b in _strip(v, "10").shown()] == [("tier", 1)]

    def test_family_toggle(self):
        v = _view()
        v.set_badge_detail("all")
        v.set_badge_families({"tier"})
        assert all(b.family == "tier" for tid in ("10", "11", "12") for b in _strip(v, tid).shown())
        v.set_badge_families(set())
        assert _strip(v, "10").shown() == []

    def test_label_steps_aside_for_the_badges(self):
        """labels / hints measure how far the node's badges reach around the rim (never sit under a badge)."""
        v = _view()
        v.resetTransform()
        v._relayout()                                                   # labels are laid out for the current zoom
        QApplication.processEvents()
        n = v._node_items["11"]
        ext = v._badge_extents_for(n.layout_node, "", n._radius)
        assert len(ext["rects"]) == 2                                   # tier + flagged context
        assert ext["top"] > 0 and ext["right"] > 0 and ext["bottom"] > 0 and ext["left"] > 0
        assert v._badge_extents_for(n.layout_node, "rejected", n._radius)["rects"].__len__() == 3
        # a label is not drawn over any badge rectangle of its own node
        lbl = n._label_item
        if lbl is not None:
            from qtpy.QtCore import QRectF
            from qtpy.QtGui import QFontMetrics
            fm = QFontMetrics(v._label_font)       # the layout reserves text width + 6 by text height (not the item padding)
            lr = QRectF(lbl.pos().x(), lbl.pos().y(), fm.horizontalAdvance(lbl.toPlainText()) + 6, fm.height())
            for l, t, r, b in ext["rects"]:
                assert not lr.intersects(QRectF(l + 1, t + 1, r - l - 2, b - t - 2))


# ---------------------------------------------------------------------------------------------- click / hover
class TestInteraction:
    def test_strip_owner_found_from_a_view_position_on_a_badge(self):
        v = _view()
        v.set_badge_detail("all")
        it = v._node_items["11"]
        v.centerOn(it)
        QApplication.processEvents()
        c = v.mapFromScene(it.scenePos())
        from qtpy.QtCore import QPoint
        for b, cx, cy in it._strip.centres():            # every badge, wherever it sits on the rim, finds its node
            pt = QPoint(int(round(c.x() + cx)), int(round(c.y() + cy)))
            assert v._strip_owner_at(pt) is it, b.key

    def test_badge_shape_hit_test_is_per_badge_circles(self):
        v = _view()
        v.set_badge_detail("all")
        s = v._node_items["11"]._strip
        from qtpy.QtCore import QPointF
        (b0, x0, y0), (b1, x1, y1) = s.centres()
        assert s.shape().contains(QPointF(x0, y0)) and s.shape().contains(QPointF(x1, y1))
        assert not s.shape().contains(QPointF(0.0, 0.0))                 # the node centre is not a badge hit

    def test_tooltip_is_a_caption_card_with_one_row_per_non_tier_badge(self):
        v = _view()
        tip = v._node_items["11"].toolTip()
        assert "Context" in tip and "Flagged" in tip and "<img" in tip
        tip = v._node_items["13"].toolTip()
        assert "Caveat" in tip and "Deconvolved" in tip
        t2 = v._build_tooltip(v._node_items["10"].layout_node, "rejected")
        assert "Your review" in t2 and "Rejected" in t2 and "On the regional species list" in t2
        assert "\U0001F30D" not in t2 and "\U0001F9B4" not in t2

    def test_review_mark_appears_in_the_strip(self):
        v = _view()
        v.set_review_marks({"10": "contaminant"})
        assert [b.key for b in v._node_items["10"].badge_list()] == [("tier", 1), ("review", "contaminant"),
                                                                     ("context", "regional")]


# ---------------------------------------------------------------------------------------------- tier fill = symbol colour
class TestTierFill:
    def test_tier_mode_node_fill_equals_the_tier_symbol_colour(self):
        from fillet import tier_symbols as ts
        from fillet.gui.tree_graphics import _AUTH_TIER_COLORS
        for t in (1, 2, 3, 4, 5):
            assert _AUTH_TIER_COLORS[t].name().lower() == ts.fill_colour(t).lower()
        assert _AUTH_TIER_COLORS[6].name().lower() == _AUTH_TIER_COLORS[0].name().lower() == ts.FLAG_RED.lower()
        v = _view()
        for tid, tier in (("10", 1), ("12", 2), ("11", 3)):
            assert v._node_items[tid]._color.name().lower() == ts.fill_colour(tier).lower()


# ---------------------------------------------------------------------------------------------- export
class TestExport:
    def test_scene_render_includes_the_strip_at_device_scale(self):
        """scene.render() (tree PNG export) draws the strip too: amber pixels appear in the rendered image."""
        from qtpy.QtGui import QImage, QPainter
        v = _view()
        v.set_badge_detail("all")
        rect = v.scene().itemsBoundingRect().adjusted(-20, -20, 40, 20)
        img = QImage(int(rect.width()), int(rect.height()), QImage.Format_ARGB32)
        img.fill(Qt.black)
        p = QPainter(img)
        v.scene().render(p, source=rect)
        p.end()
        assert any(_is_amber(img.pixelColor(x, y)) for y in range(img.height()) for x in range(img.width()))


# ---------------------------------------------------------------------------------------------- Display controls + QSettings
@pytest.fixture
def win(tmp_path):
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w._settings = QSettings(str(tmp_path / "t.ini"), QSettings.IniFormat)
    yield w
    w.close()
    w.deleteLater()


class TestDisplayControlsAndSettings:
    def test_defaults_are_all_families_12px_auto_100(self, win):
        win._settings.clear()
        win._load_badge_settings()
        fams, size, detail, intensity = win._display_opts_panel.badge_state()
        assert fams == frozenset(bd.FAMILIES) and size == 12 and detail == "auto" and intensity == 100
        tw = win._tree_widget
        assert (tw.badge_families(), tw.badge_size(), tw.badge_detail(), tw.badge_intensity()) == (
            frozenset(bd.FAMILIES), 12, "auto", 100)

    def test_controls_drive_the_tree_and_persist(self, win):
        panel = win._display_opts_panel
        panel._badge_size_slider.setValue(16)
        panel._badge_detail_combo.setCurrentIndex(panel._badge_detail_combo.findData("warnings"))
        panel._badge_checks["context"].setChecked(False)
        panel._badge_intensity_slider.setValue(70)
        tw = win._tree_widget
        assert tw.badge_size() == 16 and tw.badge_detail() == "warnings" and tw.badge_intensity() == 70
        assert tw.badge_families() == frozenset({"tier", "review", "caveat"})
        s = win._settings
        s.sync()
        assert s.value("tree/badges/size", type=int) == 16
        assert s.value("tree/badges/detail") == "warnings"
        assert s.value("tree/badges/intensity", type=int) == 70
        assert "context" not in str(s.value("tree/badges/families"))

    def test_settings_round_trip(self, win):
        panel = win._display_opts_panel
        panel.set_badge_state({"tier", "caveat"}, 18, "hidden", 55)
        win._save_badge_settings()
        panel.set_badge_state(set(bd.FAMILIES), 12, "auto", 100)
        win._load_badge_settings()
        assert panel.badge_state() == (frozenset({"tier", "caveat"}), 18, "hidden", 55)
        assert win._tree_widget.badge_detail() == "hidden" and win._tree_widget.badge_size() == 18

    def test_garbled_settings_fall_back_to_defaults(self, win):
        s = win._settings
        s.setValue("tree/badges/families", "nonsense")
        s.setValue("tree/badges/size", "huge")
        s.setValue("tree/badges/detail", "zzz")
        s.setValue("tree/badges/intensity", -5)
        win._load_badge_settings()
        fams, size, detail, intensity = win._display_opts_panel.badge_state()
        assert fams == frozenset(bd.FAMILIES) and size == 12 and detail == "auto" and intensity == bd.INTENSITY_MIN

    def test_all_four_detail_modes_offered(self, win):
        c = win._display_opts_panel._badge_detail_combo
        assert [c.itemData(i) for i in range(c.count())] == ["auto", "all", "warnings", "hidden"]


# ---------------------------------------------------------------------------------------------- Legend vs a fixture file
class TestLegendFollowsTheFile:
    def test_counts_come_from_the_loaded_tree(self):
        v = _view()
        c = v.badge_state_counts()
        assert c[("tier", 1)] == 2 and c[("tier", 2)] == 2 and c[("tier", 3)] == 2    # root+Reg, Metazoa+Conf, Flag+Dec
        assert c[("context", "regional")] == 1 and c[("context", "flagged")] == 1
        assert c[("caveat", "conflicted")] == 1 and c[("caveat", "deconvolved")] == 1
        assert ("context", "fossil") not in c and ("review", "rejected") not in c
        v.set_review_marks({"10": "rejected", "11": "rejected"})
        assert v.badge_state_counts()[("review", "rejected")] == 2

    def test_legend_lists_exactly_the_entries_present_in_the_fixture(self):
        from fillet.gui.main_window import ColorLegendPanel
        v = _view()
        panel = ColorLegendPanel()
        panel.set_color_mode("damage")
        panel.set_badge_counts(v.badge_state_counts())
        present = {f"badge:{f}/{s}" for (f, s) in v.badge_state_counts()}
        assert {n for n in panel._img_names if n.startswith("badge:")} == present
        txt = panel._text.toPlainText()
        assert "Fossil / palaeo" not in txt and "Contaminant" not in txt          # absent in this file
        panel.set_show_all_entries(True)
        assert len([n for n in panel._img_names if n.startswith("badge:")]) == sum(len(bd.STATES[f]) for f in bd.FAMILIES)

    def test_main_window_feeds_legend_counts_after_review_mark_change(self, win):
        win._tree_data = _fixture_tree()
        win._samples = ["S1"]
        win._tree_widget.load_tree(win._tree_data, ["S1"])
        win._tree_widget.set_review_marks({"10": "uncertain"})
        win._update_legend_badge_counts()
        assert "badge:review/uncertain" in win._legend_panel._img_names
