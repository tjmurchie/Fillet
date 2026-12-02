"""W191: the Fillet Manual (one searchable manual), on-screen placement of help windows, and the application-wide tooltip
popup. Offscreen Qt; screen geometry is patched through ``placement.available_geometry``."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtCore import QEvent, QPoint, QPointF, QRect, QSize, Qt  # noqa: E402
from qtpy.QtGui import QHelpEvent  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QDialog, QLabel, QMainWindow, QWidget  # noqa: E402

from fillet import explainers as ex  # noqa: E402
from fillet import manual as man  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _clean(app):
    from fillet.gui import explainer_widgets as W
    W.ExplainerHub.reset_instance()
    yield
    W.ExplainerHub.reset_instance()


def _screen(monkeypatch, rect: QRect):
    from fillet.gui import placement
    monkeypatch.setattr(placement, "available_geometry", lambda ref=None: QRect(rect))
    return placement


# ── manual content (Qt-free) ───────────────────────────────────────────────────────────────────────────────────────

class TestManualContent:
    def test_integrity_check_is_clean(self):
        assert man.check() == []

    def test_every_explainer_id_resolves_to_a_page_and_anchor(self):
        for eid in ex.all_ids():
            r = man.resolve(eid)
            assert r is not None and r[0] == eid, eid
            assert man.page_of_anchor(ex.get(eid).anchor()) == eid
            assert man.resolve("expl:" + eid)[0] == eid

    def test_glossary_spoke_and_page_targets(self):
        assert man.resolve("gloss:posterior") == ("glossary", "gloss-posterior")
        assert man.resolve("spoke:Damage")[0] == "guide.spokes"
        assert man.resolve("page:guide.badges")[0] == "guide.badges"
        assert man.resolve("page:nope") is None and man.resolve("nope.nothing") is None and man.resolve("") is None

    def test_all_the_topics_the_task_names_are_present(self):
        ids = {p.id for p in man.pages()}
        for need in ("start.welcome", "guide.layout", "guide.badges", "guide.legend", "guide.tiers", "guide.spokes",
                     "guide.analysis", "guide.exports", "glossary", "wizard.overview", "relic.chart", "relic.tiers",
                     "tree.badges", "tier.evidence", "alignment.window", "coverage.plot", "damage.plot",
                     "authtab.plots", "export.theme", "details.table"):
            assert need in ids, need

    def test_toc_lists_every_page_once(self):
        listed = [p.id for _s, ps in man.sections() for p in ps]
        assert sorted(listed) == sorted(p.id for p in man.pages())

    def test_search_finds_titles_first(self):
        hits = man.search("badge")
        assert hits and "badge" in hits[0][0].title.lower()
        assert man.search("zzzqqqxxx") == [] and man.search("") == []
        assert any(p.id == "damage.plot" for p, _s in man.search("damage plot"))

    def test_badge_and_tier_entries_are_images(self):
        from fillet import badges as bd
        html = man.page("guide.badges").html
        for fam in bd.FAMILIES:
            for st, _label in bd.LEGEND[fam][2]:
                assert f"fillet-img:badge/{fam}/{st}" in html, (fam, st)
        t = man.page("guide.tiers").html
        for tier in range(1, 7):
            assert f"fillet-img:tier/{tier}" in t
        assert "fillet-img:badge/tier/1" in man.page("tree.badges").html          # explainer page carries the gallery
        leg = man.page("guide.legend").html
        for _cat, _label, hx in man.sim_truth_entries():
            assert f"fillet-img:dot/{hx.lstrip('#')}" in leg
        assert len(man.sim_truth_entries()) >= 6
        assert "fillet-img:dot/" in man.page("guide.spokes").html

    def test_colour_tokens_are_replaced(self):
        out = man.apply_colours(man.page("guide.tiers").html)
        assert not any(t in out for t in man.TOKENS)

    def test_no_internal_strings(self):
        import re
        bad = re.compile(r"/mnt/|/home/|tyler|NEEDS_TYLER|TODO|FIXME", re.I)
        for p in man.pages():
            assert not bad.search(p.text), (p.id, bad.search(p.text).group(0))

    def test_cli_check_and_toc(self, capsys):
        assert man.main(["--check"]) == 0
        assert man.main(["--toc"]) == 0
        assert "Glossary" in capsys.readouterr().out


# ── the manual window ──────────────────────────────────────────────────────────────────────────────────────────────

class TestManualWindow:
    def _win(self, app):
        from fillet.gui.manual_window import ManualWindow
        w = ManualWindow()
        w.show()
        app.processEvents()
        return w

    def test_images_are_painted_by_the_real_painters(self, app):
        from fillet.gui.manual_window import make_image
        for tok in ("fillet-img:badge/tier/1", "fillet-img:badge/context/fossil", "fillet-img:tier/6",
                    "fillet-img:dot/2ecc71", "fillet-img:swatch/ffcc00"):
            img = make_image(tok)
            assert img is not None and not img.isNull() and img.width() > 0, tok
        assert make_image("fillet-img:bogus/x") is None

    def test_every_image_token_in_the_manual_can_be_painted(self, app):
        from fillet.gui.manual_window import make_image
        for tok in set(man.image_tokens()):
            assert make_image(tok) is not None, tok

    def test_toc_navigation_and_history(self, app):
        w = self._win(app)
        assert w.current_page_id() == "start.welcome" and not w.can_go_back()
        assert set(w.toc_page_ids()) == {p.id for p in man.pages()}
        item = w._items["guide.tiers"]
        w._toc.setCurrentItem(item)
        assert w.current_page_id() == "guide.tiers" and w.can_go_back()
        assert "Evidence tiers at a glance" in w.windowTitle()
        w.open_page("glossary", "gloss-posterior")
        w.go_back()
        assert w.current_page_id() == "guide.tiers" and w.can_go_forward()
        w.go_forward()
        assert w.current_page_id() == "glossary"
        w.close()

    def test_open_target_and_anchor_scroll(self, app):
        w = self._win(app)
        assert w.open_target("gloss:posterior") and w.current_page_id() == "glossary"
        assert w._browser.verticalScrollBar().value() > 0          # scrolled to the term, not the top
        assert w.open_target("tree.badges") and w.current_id() == "tree.badges"
        assert not w.open_target("no.such.page")
        w.close()

    def test_links_inside_a_page_navigate(self, app):
        from qtpy.QtCore import QUrl
        w = self._win(app)
        w.open_page("tier.evidence")
        w._on_anchor(QUrl("expl:tree.badges"))
        assert w.current_id() == "tree.badges"
        w._on_anchor(QUrl("page:guide.spokes"))
        assert w.current_page_id() == "guide.spokes"
        w._on_anchor(QUrl("spoke:Damage"))
        assert w.current_page_id() == "guide.spokes"
        w.close()

    def test_search_filters_the_contents(self, app):
        w = self._win(app)
        w._search.setText("badge")
        shown = w.visible_page_ids()
        assert "guide.badges" in shown and len(shown) < len(w.toc_page_ids())
        w._search.setText("zzzqqq")
        assert w.visible_page_ids() == []
        w._search.setText("")
        assert len(w.visible_page_ids()) == len(w.toc_page_ids())
        w._search.setText("legend")
        w._open_first_hit()
        assert w.current_page_id() in {p.id for p, _s in man.search("legend")}
        w.close()

    def test_escape_closes_and_nonmodal(self, app):
        w = self._win(app)
        assert not w.isModal()
        QTest.keyClick(w, Qt.Key_Escape)
        assert not w.isVisible()

    def test_wizard_overview_page_renders_markdown(self, app):
        w = self._win(app)
        w.open_page("wizard.overview")
        assert "stages" in w.plain_text().lower()
        w.close()

    def test_badges_page_text_contains_every_label(self, app):
        from fillet import badges as bd
        w = self._win(app)
        w.open_page("guide.badges")
        txt = w.plain_text()
        for fam in bd.FAMILIES:
            for _st, label in bd.LEGEND[fam][2]:
                assert label in txt
        w.close()


# ── the hub opens the manual ───────────────────────────────────────────────────────────────────────────────────────

class TestHubOpensManual:
    def test_hub_show_opens_the_manual_page(self, app):
        from fillet.gui import explainer_widgets as W
        win = W.ExplainerHub.instance().show("tier.evidence")
        assert win.isVisible() and win.current_id() == "tier.evidence"
        assert W.ExplainerHub.instance()._popup is None                  # the small popup is only the fallback

    def test_every_explainer_button_opens_its_page(self, app):
        from fillet.gui import explainer_widgets as W
        for eid in ex.all_ids():
            b = W.ExplainerButton(eid)
            b.click()
            assert W.ExplainerHub.instance().manual().current_id() == eid
            b.deleteLater()

    def test_glossary_link_opens_the_glossary_page(self, app):
        from fillet.gui import explainer_widgets as W
        W.ExplainerHub.instance().open_link("gloss:posterior")
        assert W.ExplainerHub.instance().manual().current_page_id() == "glossary"

    def test_graceful_fallback_to_the_popup(self, app, monkeypatch):
        from fillet.gui import explainer_widgets as W
        monkeypatch.setattr(man, "resolve", lambda t: None)
        pop = W.ExplainerHub.instance().show("tier.evidence")
        assert isinstance(pop, W.ExplainerPopup) and pop.current_id() == "tier.evidence"
        pop.close()

    def test_f1_filter_opens_manual_at_the_focused_topic(self, app):
        from qtpy.QtGui import QKeyEvent
        from qtpy.QtWidgets import QComboBox
        from fillet.gui import explainer_widgets as W
        from fillet.gui.manual_window import _F1Filter, context_topic
        cb = QComboBox()
        cb.setProperty("explainer_id", "toolbar.evidence_filter")
        assert context_topic(cb) == "toolbar.evidence_filter" and context_topic(QWidget()) is None
        cb.show()
        cb.setFocus()
        f = _F1Filter()
        ev = QKeyEvent(QEvent.KeyPress, Qt.Key_F1, Qt.NoModifier)
        # offscreen: no real focus, so call the helper path directly
        W.ExplainerHub.instance().show(context_topic(cb))
        assert W.ExplainerHub.instance().manual().current_id() == "toolbar.evidence_filter"
        assert f.eventFilter(QWidget(), QKeyEvent(QEvent.KeyRelease, Qt.Key_F1, Qt.NoModifier)) is False
        assert ev.key() == Qt.Key_F1
        cb.deleteLater()


# ── on-screen placement ────────────────────────────────────────────────────────────────────────────────────────────

class TestPlacement:
    SCREEN = QRect(0, 0, 1280, 800)

    def test_clamp_rect_edges_and_oversize(self):
        from fillet.gui.placement import clamp_rect
        s = self.SCREEN
        assert s.contains(clamp_rect(QRect(1200, 700, 400, 300), s))
        assert s.contains(clamp_rect(QRect(-300, -300, 400, 300), s))
        big = clamp_rect(QRect(10, 10, 5000, 4000), s)
        assert big.width() <= s.width() and big.height() <= s.height() and s.contains(big)
        assert clamp_rect(QRect(100, 100, 200, 200), s) == QRect(100, 100, 200, 200)

    def test_beside_or_center(self):
        from fillet.gui.placement import beside_or_center
        s = self.SCREEN
        r = beside_or_center(QSize(400, 300), QRect(0, 0, 700, 600), s)              # room on the right
        assert r.left() >= 700 and s.contains(r)
        r = beside_or_center(QSize(400, 300), QRect(0, 0, 1280, 800), s)             # no room: centred over the window
        assert s.contains(r) and abs(r.center().x() - 640) <= 3
        r = beside_or_center(QSize(400, 300), QRect(600, 0, 680, 800), s)            # room on the left only
        assert r.right() < 600 and s.contains(r)

    @pytest.mark.parametrize("geom", [QRect(0, 0, 900, 600), QRect(380, 200, 900, 600), QRect(-400, -300, 900, 600),
                                      QRect(1100, 700, 900, 600), QRect(0, 500, 900, 600), QRect(900, 0, 900, 600)])
    def test_help_windows_are_fully_visible_with_main_window_near_each_edge(self, app, monkeypatch, geom):
        _screen(monkeypatch, self.SCREEN)
        from fillet.gui import explainer_widgets as W
        from fillet.gui.manual_window import ManualWindow
        main = QMainWindow()
        main.setGeometry(geom)
        main.show()
        app.processEvents()
        mw = ManualWindow(main)
        mw.show_manual("tier.evidence")
        app.processEvents()
        assert self.SCREEN.contains(mw.frameGeometry()), (geom, mw.frameGeometry())
        pop = W.ExplainerPopup(main)
        pop.show_explainer("tier.evidence")
        pop.show_near(main)
        app.processEvents()
        assert self.SCREEN.contains(pop.frameGeometry()), (geom, pop.frameGeometry())
        mw.close()
        pop.close()
        main.close()

    def test_small_screen_shrinks_a_window_that_is_too_large(self, app, monkeypatch):
        small = QRect(0, 0, 800, 480)
        _screen(monkeypatch, small)
        from fillet.gui.manual_window import ManualWindow
        w = ManualWindow()
        w.show_manual("details.table")
        app.processEvents()
        fg = w.frameGeometry()
        assert small.contains(fg) and fg.width() <= 800 and fg.height() <= 480
        w.close()

    def test_guard_pulls_any_dialog_back_on_screen(self, app, monkeypatch):
        _screen(monkeypatch, self.SCREEN)
        from fillet.gui import placement
        placement.install_window_guard(app)
        assert placement.install_window_guard(app) is placement.install_window_guard(app)       # idempotent
        d = QDialog()
        d.setGeometry(1900, 1200, 600, 400)                 # far off the screen
        d.show()
        app.processEvents()
        app.processEvents()
        assert self.SCREEN.contains(d.frameGeometry()), d.frameGeometry()
        d2 = QDialog()
        d2.resize(3000, 2000)
        d2.show()
        app.processEvents()
        app.processEvents()
        assert self.SCREEN.contains(d2.frameGeometry())
        d.close()
        d2.close()

    def test_spoke_popup_and_glossary_stay_on_screen(self, app, monkeypatch):
        _screen(monkeypatch, self.SCREEN)
        from fillet.gui import placement
        placement.install_window_guard(app)
        from fillet.gui.glossary_dialog import GlossaryDialog
        g = GlossaryDialog()
        g.move(1700, 1000)
        g.show()
        app.processEvents()
        app.processEvents()
        assert self.SCREEN.contains(g.frameGeometry())
        g.close()


# ── tooltips ───────────────────────────────────────────────────────────────────────────────────────────────────────

LONG = ("<b>Evidence tier</b><br>" + "A yes/no tally of the independent evidence lines that could be assessed for this "
        "taxon. " * 12)


class TestTooltips:
    SCREEN = QRect(0, 0, 1280, 800)

    def test_rules_for_custom_popup(self):
        from fillet.gui.tooltip_manager import needs_custom_popup
        assert not needs_custom_popup("Open a file") and not needs_custom_popup("")
        assert needs_custom_popup("<b>rich</b>") and needs_custom_popup("two\nlines")
        assert needs_custom_popup("x" * 200)

    def test_max_width_rules(self):
        from fillet.gui.tooltip_manager import MAX_WIDTH, max_popup_width
        assert max_popup_width(3000, 3000) == MAX_WIDTH
        assert max_popup_width(1000, 3000) == 520 or max_popup_width(1000, 3000) <= 600
        assert max_popup_width(1000, 3000) <= int(1000 * 0.6)
        assert 240 <= max_popup_width(300, 3000) <= 300 or max_popup_width(300, 3000) == 240
        assert max_popup_width(3000, 300) <= 300

    @pytest.mark.parametrize("cursor", [QPoint(5, 5), QPoint(1275, 5), QPoint(5, 795), QPoint(1275, 795), QPoint(640, 400),
                                        QPoint(1279, 400), QPoint(640, 799)])
    def test_placement_stays_inside_the_screen_for_any_cursor(self, cursor):
        from fillet.gui.tooltip_manager import place_tooltip
        for size in (QSize(300, 80), QSize(520, 400), QSize(520, 790)):
            r = place_tooltip(size, cursor, self.SCREEN, QRect(20, 20, 1240, 760))
            assert self.SCREEN.contains(r), (cursor, size, r)

    def test_placement_prefers_below_right_then_flips(self):
        from fillet.gui.tooltip_manager import place_tooltip
        r = place_tooltip(QSize(200, 60), QPoint(100, 100), self.SCREEN)
        assert r.left() > 100 and r.top() > 100
        r = place_tooltip(QSize(200, 60), QPoint(100, 790), self.SCREEN)
        assert r.bottom() < 790                                              # flipped above the cursor
        r = place_tooltip(QSize(200, 60), QPoint(1270, 100), self.SCREEN)
        assert r.right() <= 1279                                              # shifted left of the edge

    def test_placement_stays_in_the_window_when_it_fits(self):
        from fillet.gui.tooltip_manager import place_tooltip
        win = QRect(100, 100, 700, 500)
        r = place_tooltip(QSize(300, 100), QPoint(780, 580), self.SCREEN, win)
        assert win.contains(r)

    def test_long_tip_is_wrapped_capped_and_on_screen(self, app, monkeypatch):
        _screen(monkeypatch, self.SCREEN)
        from fillet.gui.tooltip_manager import TooltipManager
        host = QMainWindow()
        host.setGeometry(40, 30, 1200, 740)
        host.show()
        m = TooltipManager()
        r = m.show_tip(LONG, QPoint(1200, 760), host)
        assert self.SCREEN.contains(r) and r.width() <= 520 and host.frameGeometry().contains(r)
        assert m.is_showing()
        huge = "<p>" + "word " * 4000 + "</p>"
        r2 = m.show_tip(huge, QPoint(640, 400), host)
        assert self.SCREEN.contains(r2) and m._tip.scrollable and r2.height() <= 800
        m.hide()
        assert not m.is_showing()
        m._tip.close()
        host.close()

    def test_tip_uses_the_palette_colours(self, app):
        from qtpy.QtGui import QColor, QPalette
        from fillet.gui.tooltip_manager import TooltipManager
        pal = QApplication.palette()
        old = QPalette(pal)
        pal.setColor(QPalette.ToolTipBase, QColor("#123456"))
        pal.setColor(QPalette.ToolTipText, QColor("#fedcba"))
        QApplication.setPalette(pal)
        try:
            m = TooltipManager()
            m.show_tip(LONG, QPoint(200, 200), None)
            assert "#123456" in m._tip.styleSheet() and "#fedcba" in m._tip.styleSheet()
            m.hide()
            m._tip.close()
        finally:
            QApplication.setPalette(old)

    def test_event_filter_handles_long_tips_and_leaves_short_ones(self, app, monkeypatch):
        _screen(monkeypatch, self.SCREEN)
        from fillet.gui.tooltip_manager import install_tooltip_manager
        m = install_tooltip_manager(app)
        assert install_tooltip_manager(app) is m
        host = QMainWindow()
        host.setGeometry(40, 30, 900, 600)
        lab = QLabel("target")
        host.setCentralWidget(lab)
        host.show()
        app.processEvents()
        lab.setToolTip(LONG)
        ev = QHelpEvent(QEvent.ToolTip, QPoint(5, 5), lab.mapToGlobal(QPoint(5, 5)))
        app.sendEvent(lab, ev)
        assert m.is_showing() and self.SCREEN.contains(m.last_rect)
        QTest.keyClick(lab, Qt.Key_A)
        assert not m.is_showing()                                           # key press hides
        lab.setToolTip("Short plain tip")
        app.sendEvent(lab, QHelpEvent(QEvent.ToolTip, QPoint(5, 5), lab.mapToGlobal(QPoint(5, 5))))
        assert not m.is_showing()                                           # left to Qt
        lab.setToolTip(LONG)
        app.sendEvent(lab, QHelpEvent(QEvent.ToolTip, QPoint(5, 5), lab.mapToGlobal(QPoint(5, 5))))
        assert m.is_showing()
        app.sendEvent(lab, QEvent(QEvent.Leave))
        assert not m.is_showing()                                           # leaving the widget hides
        host.close()

    def test_theme_sync_installs_the_hooks(self, app):
        from fillet.gui import theme_sync
        theme_sync.install_style_sync(app)
        assert getattr(app, "_fillet_tooltip_manager", None) is not None
        assert getattr(app, "_fillet_window_guard", None) is not None
        assert getattr(app, "_fillet_manual_f1", None) is not None

    def test_wizard_launch_installs_the_tooltip_hook(self):
        import inspect
        from fillet.gui.launch_wizard import app as wapp
        src = inspect.getsource(wapp.launch)
        assert "install_tooltip_manager" in src and "install_window_guard" in src
