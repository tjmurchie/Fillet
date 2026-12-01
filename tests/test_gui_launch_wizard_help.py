"""Offscreen tests of the embedded help: help panel (link routing, history, glossary linking, excerpts, follow focus, full
manual), the option popover, the pipeline diagram and the Welcome page."""
from __future__ import annotations

import os
import shutil

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPoint, QSettings, QUrl, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLineEdit, QWidget  # noqa: E402

from fillet.gui.launch_wizard import window as window_module  # noqa: E402
from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.page_compute import ComputePage  # noqa: E402
from fillet.gui.launch_wizard.page_welcome import WelcomePage  # noqa: E402
from fillet.gui.launch_wizard.widgets import help_panel as help_module  # noqa: E402
from fillet.gui.launch_wizard.widgets.help_panel import HelpPanel, option_id_of  # noqa: E402
from fillet.gui.launch_wizard.widgets.pipeline_diagram import PipelineDiagram  # noqa: E402
from fillet.gui.launch_wizard.widgets.popover import OptionPopover  # noqa: E402
from fillet.gui.launch_wizard.widgets.scroll_page import WizardPageBase  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import helpcore  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _follow_focus_default():
    """Every test starts from the default: "Follow focus" on."""
    QSettings("TackleBox", "Fillet").setValue(help_module.FOLLOW_FOCUS_KEY, True)
    yield


@pytest.fixture
def opened_urls(monkeypatch):
    """Replace QDesktopServices.openUrl in the help panel module and record what would have been opened."""
    seen = []

    class _Fake:
        @staticmethod
        def openUrl(url):  # noqa: N802
            seen.append(url.toString())
            return True

    monkeypatch.setattr(help_module, "QDesktopServices", _Fake)
    return seen


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


# ------------------------------------------------------------------------------------------- help panel: routing

def test_help_link_routes_to_a_stage_excerpt():
    panel = HelpPanel()
    panel.show_topic("welcome")
    assert panel.route_link("fillet-help:stage3") is True
    assert panel.current == "topic:stage3"
    assert "LAST" in panel.plain_text()
    assert panel.heading_text() == "From the manual"


def test_help_link_with_an_unknown_topic_changes_nothing():
    panel = HelpPanel()
    panel.show_topic("samples")
    assert panel.route_link("fillet-help:no_such_topic") is False
    assert panel.route_link("fillet-option:no-such-option") is False
    assert panel.route_link("fillet-glossary:no-such-term") is False
    assert panel.route_link("mailto:someone") is False
    assert panel.current == "topic:samples"


def test_option_link_shows_the_option_card():
    panel = HelpPanel()
    panel.show_topic("advanced")
    assert panel.route_link("fillet-option:min-kraken-unique-kmers")
    assert panel.current == "option:min-kraken-unique-kmers"
    assert "Screening strictness" in panel.plain_text()
    assert panel.heading_text() == "About this setting"


def test_glossary_link_shows_the_definition():
    panel = HelpPanel()
    panel.show_topic("welcome")
    assert panel.route_link("fillet-glossary:run-profile")
    assert panel.current == "glossary:run-profile"
    assert "records every choice" in panel.plain_text()


def test_anchor_click_goes_through_the_same_router():
    panel = HelpPanel()
    panel.show_topic("welcome")
    panel._on_anchor(QUrl("fillet-help:stage1"))
    assert panel.current == "topic:stage1"


def test_legacy_topic_and_option_schemes_still_route():
    panel = HelpPanel()
    assert panel.route_link("topic:samples") and panel.current == "topic:samples"
    assert panel.route_link("option:min-kraken-unique-kmers") and panel.current == "option:min-kraken-unique-kmers"


def test_external_link_is_opened_with_the_desktop_services(opened_urls):
    panel = HelpPanel()
    assert panel.route_link("https://example.org/page")
    assert opened_urls == ["https://example.org/page"]


def test_glossary_topic_lists_every_term():
    panel = HelpPanel()
    assert panel.show_topic("glossary")
    assert panel.current == "topic:glossary"
    text = panel.plain_text()
    assert "Run profile" in text and "Evidence tier" in text


# ------------------------------------------------------------------------------------------- help panel: history

def test_back_and_forward_walk_the_history():
    panel = HelpPanel()
    panel.show_topic("samples")
    panel.show_topic("databases")
    panel.route_link("fillet-help:stage2")
    assert panel.history_keys()[-3:] == ["topic:samples", "topic:databases", "topic:stage2"]
    assert panel.can_go_back() and not panel.can_go_forward()
    panel.go_back()
    assert panel.current == "topic:databases" and panel.can_go_forward()
    panel.go_back()
    assert panel.current == "topic:samples"
    panel.go_forward()
    assert panel.current == "topic:databases"
    panel.show_topic("compute")                       # a new entry drops the forward history
    assert not panel.can_go_forward()
    assert panel.history_keys()[-1] == "topic:compute"
    assert "topic:stage2" not in panel.history_keys()


def test_back_forward_buttons_follow_the_history():
    panel = HelpPanel()
    panel.show_topic("samples")
    assert not panel._back.isEnabled() and not panel._forward.isEnabled()
    panel.show_topic("mode")
    assert panel._back.isEnabled()
    panel._back.click()
    assert panel.current == "topic:samples" and panel._forward.isEnabled()
    panel._forward.click()
    assert panel.current == "topic:mode"


def test_showing_the_same_topic_twice_adds_one_entry():
    panel = HelpPanel()
    panel.show_topic("samples")
    n = len(panel.history_keys())
    panel.show_topic("samples")
    assert len(panel.history_keys()) == n


# ------------------------------------------------------------------------------------------- help panel: glossary linking

def test_topic_text_gets_glossary_links_on_first_occurrence_only():
    panel = HelpPanel()
    panel.show_topic("welcome")
    source = panel.source_markdown()
    assert source.count("(fillet-glossary:run-profile)") == 1
    assert source.count("(fillet-glossary:launch-script)") == 1
    assert "[run profile](fillet-glossary:run-profile)" in source


def test_excerpt_text_gets_glossary_links():
    panel = HelpPanel()
    assert panel.show_excerpt("stage1")
    assert "(fillet-glossary:" in panel.source_markdown()
    assert panel.current == "excerpt:stage1"


def test_option_card_has_links_and_the_effective_default():
    state = WizardState(workflow="batch")
    state.set_option("min-kraken-unique-kmers", 120)
    panel = HelpPanel()
    panel.set_state_provider(lambda: state)
    rec = state.catalogue.find("min-kraken-unique-kmers")
    panel.show_option(rec)
    text = panel.plain_text()
    assert "Default." in text and "built in" in text
    assert "Recommended." in text
    assert "(fillet-help:" in panel.source_markdown()           # the manual link of the card


# ------------------------------------------------------------------------------------------- help panel: manual excerpt

def test_read_the_full_section_shows_the_excerpt():
    panel = HelpPanel()
    panel.show_topic("samples")
    assert panel.excerpt_topic() == "samples"
    panel._excerpt_button.click()
    assert panel.current == "excerpt:samples"
    assert panel.excerpt_topic() is None                        # already the excerpt: the button is hidden
    assert "metadata" in panel.plain_text().lower()
    panel.go_back()
    assert panel.current == "topic:samples"


def test_welcome_maps_to_the_overview_excerpt():
    panel = HelpPanel()
    panel.show_topic("welcome")
    assert panel.excerpt_topic() == "overview"
    panel._excerpt_button.click()
    assert panel.current == "excerpt:overview"


def test_option_card_offers_its_manual_topic():
    panel = HelpPanel()
    rec = load_catalogue().find("min-kraken-unique-kmers")
    panel.show_option(rec)
    assert panel.excerpt_topic() == helpcore.excerpt_topic_of(rec)
    panel._excerpt_button.click()
    assert panel.current.startswith("excerpt:")


def test_page_without_an_excerpt_hides_the_button():
    panel = HelpPanel()
    panel.show_topic("no_such_topic")
    assert panel.excerpt_topic() is None


def test_open_the_full_manual_uses_the_repository_manual_when_present(opened_urls):
    panel = HelpPanel()
    panel.open_full_manual()
    assert opened_urls and opened_urls[0].startswith("file://") and opened_urls[0].endswith("FILLET_MANUAL.md")
    assert panel.last_opened_url == opened_urls[0]


def test_open_the_full_manual_falls_back_to_the_repository_address(opened_urls, monkeypatch):
    monkeypatch.setattr(helpcore, "repository_root", lambda: None)
    panel = HelpPanel()
    panel._manual_button.click()
    assert opened_urls == [helpcore.repository_url()]
    assert opened_urls[0].startswith("https://")


# ------------------------------------------------------------------------------------------- help panel: strip and focus

def test_strip_highlights_the_page_stage_and_dims_skipped_stages():
    panel = HelpPanel()
    panel.set_stage(3)
    assert panel.strip.current_key() == "stage3"
    panel.set_workflow("classify")
    assert panel.strip.active_keys() == ["stage4", "stage5"]
    panel.set_stage(None)
    assert panel.strip.current_key() is None


def test_strip_click_shows_the_stage_topic():
    panel = HelpPanel()
    panel.resize(340, 400)
    panel.show()
    try:
        rect = panel.strip.stage_rect("stage2")
        QTest.mouseClick(panel.strip, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, rect.center().toPoint())
        assert panel.current == "topic:stage2"
    finally:
        panel.close()


class _FocusPage(WizardPageBase):
    PAGE_KEY = "advanced"
    TITLE = "Test"

    def __init__(self):
        super().__init__()
        self.edit = QLineEdit()
        self.edit.setProperty("option_id", "min-kraken-unique-kmers")
        self.plain = QLineEdit()
        self.content_layout().addWidget(self.edit)
        self.content_layout().addWidget(self.plain)


def test_option_id_is_found_through_parents():
    page = _FocusPage()
    assert option_id_of(page.edit) == "min-kraken-unique-kmers"
    assert option_id_of(page.plain) == ""
    assert option_id_of(None) == ""


@pytest.fixture
def focus_page():
    page = _FocusPage()
    page.resize(900, 600)
    page.show()
    QApplication.processEvents()
    yield page
    page.close()


def test_follow_focus_shows_the_card_of_the_focused_setting_after_a_pause(focus_page):
    page = focus_page
    panel = page.help_panel
    panel.set_follow_focus(True)
    panel.show_topic("advanced")
    n = len(panel.history_keys())
    panel._on_focus_changed(None, page.edit)
    assert panel.current == "topic:advanced"                    # debounced: nothing yet
    assert panel._focus_timer.isActive()
    panel._focus_timer.stop()
    panel._apply_focus()
    assert panel.current == "option:min-kraken-unique-kmers"
    assert len(panel.history_keys()) == n                       # following focus does not fill the history


def test_follow_focus_off_and_other_widgets_are_ignored(focus_page):
    page = focus_page
    panel = page.help_panel
    panel.set_follow_focus(False)
    panel._on_focus_changed(None, page.edit)
    assert not panel._focus_timer.isActive()
    panel.set_follow_focus(True)
    panel._on_focus_changed(None, page.plain)                   # no option id
    assert not panel._focus_timer.isActive()
    outside = QLineEdit()
    outside.setProperty("option_id", "bam")
    panel._on_focus_changed(None, outside)                      # not on this page
    assert not panel._focus_timer.isActive()


def test_follow_focus_choice_is_remembered():
    panel = HelpPanel()
    panel.set_follow_focus(False)
    assert QSettings("TackleBox", "Fillet").value(help_module.FOLLOW_FOCUS_KEY) in (False, "false")
    assert HelpPanel().follow_focus() is False
    panel.set_follow_focus(True)
    assert HelpPanel().follow_focus() is True


def test_themes_give_readable_link_colours():
    for theme, light in (("Dark Navy", False), ("Light Classic", True)):
        tk = style.tokens(theme)
        assert help_module.link_colour(tk) == tk["link"]
        assert (tk["link"] == "#0b5cad") == light


def _anchor_colours(browser):
    """Set of foreground colours (hex) of the link fragments of a text browser."""
    colours = set()
    block = browser.document().begin()
    while block.isValid():
        it = block.begin()
        while not it.atEnd():
            fmt = it.fragment().charFormat()
            if fmt.isAnchor():
                colours.add(fmt.foreground().color().name().lower())
            it += 1
        block = block.next()
    return colours


def test_help_text_takes_the_colours_of_the_window_theme_once_shown():
    from qtpy.QtGui import QPalette
    win = FilletLaunchWizard(WizardState(workflow="batch"), validate_fn=_no_validation, theme="Light Classic")
    try:
        win.resize(1280, 800)
        win.show()
        QApplication.processEvents()
        panel = win.current_page().help_panel
        tk = style.tokens("Light Classic")
        pal = panel._body.palette()
        assert pal.color(QPalette.ColorRole.Text).name().lower() == tk["text"].lower()
        assert pal.color(QPalette.ColorRole.Link).name().lower() == tk["link"].lower()
        assert pal.color(QPalette.ColorRole.Base).name().lower() == tk["panel"].lower()
        panel.show_topic("welcome")                                  # its text has glossary links
        colours = _anchor_colours(panel._body)
        assert colours and colours == {tk["link"].lower()}
        rec = load_catalogue().find("min-kraken-unique-kmers")
        win.current_page().show_option_help(rec, win.current_page().help_panel)   # popover next to a visible widget
        pop = win.current_page().popover()
        assert _anchor_colours(pop._body) == {tk["link"].lower()}
        pop.close()
    finally:
        win.close_forced()


def test_code_blocks_are_monospace_and_tables_have_borders():
    panel = HelpPanel()
    panel._show("topic:x", "Text\n\n```\nfillet batch --x\n```\n\n| a | b |\n|---|---|\n| 1 | 2 |\n", "t")
    doc = panel._body.document()
    block = doc.begin()
    found_code = False
    while block.isValid():
        if "fillet batch" in block.text():
            found_code = True
            assert block.begin().fragment().charFormat().fontFixedPitch()
        block = block.next()
    assert found_code
    from qtpy.QtGui import QTextTable
    tables = [f for f in doc.rootFrame().childFrames() if isinstance(f, QTextTable)]
    assert tables and tables[0].format().border() == 1


# ------------------------------------------------------------------------------------------- popover

@pytest.fixture
def compute_page():
    state = WizardState(workflow="batch", name="demo")
    page = ComputePage()
    page.set_state(state)
    page.resize(1000, 700)
    page.show()
    QApplication.processEvents()
    yield page
    if page._popover is not None:
        page._popover.close()
    page.close()


def _first_visible_row(page):
    for rid in page.row_ids():
        row = page.row(rid)
        if row is not None and row.isVisible() and row.help_button.isVisible():
            return row
    raise AssertionError("no visible row on the page")


def test_question_mark_opens_the_popover_with_the_option_card(compute_page):
    row = _first_visible_row(compute_page)
    row.help_button.click()
    pop = compute_page.popover()
    assert isinstance(pop, OptionPopover) and pop.isVisible()
    assert pop.record is row.record
    assert row.record.label in pop.plain_text()
    assert pop.anchor() is row.help_button
    assert pop.windowFlags() & Qt.WindowType.FramelessWindowHint
    assert compute_page.help_panel.current.startswith("topic:")  # the help panel itself was not changed


def test_popover_is_anchored_next_to_the_button_and_inside_the_screen(compute_page):
    row = _first_visible_row(compute_page)
    row.help_button.click()
    pop = compute_page.popover()
    below = row.help_button.mapToGlobal(QPoint(0, row.help_button.height()))
    screen = pop._screen_rect(row.help_button)
    assert screen.contains(pop.geometry())
    # either just under the button or (no room) above it, never overlapping the button itself
    button_top = row.help_button.mapToGlobal(QPoint(0, 0)).y()
    assert pop.y() >= below.y() - 1 or pop.y() + pop.height() <= button_top + 1


def test_popover_closes_on_escape(compute_page):
    row = _first_visible_row(compute_page)
    row.help_button.click()
    pop = compute_page.popover()
    assert pop.isVisible()
    QTest.keyClick(pop, Qt.Key.Key_Escape)
    assert not pop.isVisible()


def test_popover_closes_on_a_click_outside_but_not_inside(compute_page):
    row = _first_visible_row(compute_page)
    row.help_button.click()
    pop = compute_page.popover()
    QTest.mouseClick(pop._body.viewport(), Qt.MouseButton.LeftButton)
    assert pop.isVisible()
    QTest.mouseClick(compute_page._title_label, Qt.MouseButton.LeftButton)
    assert not pop.isVisible()


def test_popover_pin_moves_the_card_to_the_help_panel(compute_page):
    compute_page.set_help_collapsed(True)
    row = _first_visible_row(compute_page)
    row.help_button.click()
    pop = compute_page.popover()
    pop.pin_button.click()
    assert not pop.isVisible()
    assert not compute_page.help_collapsed()
    assert compute_page.help_panel.current == "option:%s" % row.record.id


def test_popover_manual_link_opens_the_excerpt_in_the_help_panel(compute_page):
    rec = next(r for r in (compute_page.row(i).record for i in compute_page.row_ids())
               if helpcore.excerpt_topic_of(r) and helpcore.excerpt_markdown(helpcore.excerpt_topic_of(r)))
    compute_page.show_option_help(rec, compute_page.row(rec.id).help_button)
    pop = compute_page.popover()
    pop.link_activated.emit("fillet-help:%s" % helpcore.excerpt_topic_of(rec))
    assert not pop.isVisible()
    assert compute_page.help_panel.current == "topic:%s" % helpcore.excerpt_topic_of(rec)


def test_popover_without_a_visible_button_falls_back_to_the_panel():
    page = WizardPageBase()
    rec = load_catalogue().find("min-kraken-unique-kmers")
    page.show_option_help(rec)
    assert page.help_panel.current == "option:min-kraken-unique-kmers"
    assert page._popover is None


def test_popover_second_card_replaces_the_first(compute_page):
    ids = [rid for rid in compute_page.row_ids() if compute_page.row(rid).isVisible()][:2]
    assert len(ids) == 2
    compute_page.row(ids[0]).help_button.click()
    compute_page.row(ids[1]).help_button.click()
    pop = compute_page.popover()
    assert pop.record.id == ids[1] and pop.isVisible()


# ------------------------------------------------------------------------------------------- pipeline diagram

@pytest.fixture
def diagram():
    d = PipelineDiagram()
    d.resize(1000, 100)
    d.show()
    yield d
    d.close()


def test_diagram_has_eight_boxes_in_order(diagram):
    assert diagram.stage_keys() == ["reads", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "outputs"]
    rects = [diagram.stage_rect(k) for k in diagram.stage_keys()]
    assert all(r.width() > 40 and r.height() > 30 for r in rects)
    assert [r.left() for r in rects] == sorted(r.left() for r in rects)          # one row, left to right


def test_diagram_wraps_to_two_rows_when_narrow():
    d = PipelineDiagram()
    d.resize(560, 200)
    d.show()
    assert d.stage_rect("stage2").top() < d.stage_rect("stage3").top()         # four boxes per row
    assert d.stage_rect("stage3").top() == d.stage_rect("outputs").top()
    assert d.heightForWidth(560) > d.heightForWidth(1000)
    d.close()


def test_diagram_click_on_stage_three_shows_the_stage_three_topic(diagram):
    panel = HelpPanel()
    diagram.stage_activated.connect(panel.show_topic)
    rect = diagram.stage_rect("stage3")
    QTest.mouseClick(diagram, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, rect.center().toPoint())
    assert panel.current == "topic:stage3"


def test_diagram_hit_test_returns_the_box_under_the_point(diagram):
    for key in diagram.stage_keys():
        assert diagram.stage_at(diagram.stage_rect(key).center()) == key
    assert diagram.stage_at(QPoint(-5, -5)) is None


def test_diagram_press_and_release_on_different_boxes_does_nothing(diagram):
    seen = []
    diagram.stage_activated.connect(seen.append)
    a, b = diagram.stage_rect("stage1").center().toPoint(), diagram.stage_rect("stage2").center().toPoint()
    QTest.mousePress(diagram, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    QTest.mouseRelease(diagram, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, b)
    assert seen == []


def test_diagram_dims_the_stages_a_workflow_skips(diagram):
    assert diagram.active_keys() == diagram.stage_keys()
    diagram.set_workflow("classify")
    assert diagram.active_keys() == ["stage4", "stage5", "outputs"]
    assert "does not use it" in diagram.tooltip_for("stage1")
    assert "does not use it" not in diagram.tooltip_for("stage4")
    diagram.set_workflow("metagenome", {"from-stage": "align"})
    assert diagram.is_active("stage3") and not diagram.is_active("stage2")
    diagram.set_workflow("prepare-databases")
    assert diagram.active_keys() == []


def test_dimmed_boxes_are_painted_with_a_translucent_fill(diagram):
    from qtpy.QtGui import QColor
    diagram.resize(1000, 100)
    rect = diagram.stage_rect("stage1")
    point = (int(rect.left()) + 6, int(rect.center().y()))           # inside the box, away from its text
    img = diagram.grab().toImage()
    live, background = QColor(img.pixel(*point)), QColor(img.pixel(0, 0))
    diagram.set_workflow("classify")
    dimmed = QColor(diagram.grab().toImage().pixel(*point))

    def distance(a, b):
        return abs(a.red() - b.red()) + abs(a.green() - b.green()) + abs(a.blue() - b.blue())

    assert dimmed != live
    assert distance(dimmed, background) < distance(live, background)   # the translucent fill lets the background show


def test_diagram_marks_the_current_stage(diagram):
    diagram.set_current_stage(4)
    assert diagram.current_key() == "stage4"
    assert "this page" in diagram.accessibleDescription()
    diagram.set_current_stage(None)
    assert diagram.current_key() is None


def test_diagram_tooltips_are_one_sentence_per_stage(diagram):
    for stage in helpcore.STAGES:
        tip = diagram.tooltip_for(stage.key)
        assert tip.startswith(stage.sentence[:10]) and tip.count(". ") == 0
    assert diagram.tooltip_for("nope") == ""


def test_diagram_is_accessible_and_keyboard_operable(diagram):
    assert diagram.accessibleName() == "Pipeline diagram"
    assert diagram.focusPolicy() == Qt.FocusPolicy.StrongFocus
    assert "Stage 3, Align" in diagram.accessibleDescription()
    seen = []
    diagram.stage_activated.connect(seen.append)
    diagram.setFocus()
    diagram.set_focused_key("reads")
    QTest.keyClick(diagram, Qt.Key.Key_Right)
    assert diagram.focused_key() == "stage0"
    QTest.keyClick(diagram, Qt.Key.Key_Right)
    QTest.keyClick(diagram, Qt.Key.Key_Right)
    QTest.keyClick(diagram, Qt.Key.Key_Return)
    assert seen == ["stage2"]
    QTest.keyClick(diagram, Qt.Key.Key_Left)
    QTest.keyClick(diagram, Qt.Key.Key_Space)
    assert seen == ["stage2", "stage1"]
    QTest.keyClick(diagram, Qt.Key.Key_End)
    assert diagram.focused_key() == "outputs"
    QTest.keyClick(diagram, Qt.Key.Key_Home)
    QTest.keyClick(diagram, Qt.Key.Key_Return)
    assert seen[-1] == "overview"
    QTest.keyClick(diagram, Qt.Key.Key_Left)                      # stays on the first box
    assert diagram.focused_key() == "reads"


def test_compact_strip_has_six_numbered_stages_and_a_fixed_height():
    strip = PipelineDiagram(compact=True)
    strip.resize(300, 26)
    assert strip.stage_keys() == ["stage0", "stage1", "stage2", "stage3", "stage4", "stage5"]
    assert strip.height() == 26 and strip.compact
    assert strip.accessibleName() == "Pipeline strip"
    assert not strip.hasHeightForWidth()


def test_diagram_paints_in_every_theme():
    for theme in style.theme_names():
        win = QWidget()
        win.theme = theme
        d = PipelineDiagram(parent=win)
        d.resize(900, 100)
        win.resize(900, 120)
        win.show()
        assert not d.grab().isNull()
        win.close()


# ------------------------------------------------------------------------------------------- welcome page

@pytest.fixture
def welcome(monkeypatch):
    found = {"fastp": "/fake/fastp", "lastal": "/fake/lastal", "lastdb": "/fake/lastdb", "krakenuniq": "/fake/krakenuniq"}
    monkeypatch.setattr(shutil, "which", lambda name: found.get(name))
    monkeypatch.setattr(helpcore, "extra_bin_dirs", lambda: [])
    monkeypatch.setattr(window_module, "recent_profiles", lambda settings=None: [])
    page = WelcomePage()
    page.set_state(WizardState(workflow="batch"))
    page.resize(900, 700)
    page.show()
    QApplication.processEvents()
    assert wait_for_tasks(10)
    page.found = found
    yield page
    page.close()


def test_welcome_lists_the_tools_found_with_which(welcome):
    row = welcome.tool_row("fastp")
    assert row["glyph"].text() == style.GLYPH_OK
    assert welcome.tool_row("lastal")["glyph"].text() == style.GLYPH_OK
    missing = welcome.tool_row("blastdbcmd")
    assert missing["glyph"].text() == style.GLYPH_ERROR
    assert "not found: needed to pull reference sequences" in missing["detail"].text()
    assert "/fake/fastp" in welcome.tool_row("fastp")["detail"].toolTip()


def test_welcome_names_missing_required_tools(monkeypatch):
    found = {"fastp": "/f/fastp"}
    monkeypatch.setattr(shutil, "which", lambda name: found.get(name))
    monkeypatch.setattr(helpcore, "extra_bin_dirs", lambda: [])
    page = WelcomePage()
    page.refresh_tools()
    assert "lastal" in page.tools_summary.text() and "lastdb" not in page.tools_summary.text()
    assert "not found: needed to align reads" in page.tool_row("lastal")["detail"].text()
    assert "not found: needed to build the alignment database" in page.tool_row("lastdb")["detail"].text()
    assert "not found: needed to pull reference sequences" in page.tool_row("blastdbcmd")["detail"].text()
    assert page.tool_row("lastal")["glyph"].accessibleName() == "lastal not found"
    page.close()


def test_welcome_says_so_when_everything_needed_is_present(welcome):
    assert "Every tool needed" in welcome.tools_summary.text()


def test_check_tools_again_picks_up_a_new_tool(welcome):
    assert welcome.tool_row("AdapterRemoval")["glyph"].text() == style.GLYPH_ERROR
    welcome.found["AdapterRemoval"] = "/fake/AdapterRemoval"
    welcome.check_button.click()
    assert wait_for_tasks(10)
    assert welcome.tool_row("AdapterRemoval")["glyph"].text() == style.GLYPH_OK
    del welcome.found["fastp"]
    welcome.check_button.click()
    assert wait_for_tasks(10)
    assert welcome.tool_row("fastp")["glyph"].text() == style.GLYPH_ERROR
    assert "AdapterRemoval will trim" in welcome.tool_row("fastp")["detail"].text()
    assert "Every tool needed" in welcome.tools_summary.text()          # AdapterRemoval stands in for fastp
    del welcome.found["AdapterRemoval"]
    welcome.check_button.click()
    assert wait_for_tasks(10)
    assert "fastp" in welcome.tools_summary.text()


def test_show_versions_runs_in_a_worker_and_fills_the_rows(welcome, monkeypatch):
    monkeypatch.setattr(helpcore, "tool_versions", lambda statuses, **kw: {s.name: "%s 1.2.3" % s.name for s in statuses if s.found})
    welcome.versions_button.click()
    assert not welcome.versions_button.isEnabled()                 # busy while the worker runs
    assert wait_for_tasks(10)
    assert welcome.versions_button.isEnabled() and welcome.versions_button.text() == "Show versions"
    assert welcome.tool_row("fastp")["detail"].text() == "fastp 1.2.3"
    assert welcome.versions["lastal"] == "lastal 1.2.3"


def test_show_versions_reports_a_failure(welcome, monkeypatch):
    def boom(statuses, **kw):
        raise RuntimeError("no way")

    monkeypatch.setattr(helpcore, "tool_versions", boom)
    welcome.versions_button.click()
    assert wait_for_tasks(10)
    assert "could not be read" in welcome.tools_summary.text() and "no way" in welcome.tools_summary.text()
    assert welcome.versions_button.isEnabled()


def test_welcome_diagram_click_opens_the_stage_in_the_help_panel(welcome):
    welcome.set_help_collapsed(True)
    rect = welcome.diagram.stage_rect("stage3")
    QTest.mouseClick(welcome.diagram, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, rect.center().toPoint())
    assert not welcome.help_collapsed()
    assert welcome.help_panel.current == "topic:stage3"


def test_welcome_diagram_follows_the_workflow(welcome):
    assert welcome.diagram.active_keys() == welcome.diagram.stage_keys()
    welcome.set_state(WizardState(workflow="classify"))
    assert welcome.diagram.active_keys() == ["stage4", "stage5", "outputs"]
    welcome.set_state(WizardState(workflow="prepare-databases"))
    assert welcome.diagram.active_keys() == []


def test_welcome_has_the_intro_logo_and_checklist(welcome):
    assert "Fillet identifies the organisms" not in welcome.intro.text()       # that sentence is the page subtitle
    assert "Nothing runs until you press Save and run" in welcome.intro.text()
    assert welcome.logo_label.pixmap() is not None and not welcome.logo_label.pixmap().isNull()
    assert [c.text() for c in welcome.checklist][0].startswith("Sequencing reads")
    assert len(welcome.checklist) == 5
    labels = " ".join(c.text() for c in welcome.checklist)
    assert "NCBI nt" in labels and "NCBI taxonomy" in labels and "KrakenUniq screening database" in labels and "plausibility table" in labels
    assert welcome.page_issues(None) == [] and welcome.help_topic() == "welcome"


def test_welcome_recent_profiles_are_buttons(welcome, monkeypatch, tmp_path):
    paths = [str(tmp_path / ("run%d.fillet_run.toml" % i)) for i in range(7)]
    monkeypatch.setattr(window_module, "recent_profiles", lambda settings=None: paths)
    assert welcome.refresh_recent() == paths[:5]
    assert [b.text() for b in welcome.recent_buttons] == ["run0", "run1", "run2", "run3", "run4"]
    assert welcome.recent_buttons[0].toolTip() == paths[0]
    monkeypatch.setattr(window_module, "recent_profiles", lambda settings=None: [])
    welcome.refresh_recent()
    assert welcome.recent_buttons == [] and welcome.recent_label.isHidden()


def test_import_config_merges_into_the_state(welcome, tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text("[hit_filters]\nmin_bitscore = 55.0\n", encoding="utf-8")
    shown = []
    welcome.inform = lambda title, text: shown.append((title, text))
    changed = []
    welcome.state_changed.connect(changed.append)
    messages = welcome.import_config(str(cfg))
    assert messages is not None
    assert welcome._state.options.get("min-bitscore") == 55.0
    assert changed == ["config"]
    assert shown and shown[0][0] == "Configuration imported"


def test_import_config_reports_an_unreadable_file(welcome, tmp_path):
    shown = []
    welcome.inform = lambda title, text: shown.append((title, text))
    assert welcome.import_config(str(tmp_path / "missing.toml")) is None
    assert shown and shown[0][0] == "Cannot import"


def test_import_button_uses_the_chosen_file(welcome, tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text("[hit_filters]\nmin_bitscore = 61.0\n", encoding="utf-8")
    welcome.choose_config_file = lambda: str(cfg)
    welcome.inform = lambda title, text: None
    welcome.import_button.click()
    assert welcome._state.options.get("min-bitscore") == 61.0
    welcome.choose_config_file = lambda: ""
    welcome.import_button.click()                                   # cancelled: nothing happens


# ------------------------------------------------------------------------------------------- in the real window

@pytest.fixture
def window():
    win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
    win.resize(1280, 800)
    win.show()
    QApplication.processEvents()
    yield win
    win.close_forced()


def test_window_uses_the_real_welcome_page(window):
    assert isinstance(window.pages[KEY_TO_ID["welcome"]], WelcomePage)
    assert window.current_page().PAGE_KEY == "tutorial"
    window.next()
    assert window.current_page().PAGE_KEY == "welcome"


def test_window_welcome_open_and_recent_buttons_call_the_window(window, monkeypatch):
    opened = []
    monkeypatch.setattr(window, "prompt_open_profile", lambda: opened.append("prompt"))
    window.next()
    page = window.current_page()
    page.open_button.click()
    assert opened == ["prompt"]
    window.open_profile = lambda path: opened.append(path) or True
    page._open_recent("/x/y.fillet_run.toml")
    assert opened[-1] == "/x/y.fillet_run.toml"


def test_window_pages_show_their_stage_and_workflow_in_the_strip(window):
    window.jump_to(KEY_TO_ID["databases"])
    page = window.current_page()
    assert page.help_panel.strip.current_key() == "stage1"
    window.state.workflow = "classify"
    window.jump_to(KEY_TO_ID["welcome"])
    window.pages[KEY_TO_ID["databases"]]._sync_help_strip()
    assert window.pages[KEY_TO_ID["databases"]].help_panel.strip.active_keys() == ["stage4", "stage5"]


def test_window_help_menu_opens_the_glossary_and_overview(window):
    window.show_help_topic("glossary")
    assert window.current_page().help_panel.current == "topic:glossary"
    window.show_help_topic("overview")
    assert window.current_page().help_panel.current == "topic:overview"


def test_window_question_mark_on_a_row_opens_the_popover(window):
    window.state.set_option("threads", "60%")
    window.jump_to(KEY_TO_ID["compute"])
    page = window.current_page()
    QApplication.processEvents()
    row = _first_visible_row(page)
    row.help_button.click()
    assert page.popover().isVisible()
    QTest.keyClick(page.popover(), Qt.Key.Key_Escape)
    assert not page.popover().isVisible()


# ------------------------------------------------------------------------------------------- W141 tool fallback text

def _statuses(found):
    return helpcore.detect_tools({n: "/x/" + n for n in found}.get)


def test_fallback_text_for_the_trimmers_depends_on_the_other_one():
    assert "fastp trims the reads" in helpcore.fallback_text("AdapterRemoval", _statuses(["fastp"]))
    assert "install fastp or AdapterRemoval" in helpcore.fallback_text("AdapterRemoval", _statuses([]))
    assert "AdapterRemoval will trim" in helpcore.fallback_text("fastp", _statuses(["AdapterRemoval"]))
    assert "install fastp" in helpcore.fallback_text("fastp", _statuses([]))


def test_fallback_text_covers_every_tool():
    for spec in helpcore.TOOLS:
        assert helpcore.fallback_text(spec.name, _statuses([])) != "not found", spec.name
    assert "nohup" in helpcore.fallback_text("screen", _statuses([]))


def test_welcome_missing_adapterremoval_says_fastp_is_used(welcome):
    detail = welcome.tool_row("AdapterRemoval")["detail"].text()
    assert detail.startswith("not found: not needed") and "fastp" in detail
    assert "nohup" in welcome.tool_row("screen")["detail"].text()


def test_welcome_detection_runs_off_the_gui_thread(monkeypatch):
    import threading
    seen = []
    monkeypatch.setattr(helpcore, "detect_tools", lambda *a, **k: seen.append(threading.current_thread()) or [])
    page = WelcomePage()
    page.refresh_tools_async()
    assert wait_for_tasks(10)
    assert seen and seen[0] is not threading.main_thread()
    page.close()
