"""Offscreen tests of the launch-wizard widgets: stepper, validation bar, help panel, style tokens, page base."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel, QLineEdit, QWidget  # noqa: E402

from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.widgets.help_panel import HelpPanel, option_markdown, topic_file, topic_markdown  # noqa: E402
from fillet.gui.launch_wizard.widgets.scroll_page import PlaceholderPage, WizardPageBase  # noqa: E402
from fillet.gui.launch_wizard.widgets.stepper import STATE_GLYPHS, Stepper  # noqa: E402
from fillet.gui.launch_wizard.widgets.validation_bar import ValidationBar, summary_text  # noqa: E402
from fillet.gui.main_window import THEMES  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    app = QApplication.instance() or QApplication([])
    yield app


def _report(*issues):
    return make_report(list(issues), ("cheap",))


# ------------------------------------------------------------------------------------------- stepper

def test_stepper_glyph_for_every_state():
    stepper = Stepper()
    stepper.set_steps([(0, "Welcome"), (1, "Mode"), (2, "Samples"), (3, "Databases")])
    for pid, state in ((0, "ok"), (1, "warning"), (2, "error"), (3, "unvisited")):
        stepper.set_state(pid, state)
    assert [stepper.glyph_of(p) for p in range(4)] == ["✓", "!", "✕", "·"]
    assert STATE_GLYPHS == {"ok": "✓", "warning": "!", "error": "✕", "unvisited": "·"}
    assert stepper.button(2).text().startswith("✕")
    assert "has errors" in stepper.button(2).toolTip()
    assert "has errors" in stepper.button(2).accessibleName()      # not colour alone
    with pytest.raises(ValueError):
        stepper.set_state(0, "bogus")


def test_stepper_marks_current_and_emits_jump():
    stepper = Stepper()
    stepper.set_steps([(0, "Welcome"), (4, "Review")])
    stepper.set_current(4)
    assert stepper.button(4).property("current") is True
    assert stepper.button(0).property("current") is False
    seen = []
    stepper.jump_requested.connect(seen.append)
    stepper.button(4).click()
    stepper.button(0).click()
    assert seen == [4, 0]


def test_stepper_escapes_ampersands_and_shows_log_path():
    stepper = Stepper()
    stepper.set_steps([(0, "Save & launch")])
    assert "Save && launch" in stepper.button(0).text()
    stepper.set_log_path("/tmp/x/session.log")
    assert stepper.log_text() == "Session log: /tmp/x/session.log"
    stepper.set_log_path(None)
    assert stepper.log_text() == "No session log is being written."


def test_stepper_keeps_states_when_steps_are_rebuilt():
    stepper = Stepper()
    stepper.set_steps([(0, "A"), (1, "B")])
    stepper.set_state(1, "error")
    stepper.set_steps([(1, "B"), (2, "C")])
    assert stepper.state_of(1) == "error"
    assert stepper.state_of(2) == "unvisited"
    assert stepper.step_ids() == [1, 2]


# ------------------------------------------------------------------------------------- validation bar

def test_summary_text_wording():
    assert summary_text({"error": 1, "warning": 2}) == "✕ 1 error  ! 2 warnings"
    assert summary_text({"error": 2}) == "✕ 2 errors"
    assert summary_text({}) == "✓ no problems found"


def test_validation_bar_lists_findings_grouped_and_jumps():
    bar = ValidationBar(lambda key: key.title())
    report = _report(
        issue("INPUT_REQUIRED", "Give a sheet.", page="samples", field="metadata"),
        issue("SHEET_NO_CONTROLS", "No controls.", page="samples"),
        issue("DB_KRAKEN_MISSING", "No Kraken folder.", page="databases", field="kraken-db"),
        issue("DB_DATE_UNKNOWN", "A note.", page="databases"),          # info: not listed
    )
    bar.set_report(report)
    assert bar.state == "report"
    assert bar.summary() == "✕ 2 errors  ! 1 warning"
    pages = [item[0] for item in bar.items()]
    assert pages == ["samples", "samples", "databases"]
    got = []
    bar.issue_activated.connect(lambda page, field, row: got.append((page, field, row)))
    bar.activate(0)
    bar.activate(2)
    assert got[0] == ("samples", "metadata", -1)
    assert got[1] == ("databases", "kraken-db", -1)


def test_validation_bar_row_numbers_and_states():
    bar = ValidationBar()
    bar.set_report(_report(issue("SHEET_BAD_ID", "Bad id.", page="samples", field="sheet.library_id", row=3)))
    got = []
    bar.issue_activated.connect(lambda *a: got.append(a))
    bar.activate(0)
    assert got == [("samples", "sheet.library_id", 3)]
    bar.set_pending()
    assert bar.state == "pending" and "checking" in bar.summary()
    bar.set_unavailable("boom")
    assert bar.state == "unavailable"
    assert "unavailable" in bar.summary() and "no problems" not in bar.summary()
    assert bar.items() == []
    bar.set_report(_report())
    assert "no problems" in bar.summary()


def test_validation_bar_list_toggle():
    bar = ValidationBar()
    bar.set_report(_report(issue("INPUT_REQUIRED", "x", page="samples")))
    assert not bar.list_visible()
    bar.set_list_visible(True)
    assert bar.list_visible()


# ----------------------------------------------------------------------------------------- help panel

def test_help_panel_renders_a_page_topic():
    panel = HelpPanel()
    assert panel.show_topic("samples") is True
    text = topic_markdown("samples")
    assert text
    first_words = " ".join(text.split()[:5])
    assert first_words in " ".join(panel.plain_text().split())
    assert panel.current == "topic:samples"


def test_help_panel_topic_accepts_hyphen_and_reports_missing():
    panel = HelpPanel()
    assert panel.show_topic("key-decisions") is True
    assert panel.current == "topic:key_decisions"
    assert topic_file("key-decisions").name == "key_decisions.md"
    assert panel.show_topic("no_such_topic") is False
    assert "no help text" in panel.plain_text().lower()


def test_help_panel_renders_an_option_card_and_goes_back():
    rec = load_catalogue().find("min-composite-authenticity")
    assert rec is not None
    panel = HelpPanel()
    panel.show_topic("advanced")
    panel.show_option(rec)
    assert panel.current == "option:min-composite-authenticity"
    assert rec.label in panel.plain_text()
    md = option_markdown(rec)
    assert md.startswith("## ") and "Status:" in md
    assert not rec.draft or rec.draft not in md                    # maintainer-only fields are never shown
    assert not rec.source or rec.source not in md
    panel.go_back()
    assert panel.current == "topic:advanced"


# --------------------------------------------------------------------------------------------- style

@pytest.mark.parametrize("theme", sorted(THEMES))
def test_style_tokens_resolve_for_every_theme(theme):
    tk = style.tokens(theme)
    assert tk["theme"] == theme
    for key in ("bg", "panel", "border", "text", "dim", "base", "alt", "accent", "key", "databases", "ok", "warning",
                "error", "teal"):
        assert tk[key].startswith("#") and len(tk[key]) == 7, (theme, key)
    assert tk["bg"] == THEMES[theme]["C_BG"] and tk["dim"] == THEMES[theme]["C_DIM"]
    assert tk["key"].lower() == "#e08028" and tk["databases"].lower() == "#3498e0"
    assert tk["spacing"] == (4, 8, 12, 16, 24) and tk["radius"] == 4
    qss = style.build_qss(theme, with_images=False)
    assert qss.count("{") == qss.count("}")
    assert "QGroupBox#keyBlock" in qss and "#e08028" in qss.lower()
    assert "QGroupBox#dbBlock" in qss and "#3498e0" in qss.lower()
    assert "background: #3a2a00" in qss and "color: #f0c060" in qss and "border: 1px solid #7a5a00" in qss
    assert THEMES[theme]["C_DIM"] in qss
    assert "QRadioButton::indicator:checked" in qss and "QCheckBox::indicator:checked" in qss
    for status, colour in style.PILL_COLOURS.items():
        assert 'QLabel[pill="%s"]' % status in qss
        assert colour in qss


def test_pill_colours_match_the_design():
    assert style.PILL_COLOURS["validated-default"] == "#50b840"
    assert style.PILL_COLOURS["opt-in"] == "#20c0b0"
    assert style.PILL_COLOURS["experimental"] == "#c8a010"
    assert style.PILL_COLOURS["unwired"] == "#7890a0"
    assert style.PILL_COLOURS["deprecated"] == "#e03838"


def test_apply_to_sets_style_sheet_and_palette():
    widget = QWidget()
    used = style.apply_to(widget, "Dracula")
    assert used == "Dracula"
    assert "QGroupBox#keyBlock" in widget.styleSheet()
    assert widget.palette().window().color().name().lower() == THEMES["Dracula"]["qt_window"].lower()
    assert style.apply_to(QWidget(), "no such theme") == style.DEFAULT_THEME


def test_current_theme_defaults_and_follows_settings():
    from qtpy.QtCore import QSettings
    assert style.current_theme_name() == "Dark Navy"
    QSettings("TackleBox", "Fillet").setValue("display/theme", "Dracula")
    assert style.current_theme_name() == "Dracula"
    QSettings("TackleBox", "Fillet").setValue("display/theme", "nonsense")
    assert style.current_theme_name() == "Dark Navy"


def test_pill_and_warning_helpers():
    pill = style.make_pill("opt-in")
    assert pill.text() == "opt-in" and pill.property("pill") == "opt-in"
    assert style.make_pill("unwired").text() == "not wired"
    box = style.warning_box("Careful")
    assert box.objectName() == "warningBox" and box.label.text() == "Careful"
    assert style.escape_amp("a & b") == "a && b"


# ------------------------------------------------------------------------------------------ page base

class _Page(WizardPageBase):
    PAGE_KEY = "samples"
    TITLE = "Samples & more"
    SUBTITLE = "Pick libraries."
    STAGE = 0
    WORKFLOWS = ("batch",)

    def __init__(self):
        super().__init__()
        self.edit = QLineEdit()
        self.content_layout().addWidget(self.edit)
        self.register_field("metadata", self.edit)


def test_page_contract_defaults():
    page = _Page()
    assert page.help_topic() == "samples" and page.stage() == 0
    state = WizardState(workflow="batch")
    assert page.is_applicable(state)
    state.workflow = "classify"
    assert not page.is_applicable(state)
    report = _report(issue("INPUT_REQUIRED", "x", page="samples"), issue("DB_KRAKEN_MISSING", "y", page="databases"))
    assert [i.code for i in page.page_issues(report)] == ["INPUT_REQUIRED"]
    assert page.stepper_text() == "Samples && more"        # & escaped for buttons
    assert page._title_label.text() == "Samples & more"    # plain-text label: shown as written
    assert PlaceholderPage("review", "Review", "Check.").help_topic() == "review"
    assert PlaceholderPage("key-decisions", "K", "k").help_topic() == "key_decisions"


def test_page_focus_field_and_change_signal():
    page = _Page()
    assert page.focus_field("metadata") is True
    assert page.focus_field("sheet.library_id") is False
    page.register_field("sheet", page.edit)
    assert page.focus_field("sheet.library_id") is True
    seen = []
    page.state_changed.connect(seen.append)
    page.emit_changed()
    page.emit_changed("options")
    assert seen == ["samples", "options"]
    assert page.field_ids() == ["metadata", "sheet"]


def test_page_help_panel_collapse_is_remembered():
    page = _Page()
    assert not page.help_collapsed()
    page.set_help_collapsed(True)
    assert _Page().help_collapsed()
    page.set_help_collapsed(False)
    assert not _Page().help_collapsed()
    assert isinstance(page.help_panel, HelpPanel)
    assert page.help_panel.current == "topic:samples"


def test_page_title_and_subtitle_are_visible_labels():
    page = _Page()
    labels = {w.objectName(): w for w in page.findChildren(QLabel)}
    assert labels["pageTitle"].text() == "Samples & more"
    assert labels["pageSubtitle"].text() == "Pick libraries."
