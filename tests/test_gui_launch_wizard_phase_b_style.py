"""Phase B of the wizard UX plan: field and card styling (T6) and the SettingGrid / row v2 component (T7).

* Contrast of the field tokens on every theme of the main window (WCAG: border vs page/card/zebra >= 3:1, text vs field
  >= 4.5:1), and that the style sheet carries the field rules.
* The row anatomy: ``?`` directly after the label text, one fixed column grid so rows line up, only three states marked,
  no level tag and no status pill, a muted status word, click on the label focuses the editor.
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPoint, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel  # noqa: E402

from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_grid import COLUMN_SPACING, DOT_WIDTH, HINT_WIDTH, LABEL_WIDTH, SettingGrid  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.gui.main_window import THEMES  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.issues import issue  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def make(rid, **kw):
    state = WizardState(workflow="batch")
    return SettingRow(load_catalogue().get(rid), state, **kw), state


# =================================================================================================== T6: contrast

@pytest.mark.parametrize("theme", sorted(THEMES))
def test_field_tokens_are_visible_on_every_theme(theme):
    tk = style.tokens(theme)
    for surface in ("bg", "card", "zebra"):
        assert style.contrast_ratio(tk["field_border"], tk[surface]) >= 3.0, (theme, surface)
    assert style.contrast_ratio(tk["field_border"], tk["field"]) >= 3.0, theme
    assert style.contrast_ratio(tk["body_text"], tk["field"]) >= 4.5, theme
    assert style.contrast_ratio(tk["text"], tk["field"]) >= 4.5, theme
    assert style.contrast_ratio(tk["body_text"], tk["card"]) >= 4.5, theme
    # the focus ring must be visible against the page
    assert style.contrast_ratio(tk["focus"], tk["bg"]) >= 2.0, theme


@pytest.mark.parametrize("theme", sorted(THEMES))
def test_state_markers_are_readable_on_the_card(theme):
    tk = style.tokens(theme)
    assert style.contrast_ratio(tk["changed"], tk["card"]) >= 3.0, theme
    assert style.contrast_ratio(tk["attention"], tk["card"]) >= 3.0, theme


def test_field_fill_is_no_longer_the_page_colour_in_the_dark_themes():
    """The Solarized Dark / Dark Graphite fields used to equal the page (1.00:1): fill and border now differ."""
    for theme in ("Solarized Dark", "Dark Graphite", "Dark Navy"):
        tk = style.tokens(theme)
        assert tk["field"].lower() != tk["bg"].lower(), theme
        assert tk["field_border"].lower() != tk["bg"].lower(), theme


@pytest.mark.parametrize("theme", sorted(THEMES))
def test_qss_has_the_field_rules_and_formats_cleanly(theme):
    qss = style.build_qss(theme, with_images=False)
    tk = style.tokens(theme)
    for needle in ("QLineEdit, QComboBox, QAbstractSpinBox {", ":focus", ":disabled", "QToolButton#rowHelp", "SettingGrid",
                   "QFrame#keyCard {"):
        assert needle in qss, (theme, needle)
    assert tk["field"] in qss and tk["field_border"] in qss
    assert qss.count("{") == qss.count("}")


def test_contrast_helpers_are_the_wcag_formula():
    assert style.contrast_ratio("#000000", "#ffffff") == pytest.approx(21.0)
    assert style.contrast_ratio("#777777", "#777777") == pytest.approx(1.0)
    assert style.contrast_ratio("#002b36", "#002b36") == pytest.approx(1.0)


def test_pill_does_not_stretch_vertically():
    from qtpy.QtWidgets import QSizePolicy
    pill = style.make_pill("provisional")
    assert pill.sizePolicy().verticalPolicy() == QSizePolicy.Policy.Fixed


# =================================================================================================== T7: row anatomy

def test_row_has_no_level_tag_and_no_pill():
    row, _ = make("min-kraken-unique-kmers")
    assert not hasattr(row, "level_tag") and not hasattr(row, "pill")
    assert not [w for w in row.findChildren(QLabel) if w.property("pill")]


def test_help_button_sits_directly_after_the_label_text():
    row, _ = make("min-length")
    row.resize(640, 40)
    row.show()
    QApplication.processEvents()
    label, help_button = row.label, row.help_button
    assert help_button.parent() is label.parent()                        # one cell: the label and its ?
    label_right = label.mapTo(row, QPoint(label.width(), 0)).x()
    help_left = help_button.mapTo(row, QPoint(0, 0)).x()
    assert 0 <= help_left - label_right <= 12, (label_right, help_left)
    # and it is left of the control, not at the far right of the row
    assert help_button.mapTo(row, QPoint(0, 0)).x() < row.editor().mapTo(row, QPoint(0, 0)).x()
    row.close()


def test_rows_in_a_grid_line_up_column_by_column():
    grid = SettingGrid()
    rows_ = []
    for rid in ("min-length", "min-kraken-unique-kmers", "ref-mode", "shared-db", "chunk-size"):
        row, _ = make(rid)
        grid.add_row(row)
        rows_.append(row)
    grid.resize(760, 400)
    grid.show()
    QApplication.processEvents()
    xs_label = {r.label.mapTo(grid, QPoint(0, 0)).x() for r in rows_}
    xs_editor = {r._editor_holder.mapTo(grid, QPoint(0, 0)).x() for r in rows_}
    xs_hint = {r.default_label.mapTo(grid, QPoint(0, 0)).x() for r in rows_}
    assert len(xs_label) == 1 and len(xs_editor) == 1 and len(xs_hint) == 1, (xs_label, xs_editor, xs_hint)
    assert xs_label.pop() == DOT_WIDTH + COLUMN_SPACING
    assert xs_editor.pop() == DOT_WIDTH + LABEL_WIDTH + 2 * COLUMN_SPACING
    assert grid.count() == 5 and len(grid.visible_rows()) == 5
    grid.close()


def test_wide_editors_take_their_own_line_so_the_row_stays_narrow():
    row, _ = make("threads")
    narrow, _ = make("min-length")
    # the threads chooser (about 300 px) would otherwise force every page that shows it wider than a 630 px viewport
    assert row.minimumSizeHint().width() < 420
    row.resize(640, 120)
    row.show()
    QApplication.processEvents()
    assert row._editor_holder.mapTo(row, QPoint(0, 0)).y() > row.label.mapTo(row, QPoint(0, 0)).y()
    assert narrow._editor_holder.mapTo(narrow, QPoint(0, 0)).y() <= narrow.label.mapTo(narrow, QPoint(0, 0)).y() + 4
    row.close()


def test_path_rows_give_the_path_the_control_and_hint_columns():
    row, _ = make("outdir")
    row.resize(640, 80)
    row.show()
    QApplication.processEvents()
    editor_box = row._editor_holder
    assert editor_box.width() > 300                                       # control + hint columns
    assert row.default_label.mapTo(row, QPoint(0, 0)).y() > editor_box.mapTo(row, QPoint(0, 0)).y()
    row.close()


def test_grid_zebra_follows_the_visible_rows_and_the_style_sheet_colour():
    grid = SettingGrid()
    for rid in ("min-length", "ref-mode", "shared-db"):
        grid.add_row(make(rid)[0])
    grid.show()
    assert grid.zebra_colour().isValid()                                  # the palette fallback
    grid.setStyleSheet("SettingGrid { qproperty-zebraColor: #123456; }")
    grid.style().unpolish(grid)
    grid.style().polish(grid)
    assert grid.zebra_colour().name() == "#123456"
    grid.rows()[1].setVisible(False)
    assert len(grid.visible_rows()) == 2
    grid.grab()                                                           # paints without error
    grid.close()


def test_three_states_only_unchanged_changed_attention():
    row, state = make("min-kraken-unique-kmers")
    # unchanged: nothing marked
    assert row.dot.text() == "" and row.reset_button.isHidden() and row.default_label.text() == "default"
    assert row.label.property("changed") in (False, None)
    # changed: dot, bold label, Reset, the default value in the hint
    row.editor().setText("100")
    row.editor().editingFinished.emit()
    assert row.dot.text() == "●" and not row.reset_button.isHidden()
    assert row.default_label.text() == "default 50" and row.label.property("changed") is True
    # needs attention: the marker column shows the glyph and the message line appears
    row.set_issues([issue("GUARD_WARNING", "below the validated 5", severity="warning")])
    assert row.dot.text() == "!" and row.message_label.text().startswith("!")
    row.set_issues([issue("PLAUSIBILITY_INPUT_INVALID", "broken", page="plausibility", field=row.option_id)])
    assert row.dot.text() == "✕"
    row.set_issues([])
    assert row.dot.text() == "●"                                          # back to the changed dot
    row.reset()
    assert row.dot.text() == "" and row.default_label.text() == "default"


def test_message_and_why_labels_are_created_lazily():
    row, _ = make("min-length")
    assert row._message_label is None and row._why_label is None
    assert row.message_label.isHidden() and row._message_label is not None


def test_text_rows_have_a_commit_timer_and_other_rows_do_not():
    text_row, _ = make("min-length")
    assert text_row._commit_timer is None                                 # built on the first keystroke
    text_row.editor().textEdited.emit("30")
    assert text_row._commit_timer is not None and text_row._commit_timer.isActive()
    bool_row, _ = make("shared-db")
    assert bool_row._commit_timer is None


def test_status_word_follows_the_label_only_for_non_validated_options():
    cat = load_catalogue()
    plain = next(r for r in cat.records if r.status == "validated-default" and r.scope == "run" and r.applies_to("batch"))
    row = SettingRow(plain, WizardState(workflow="batch"))
    assert row.status_label is None
    marked = next((r for r in cat.records if r.status == "opt-in" and r.scope == "run" and r.applies_to("batch")), None)
    if marked is not None:
        row2 = SettingRow(marked, WizardState(workflow="batch"))
        assert row2.status_label is not None and row2.status_label.text().endswith("opt-in")
        assert SettingRow(marked, WizardState(workflow="batch"), show_status=False).status_label is None


def test_clicking_the_label_focuses_the_editor():
    row, _ = make("min-length")
    row.show()
    QApplication.processEvents()
    assert row.label.buddy() is row.editor()
    QTest.mouseClick(row.label, Qt.MouseButton.LeftButton)
    QApplication.processEvents()
    assert row.editor().hasFocus() or row.editor().window().focusWidget() is row.editor()
    row.close()


def test_hint_keeps_the_source_in_its_tooltip():
    row, _ = make("min-kraken-unique-kmers")
    assert "built in" in row.default_label.toolTip()


def test_help_button_accessibility_and_style_object_name():
    row, _ = make("ref-mode")
    assert row.help_button.objectName() == "rowHelp"
    assert row.help_button.accessibleName().startswith("Help for ")
    assert row.help_button.width() == row.help_button.height() == 18


def test_hint_column_has_the_shared_width():
    row, _ = make("min-length")
    assert row._hint_cell.width() == HINT_WIDTH or row._hint_cell.maximumWidth() == HINT_WIDTH
