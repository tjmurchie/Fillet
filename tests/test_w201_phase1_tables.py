"""W201 phase 1: the column registry, header help buttons, widths, full screen, Essential default, Full metadata tab."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPoint, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet import batchmeta  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.help_header import ROLE_CUE, ROLE_HELP, HelpHeaderView  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import GHOST_BASE  # noqa: E402
from fillet.wizard import columninfo, sheetops  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def page():
    p = SamplesPage()
    p.set_state(WizardState(workflow="batch", name="demo"))
    p.resize(1100, 800)
    p.show()
    QApplication.processEvents()
    yield p
    p.close()


def _sheet(cols=("library_id", "sample_id", "platform", "r1_path", "latitude")):
    return Sheet(columns=list(cols), rows=[["L1", "S1", "NovaSeqX", "/x/a_R1.fastq.gz", ""], ["L2", "S2", "MiSeq", "/x/b_R1.fastq.gz", ""]],
                 edited=False, source=None)


# ------------------------------------------------------------------------------------------ registry

def test_registry_covers_every_template_and_loader_column():
    names = set(columninfo.REGISTRY)
    assert set(batchmeta._TEMPLATE_HEADERS) <= names
    assert set(columninfo.LOADER_EXTRA_COLUMNS) <= names


def test_registry_entries_are_complete_and_enables_are_known_features():
    for c in columninfo.REGISTRY.values():
        assert c.tier in columninfo.TIERS and c.group in columninfo.GROUPS
        assert c.purpose and c.how
        for f in c.enables:
            assert f in columninfo.FEATURES


def test_essential_set_matches_sheetops_and_contains_required_columns():
    assert tuple(sheetops._ESSENTIAL) == columninfo.ESSENTIAL_COLUMNS
    for c in columninfo.REGISTRY.values():
        if c.tier == columninfo.TIER_ESSENTIAL:
            assert c.name in columninfo.ESSENTIAL_COLUMNS
    assert "material_type" not in columninfo.ESSENTIAL_COLUMNS
    assert "required" not in columninfo.TIERS and not hasattr(columninfo, "TIER_REQUIRED")      # one category, not two


def test_every_feature_is_enabled_by_some_column():
    used = {f for c in columninfo.REGISTRY.values() for f in c.enables}
    assert set(columninfo.FEATURES) <= used


def test_help_markdown_mentions_what_it_enables():
    assert "Plausibility" in columninfo.help_markdown("latitude")
    assert "Blank-control" in columninfo.help_markdown("is_control")
    assert "Age-scaled" in columninfo.help_markdown("age_BP")
    assert "Not a Fillet column" in columninfo.help_markdown("my_private_note")


def test_alias_resolves_to_registry_entry():
    assert columninfo.info("age_years_bp").name == "age_BP"


# ------------------------------------------------------------------------------------ header help buttons

def test_header_help_exists_for_every_catalogue_column(page):
    page.set_sheet_for_test(_sheet()) if hasattr(page, "set_sheet_for_test") else page._model.set_sheet(_sheet())
    page.column_set.setCurrentText("All")
    page._model.add_column("is_control")
    # a model over every catalogue column through the Full metadata tab (ghost columns included)
    model = page.full_metadata.model()
    shown = {model.column_name(c) for c in range(model.columnCount())}
    assert set(columninfo.catalogue_columns()) <= shown
    for c in range(model.columnCount()):
        assert model.headerData(c, Qt.Orientation.Horizontal, ROLE_HELP), model.column_name(c)


def test_samples_table_uses_help_header_and_click_opens_popup(page):
    page._model.set_sheet(_sheet())
    page.column_set.setCurrentText("All")
    QApplication.processEvents()
    header = page.table.horizontalHeader()
    assert isinstance(header, HelpHeaderView)
    rect = header.button_rect(0)
    pos = rect.center()
    QTest.mousePress(header.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos)
    QTest.mouseRelease(header.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos)
    popup = header.help_popup()
    assert popup is not None and popup.isVisible()
    assert "library_id" in popup.plain_text()
    popup.close()


def test_header_cues(page):
    page._model.set_sheet(_sheet(("library_id", "sample_id", "latitude", "notes")))
    page.column_set.setCurrentText("All")
    m = page._model
    cues = {m.column_name(c): m.headerData(c, Qt.Orientation.Horizontal, ROLE_CUE) for c in range(m.columnCount())}
    assert cues["library_id"] == "essential"
    assert cues["sample_id"] == "essential"
    assert cues["latitude"] == "feature"
    assert cues["notes"] == "feature" or cues["notes"] == ""            # reports label only


# --------------------------------------------------------------------------------------------- widths

def test_dropdown_columns_are_wide_enough_for_their_longest_choice(page):
    from qtpy.QtGui import QFontMetrics
    page._model.set_sheet(_sheet(("library_id", "platform", "sample_type", "control_type")))
    page.column_set.setCurrentText("All")
    page._fit_columns()
    fm = QFontMetrics(page.table.font())
    for c in range(page._model.columnCount()):
        choices = page._model.column_choices(c)
        if choices:
            need = max(fm.horizontalAdvance(x) for x in choices)
            assert page.table.columnWidth(c) >= need + 20, page._model.column_name(c)


def test_user_dragged_width_is_kept(page):
    page._model.set_sheet(_sheet())
    page.column_set.setCurrentText("All")
    page._fit_columns()
    header = page.table.horizontalHeader()
    header.resizeSection(1, 333)
    page._fit_columns()
    assert header.sectionSize(1) == 333


# ----------------------------------------------------------------------------- essential default and more

def test_default_column_set_is_essential_and_show_more_steps_up(page):
    assert page.column_set.currentText() == "Essential"
    assert page._model.column_set() == "Essential"
    page.show_more_columns()
    assert page.column_set.currentText() == "Ecology"
    page.show_more_columns()
    page.show_more_columns()
    assert page.column_set.currentText() == "All" and not page.show_more_button.isEnabled()


def test_essential_view_hides_non_essential_columns(page):
    page._model.set_sheet(_sheet(("library_id", "platform", "latitude", "notes")))
    page.column_set.setCurrentText("Essential")
    names = [page._model.column_name(c) for c in range(page._model.columnCount())]
    assert "latitude" not in names and "notes" not in names and "library_id" in names


# --------------------------------------------------------------------------------------------- full screen

def test_full_screen_toggle_restores_geometry():
    from fillet.gui.launch_wizard.window import FilletLaunchWizard
    from fillet.wizard.issues import make_report
    w = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    w.resize(1000, 700)
    w.show()
    QApplication.processEvents()
    # 1.1.2: F11 / the button fill ONE monitor (no Qt.WindowFullScreen: it would span both monitors of a remote display)
    assert not w.isFullScreen() and not w._filled
    assert w.toggle_full_screen() is True
    assert w._filled and not w.isFullScreen()
    assert w.toggle_full_screen() is False
    assert not w._filled and not w.isFullScreen()
    assert any(sc.key().toString() == "F11" for sc in w._shortcuts)
    w.close_forced()


# ----------------------------------------------------------------------------------- Full metadata tab

def test_full_tab_lists_every_catalogue_column_as_ghosts_and_adds_on_first_use(page):
    page._model.set_sheet(_sheet())
    full = page.full_metadata
    model = full.model()
    ghosts = model.ghost_names()
    assert "is_control" in ghosts and "age_BP" in ghosts and "library_id" not in ghosts
    n_before = len(page._model.sheet().columns)
    col = next(c for c in range(model.columnCount()) if model.column_name(c) == "age_BP")
    assert model.is_ghost_column(col)
    assert len(page._model.sheet().columns) == n_before          # not added merely by looking
    model.setData(model.index(0, col), "")                      # typing nothing adds nothing
    assert len(page._model.sheet().columns) == n_before
    model.setData(model.index(0, col), "15000")
    sheet = page._model.sheet()
    assert "age_BP" in sheet.columns and len(sheet.columns) == n_before + 1
    assert sheet.rows[0][sheet.columns.index("age_BP")] == "15000"
    assert "age_BP" not in model.ghost_names()
    assert model.headerData(0, Qt.Orientation.Horizontal, ROLE_CUE) == "essential"


def test_ghost_cue_and_legend(page):
    page._model.set_sheet(_sheet())
    model = page.full_metadata.model()
    col = next(c for c in range(model.columnCount()) if model.is_ghost_column(c))
    assert model.headerData(col, Qt.Orientation.Horizontal, ROLE_CUE) == "ghost"
    assert "Essential" in page.full_metadata.legend.text() and "Required to run" not in page.full_metadata.legend.text()
    assert "Enables a feature" in page.full_metadata.legend.text()
    assert "Essential (needed for the run)" in page.cue_legend.text()


def test_set_value_on_ghost_selection_materialises_columns(page):
    page._model.set_sheet(_sheet())
    model = page.full_metadata.model()
    col = next(c for c in range(model.columnCount()) if model.column_name(c) == "site_name")
    model.set_value([0, 1], [col], "Cave A")
    sheet = page._model.sheet()
    i = sheet.columns.index("site_name")
    assert [r[i] for r in sheet.rows] == ["Cave A", "Cave A"]
    assert page._model.undo() in (True, False)                  # undo does not raise


def test_ghosts_are_not_exported_unless_used(page):
    page._model.set_sheet(_sheet())
    assert page._model.sheet().columns == ["library_id", "sample_id", "platform", "r1_path", "latitude"]


def test_other_tables_have_help_headers():
    from fillet.gui.launch_wizard.page_fossil import FossilPage
    f = FossilPage()
    f.set_state(WizardState(workflow="batch", name="demo"))
    f.show()
    QApplication.processEvents()
    h = f.table.horizontalHeader()
    assert isinstance(h, HelpHeaderView)
    m = f.table.model()
    assert m.columnCount() > 0
    for c in range(m.columnCount()):
        assert m.headerData(c, Qt.Orientation.Horizontal, ROLE_HELP)
    f.close()
