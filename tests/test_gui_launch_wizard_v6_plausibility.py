"""Offscreen tests: remembered box/margin/age window, per-sample note, single-site margin, recommendation text, layout without
clipping at 1400 and 1280 px, readable headings without the main theme, Pre-setup help, and the first key-decision card."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import drafts, plausmodel as pm, profile, sitegeo  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

COLUMNS = ["library_id", "sample_id", "r1_path", "platform", "latitude", "longitude", "age_BP"]
THREE = [["a", "Yukon", "x", "MiSeq", "64.06", "-139.43", "20000"],
         ["b", "Chile", "x", "MiSeq", "-41.5", "-72.9", "12000"],
         ["c", "Kenya", "x", "MiSeq", "0.3", "36.1", "300"]]
ONE = [["a", "Yukon", "x", "MiSeq", "64.06", "-139.43", "20000"]]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)


def settle(ms=60):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def window():
    made = []

    def build(rows=None, state=None, size=(1280, 900)):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(*size)
        win.sheet = Sheet(list(COLUMNS), [list(r) for r in rows]) if rows is not None else None
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def open_page(win, key="plausibility"):
    page = win.pages[KEY_TO_ID[key]]
    page.set_state(win.state)
    settle()
    return page


# ------------------------------------------------------------------------------------ remembered settings

def test_hand_edits_are_saved_in_the_profile_and_restored(window):
    win = window(THREE)
    page = open_page(win)
    assert pm.SITE_UI_KEY not in win.state.wizard_ui                       # defaults leave nothing behind
    page.margin_spin.setValue(2.0)
    page._on_map_bbox(-150.0, 55.0, -120.0, 70.0)                          # a drawn box
    page.use_ages.setChecked(False)
    page.age_young.set_age_years(100)
    page.age_old.set_age_years(15000)
    page._on_age_old(15000)
    settle()
    saved = pm.site_settings_of(win.state)
    assert saved["box"] == [-150.0, 55.0, -120.0, 70.0] and saved["margin_deg"] == 2.0 and saved["use_ages"] is False
    assert saved["window"][1] == 15000
    state2 = profile.state_from_raw(profile.migrate(__import__("tomllib").loads(profile.render_profile(win.state))))
    win2 = window(THREE, state=state2)
    page2 = open_page(win2)
    assert page2.margin_spin.value() == 2.0 and page2.box_is_manual() and not page2.use_ages.isChecked()
    assert page2.site_map.bbox() == (-150.0, 55.0, -120.0, 70.0)
    assert page2.effective_window() == (page2.age_young.age_years(), page2.age_old.age_years())
    assert page2.age_old.age_years() == 15000


def test_reset_to_automatic_removes_the_entry(window):
    win = window(THREE)
    page = open_page(win)
    page._on_map_bbox(-150.0, 55.0, -120.0, 70.0)
    assert pm.SITE_UI_KEY in win.state.wizard_ui
    page.reset_box()
    assert pm.SITE_UI_KEY not in win.state.wizard_ui and not page.box_is_manual()


def test_edits_mark_the_run_as_changed(window):
    win = window(THREE)
    page = open_page(win)
    seen = []
    page.state_changed.connect(seen.append)
    page.margin_spin.setValue(3.0)
    assert seen and pm.site_settings_of(win.state)["margin_deg"] == 3.0


def test_the_settings_survive_a_draft_recovery(window, tmp_path):
    win = window(THREE)
    page = open_page(win)
    page.margin_spin.setValue(1.5)
    session = drafts.DraftSession(tmp_path / "drafts")
    assert drafts.write_state(session, win.state, page_key="plausibility", unsaved=True)
    session.close(clean=False)
    info = drafts.recoverable(tmp_path / "drafts")[0]
    restored, _s, _f = drafts.restore_state(drafts.read_session(info.path))
    win2 = window(THREE, state=restored)
    assert open_page(win2).margin_spin.value() == 1.5


def test_an_older_profile_without_the_entry_shows_the_defaults(window):
    page = open_page(window(THREE))
    assert page.margin_spin.value() == 5.0 and page.use_ages.isChecked() and not page.box_is_manual()


def test_a_damaged_entry_is_ignored_by_the_page(window):
    state = WizardState(workflow="batch", name="demo")
    state.wizard_ui[pm.SITE_UI_KEY] = {"margin_deg": "wide", "box": [1, 2]}
    page = open_page(window(THREE, state=state))
    assert page.margin_spin.value() == 5.0 and not page.box_is_manual()


# ------------------------------------------------------------------------------------ per-sample note, single site

def test_per_sample_note_is_shown_only_in_per_sample_mode(window):
    win = window(THREE)
    page = open_page(win)
    assert page.mode() == pm.MODE_PER_SAMPLE
    assert page.per_sample_note.isVisibleTo(page.sites_body)
    assert "do nothing for the run" in page.per_sample_note.text() and "Build one regional table" in page.per_sample_note.text()
    page.radio_regional.setChecked(True)
    assert not page.per_sample_note.isVisibleTo(page.sites_body)
    page.radio_none.setChecked(True)
    assert not page.per_sample_note.isVisibleTo(page.sites_body)


def test_margin_is_disabled_with_a_reason_for_a_single_site(window):
    page = open_page(window(ONE))
    assert not page.margin_spin.isEnabled()
    assert "single site" in page.margin_spin.toolTip() and "100 km" in page.margin_spin.toolTip()
    page2 = open_page(window(THREE))
    assert page2.margin_spin.isEnabled() and "single site" not in page2.margin_spin.toolTip().split("A single site")[0]


def test_single_site_margin_comes_back_when_a_second_site_appears(window):
    win = window(ONE)
    page = open_page(win)
    assert not page.margin_spin.isEnabled()
    win.sheet.rows.append(["b", "Chile", "x", "MiSeq", "-41.5", "-72.9", "12000"])
    page.refresh_sites()
    settle()
    assert page.margin_spin.isEnabled()


# ------------------------------------------------------------------------------------ recommendation text

def test_the_regional_table_is_recommended_and_per_sample_needs_flyguide_and_network(window):
    page = open_page(window(THREE))
    assert page.recommended_badge.text() == "Recommended"          # a badge beside the regional radio, not part of its text
    assert "FlyGuide" in page.radio_per.text() and "network" in page.radio_per.text()
    for tip in (page.radio_per.toolTip(), page.radio_regional.toolTip()):
        assert "needs no extra files" not in tip
    assert "FlyGuide" in page.radio_per.toolTip() and "validated" in page.radio_regional.toolTip()
    assert "curated regional table" in page.intro.text() and "FlyGuide" in page.intro.text()


def test_new_runs_keep_the_program_default_mode(window):
    page = open_page(window(THREE))
    assert page.mode() == pm.MODE_PER_SAMPLE            # the defaults audit pins the program default; only the text recommends regional


# ------------------------------------------------------------------------------------ layout

@pytest.mark.parametrize("size", [(1400, 900), (1280, 800)])
@pytest.mark.parametrize("key", ["samples", "plausibility"])
@pytest.mark.parametrize("collapsed", [False, True])
def test_no_horizontal_clipping(window, size, key, collapsed):
    win = window(THREE, size=size)
    win.show()
    win.jump_to(KEY_TO_ID[key])
    page = win.pages[KEY_TO_ID[key]]
    page.set_help_collapsed(collapsed)
    settle(300)
    bar = page._scroll.horizontalScrollBar()
    assert not bar.isVisible() and bar.maximum() == 0, (key, size, collapsed, page._content.minimumSizeHint().width())
    assert page._content.minimumSizeHint().width() <= page._scroll.viewport().width()


def test_help_panel_footer_buttons_do_not_overlap(window):
    win = window(THREE)
    win.show()
    win.jump_to(KEY_TO_ID["plausibility"])
    settle(200)
    panel = win.pages[KEY_TO_ID["plausibility"]].help_panel
    a, b = panel._excerpt_button.geometry(), panel._manual_button.geometry()
    assert not a.intersects(b)


# ------------------------------------------------------------------------------------ headings readable without the main theme

def _luminance(colour):
    def chan(v):
        v = v / 255.0
        return v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4
    return 0.2126 * chan(colour.red()) + 0.7152 * chan(colour.green()) + 0.0722 * chan(colour.blue())


def _contrast(a, b):
    la, lb = sorted((_luminance(a), _luminance(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


@pytest.mark.parametrize("theme", ["Dark Navy", "Light Classic"])
def test_headings_contrast_with_the_background_when_the_main_theme_is_not_applied(window, theme):
    win = window(THREE)
    style.apply_to(win, theme)                         # only the wizard's own style: no fillet.gui.main_window.apply_theme
    win.show()
    win.jump_to(KEY_TO_ID["plausibility"])
    settle(200)
    page = win.pages[KEY_TO_ID["plausibility"]]
    image = page.grab().toImage()
    for label in (page._title_label, page._subtitle_label):
        point = label.mapTo(page, label.rect().topLeft())
        background = image.pixelColor(point.x() + 1, point.y() + 1)
        best = 1.0                                         # the most contrasting pixel inside the label is its text
        for dx in range(0, label.width(), 2):
            for dy in range(0, label.height(), 2):
                best = max(best, _contrast(image.pixelColor(point.x() + dx, point.y() + dy), background))
        assert best >= 3.0, (theme, label.objectName(), background.name(), best)


# ------------------------------------------------------------------------------------ help and K1

def test_pre_setup_shows_its_own_help(window):
    win = window(THREE)
    page = win.pages[KEY_TO_ID["tutorial"]]
    assert page.help_topic() == "presetup"
    page.help_panel.show_topic(page.help_topic())
    text = page.help_panel.plain_text()
    assert "Set up databases" in text and "Welcome" in text
    assert "choose the reference data" not in text


def test_next_sentences_in_the_panel_follow_the_step_order(window):
    win = window(THREE)
    expect = {"mode": "databases", "databases": "choose the samples", "samples": "fossil", "fossil": "plausibility",
              "plausibility": "key decisions"}
    for key, word in expect.items():
        panel = win.pages[KEY_TO_ID[key]].help_panel
        panel.show_topic(win.pages[KEY_TO_ID[key]].help_topic())
        assert word in panel.plain_text().split("Next,")[-1], key


def test_first_key_card_shows_only_the_reference_mode_and_a_consistent_pill(window):
    from qtpy.QtWidgets import QLabel as _Label
    win = window(THREE)
    page = win.pages[KEY_TO_ID["key-decisions"]]
    page.set_state(win.state)
    settle()
    card = [c for c in page.findChildren(type(page.cards()[0]))][0] if hasattr(page, "cards") else None
    if card is None:
        from fillet.gui.launch_wizard.widgets.key_card import KeyDecisionCard
        card = [c for c in page.findChildren(KeyDecisionCard) if c.decision.id == "K1"][0]
    assert [r.option_id for r in card.rows()] == ["ref-mode"]
    assert "provisional" in card.recommended_pill.text().lower() and "recommended" in card.recommended_pill.text().lower()
    assert "provisional" in card.recommended_pill.toolTip().lower()
    labels = " ".join(w.text() for w in card.findChildren(_Label))
    assert "Genomic scope filter" not in labels
