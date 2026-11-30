"""Qt-free tests of the remembered Plausibility-page box, margin and age window: profile and draft round trips,
older profiles, damaged entries, and the K1 / help-text changes that go with them."""
from __future__ import annotations

import pytest

from fillet.wizard import drafts
from fillet.wizard import plausmodel as pm
from fillet.wizard import profile
from fillet.wizard.state import WizardState


def _state():
    return WizardState(workflow="batch", name="site-settings")


def _roundtrip(state):
    text = profile.render_profile(state)
    import tomllib
    return profile.state_from_raw(profile.migrate(tomllib.loads(text))), text


def test_defaults_leave_no_entry():
    st = _state()
    pm.set_site_settings(st, box=None, margin_deg=5.0, use_ages=True, window=None)
    assert pm.SITE_UI_KEY not in st.wizard_ui
    assert pm.site_settings_of(st) == {}


def test_manual_box_margin_and_window_round_trip_through_the_profile():
    st = _state()
    pm.set_site_settings(st, box=(-142.0, 61.0, -138.0, 63.5), margin_deg=2.5, use_ages=False, window=(1200, 9800))
    back, text = _roundtrip(st)
    assert "plausibility_site" in text
    assert pm.site_settings_of(back) == {
        "box": [-142.0, 61.0, -138.0, 63.5], "margin_deg": 2.5, "use_ages": False, "window": [1200, 9800]}


def test_use_ages_on_drops_the_manual_window():
    st = _state()
    pm.set_site_settings(st, box=None, margin_deg=7.0, use_ages=True, window=(1, 2))
    saved = pm.site_settings_of(st)
    assert saved == {"margin_deg": 7.0} and "window" not in saved


def test_older_profile_without_the_entry_loads_with_page_defaults():
    st = _state()
    st.set_option("threads", 4)
    back, _text = _roundtrip(st)
    assert pm.site_settings_of(back) == {}


@pytest.mark.parametrize("bad", [
    "text", 5, [1, 2], {"box": "x"}, {"box": [1, 2, 3]}, {"box": [10, 5, 5, 4]}, {"box": [0, 0, 0, 10]},
    {"margin_deg": -1}, {"margin_deg": 500}, {"margin_deg": True}, {"use_ages": "no"}, {"window": [500, 100]},
    {"window": [-5, 10]}, {"window": [1]}, {"window": [float("inf"), 5]}, {"window": [1, float("inf")]},
    {"window": [float("nan"), 5]}, {"margin_deg": float("inf")}, {"margin_deg": float("nan")},
    {"box": [float("inf"), 0, 10, 20]}, {"box": [float("nan"), 0, 10, 20]},
])
def test_damaged_entries_are_ignored(bad):
    st = _state()
    st.wizard_ui[pm.SITE_UI_KEY] = bad
    assert pm.site_settings_of(st) == {}


def test_unknown_future_keys_do_not_break_loading():
    st = _state()
    st.wizard_ui[pm.SITE_UI_KEY] = {"version": 99, "margin_deg": 3.0, "something_new": [1]}
    assert pm.site_settings_of(st) == {"margin_deg": 3.0}


def test_the_entry_does_not_touch_the_run_options_or_the_mode():
    st = _state()
    before = (dict(st.options), pm.mode_of(st))
    pm.set_site_settings(st, box=(-10.0, 0.0, 10.0, 20.0), margin_deg=1.0, use_ages=False, window=(0, 100))
    assert (dict(st.options), pm.mode_of(st)) == before


def test_draft_round_trip_restores_the_settings(tmp_path):
    st = _state()
    pm.set_site_settings(st, box=(170.0, -50.0, -170.0, -40.0), margin_deg=0.0, use_ages=False, window=(0, 600))
    session = drafts.DraftSession(tmp_path / "drafts")
    assert drafts.write_state(session, st, page_key="plausibility", unsaved=True)
    session.close(clean=False)
    info = drafts.recoverable(tmp_path / "drafts")[0]
    restored, _sheet, _fossil = drafts.restore_state(drafts.read_session(info.path))
    assert pm.site_settings_of(restored) == {
        "box": [170.0, -50.0, -170.0, -40.0], "margin_deg": 0.0, "use_ages": False, "window": [0, 600]}


def test_schema_still_allows_the_wizard_table():
    import json
    from importlib import resources
    schema = json.loads(resources.files("fillet.data").joinpath("wizard", "fillet_run.schema.json").read_text())
    assert "wizard" in schema["properties"]


# ---- K1, help and recommendation text

def test_k1_card_edits_only_the_reference_mode_and_the_filter_is_advanced():
    from fillet.wizard import keydecisions as kd
    from fillet.wizard.catalogue import load_catalogue
    cat = load_catalogue()
    assert kd.BY_ID["K1"].editable == ("ref-mode",)
    scope = cat.find("ref-scope")
    assert scope.level == "advanced" and scope.status == "deprecated" and not scope.decision
    assert "deprecated" in scope.label.lower()
    assert [r.id for r in kd.tagged_records(cat, "K1")] == ["ref-mode"]


def test_per_sample_default_is_unchanged_but_texts_recommend_the_regional_table():
    from fillet.wizard import helpcore
    from fillet.wizard.catalogue import load_catalogue
    rec = load_catalogue().find("per-sample-plausibility")
    assert "FlyGuide" in rec.summary and "network" in rec.summary and "regional" in rec.summary.lower()
    page = helpcore.page_markdown("plausibility")
    assert "curated regional table" in page and "FlyGuide" in page and "do nothing for the run" in page
    assert "no extra files" not in (page + helpcore.page_markdown("tutorial")).lower()


def test_next_sentences_follow_the_step_order():
    from fillet.wizard import helpcore
    assert "Next, you choose the samples." in helpcore.page_markdown("databases")
    assert "choose the samples" not in helpcore.page_markdown("mode").split("Next,")[-1]
    assert "databases" in helpcore.page_markdown("mode").split("Next,")[-1]
    assert "fossil" in helpcore.page_markdown("samples").split("Next,")[-1]
    assert "key decisions" in helpcore.page_markdown("plausibility").split("Next,")[-1]
    assert helpcore.page_markdown("presetup") and "Welcome" in helpcore.page_markdown("presetup")
