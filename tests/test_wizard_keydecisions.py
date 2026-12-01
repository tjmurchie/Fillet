"""Qt-free tests of the key-decision table: ids, texts, recommended answers, keep-recommended plan, link lines."""
from __future__ import annotations

import pytest

from fillet.wizard import keydecisions as kd
from fillet.wizard import optionrows as rows
from fillet.wizard.catalogue import load_catalogue
from fillet.wizard.state import WizardState


@pytest.fixture()
def state():
    return WizardState(workflow="batch")


@pytest.fixture()
def cat():
    return load_catalogue()


def test_ten_decisions_with_unique_ids():
    assert [d.id for d in kd.DECISIONS] == ["K%d" % i for i in range(1, 11)]
    assert set(kd.BY_ID) == {d.id for d in kd.DECISIONS}


def test_editable_ids_exist_in_the_catalogue(cat):
    for decision in kd.DECISIONS:
        for rid in decision.editable:
            assert cat.find(rid) is not None, (decision.id, rid)
        if decision.link_page:
            assert decision.link_page in kd.PAGE_TITLES and decision.link_text


def test_every_decision_has_a_question(cat):
    for decision in kd.DECISIONS:
        rec = kd.lead_record(cat, decision.id)
        assert rec is not None, decision.id
        assert kd.question_of(cat, decision.id).endswith("?"), decision.id


def test_a_card_either_edits_options_or_links(cat):
    for decision in kd.DECISIONS:
        assert decision.editable or decision.link_page, decision.id


def test_decisions_set_elsewhere_are_the_planned_ones():
    elsewhere = {d.id for d in kd.DECISIONS if not d.editable}
    assert elsewhere == {"K5", "K6", "K7", "K10"}
    editable = {d.id for d in kd.DECISIONS if d.editable}
    assert editable == {"K1", "K2", "K3", "K4", "K8", "K9"}


def test_recommended_answers(state):
    assert kd.recommended_answer(state, kd.BY_ID["K1"]) == "organelles-prokaryotes"
    assert kd.recommended_answer(state, kd.BY_ID["K2"]) == "50"
    assert kd.recommended_answer(state, kd.BY_ID["K9"]) == "auto"
    assert "default" in kd.recommended_answer(state, kd.BY_ID["K4"])
    assert kd.recommended_answer(state, kd.BY_ID["K10"])


def test_current_answer_and_changed_flag(state):
    k2 = kd.BY_ID["K2"]
    assert kd.current_answer(state, k2) == "recommended" and not kd.decision_changed(state, k2)
    state.set_option("min-kraken-unique-kmers", 100)
    assert kd.decision_changed(state, k2)
    assert kd.current_answer(state, k2) == "Screening strictness 100"
    state.set_option("min-kraken-reads", 2)
    assert kd.current_answer(state, k2).count(";") == 1


def test_editable_records_skip_options_the_workflow_lacks(cat):
    batch = {r.id for r in kd.editable_records(cat, kd.BY_ID["K8"], "batch")}
    assert "shared-db" in batch
    classify = {r.id for r in kd.editable_records(cat, kd.BY_ID["K8"], "classify")}
    assert "shared-db" not in classify


def test_card_details_include_risk_and_choice_notes(cat):
    details = dict(kd.card_details(kd.lead_record(cat, "K3")))
    assert "Risk" in details and "When to change it" in details
    assert any(h.startswith("Choice: ") for h in details)
    assert kd.card_details(None) == []


def test_keep_recommended_plan_covers_only_changed_key_options(state):
    assert kd.recommended_plan(state) == []
    state.set_option("ref-mode", "full")
    state.set_option("min-kraken-unique-kmers", 100)
    state.set_config("damage", "ancient_damage_threshold", 0.005)
    state.set_option("per-sample-plausibility", False)            # K5 is set on another page: not part of the plan
    state.set_option("min-length", 40)                            # not a key option
    plan = kd.recommended_plan(state)
    assert {p.option_id for p in plan} == {"ref-mode", "min-kraken-unique-kmers", "config.damage.ancient_damage_threshold"}
    text = kd.plan_text(plan)
    assert "Reference scope: full -> organelles-prokaryotes" in text
    assert kd.apply_plan(state, plan) == 3
    assert set(state.options) == {"per-sample-plausibility", "min-length"} and not state.config_overrides
    assert kd.recommended_plan(state) == []


def test_sheet_facts_count_controls_and_missing_udg():
    cols = ["library_id", "is_control", "udg_treatment", "include"]
    rows_ = [["a", "FALSE", "none", "TRUE"], ["b", "TRUE", "", ""], ["c", "", "full", "FALSE"], ["", "", "", ""]]
    facts = kd.sheet_facts(cols, rows_)
    assert facts == {"libraries": 2, "controls": 1, "no_udg": 1}      # c is excluded (include FALSE); the blank row is dropped


def test_link_summaries(state):
    assert kd.link_summary("K5", state).startswith("Current: per-sample")
    state.set_option("per-sample-plausibility", False)
    assert "none" in kd.link_summary("K5", state)
    assert "Open Samples" in kd.link_summary("K6", state)
    facts = {"libraries": 4, "controls": 1, "no_udg": 2}
    assert kd.link_summary("K6", state, facts) == "Current: 1 of 4 libraries is marked as controls"
    assert kd.link_summary("K7", state, facts) == "Current: 2 of 4 libraries have no UDG treatment"
    assert kd.link_summary("K10", state).startswith("Current: automatic threads")
    assert kd.link_summary("K1", state) == ""


def test_tiers_and_slimmed_editable_lists():
    assert [d.id for d in kd.by_tier("primary")] == ["K1", "K3", "K8"]
    assert [d.id for d in kd.by_tier("more")] == ["K2", "K4", "K9"]
    assert [d.id for d in kd.by_tier("elsewhere")] == ["K5", "K6", "K7", "K10"]
    assert all(d.tier in kd.TIERS for d in kd.DECISIONS)
    assert kd.BY_ID["K3"].editable == ("damage-mode",)
    assert kd.BY_ID["K8"].editable == ("shared-db",)
    assert kd.BY_ID["K2"].editable == ("min-kraken-unique-kmers", "min-kraken-reads")
    assert kd.BY_ID["K4"].editable == ("min-composite-authenticity", "composite-version", "min-direct-reads")
    # three primary editors on arrival, six in the collapsed group (K9 demoted by W141)
    assert sum(len(d.editable) for d in kd.by_tier("primary")) == 3
    assert sum(len(d.editable) for d in kd.by_tier("more")) == 6


def test_moved_options_exist_and_never_overlap_the_editable_ones(cat):
    moved = [rid for d in kd.DECISIONS for rid in d.also_resets]
    assert len(moved) == 7 and len(set(moved)) == 7
    editable = {rid for d in kd.DECISIONS for rid in d.editable}
    assert not set(moved) & editable
    for rid in moved:
        assert cat.find(rid) is not None, rid


def test_reset_all_also_covers_the_options_that_moved_to_advanced(state):
    state.set_option("screener", "kraken2")
    state.set_option("max-seqs-per-taxon", 3)
    state.set_config("assignment", "outside_best_hit_floor", False)
    state.set_option("min-composite-authenticity-v2", 0.9)
    plan = kd.recommended_plan(state)
    assert {p.option_id for p in plan} >= {"screener", "max-seqs-per-taxon", "config.assignment.outside_best_hit_floor",
                                           "min-composite-authenticity-v2"}
    assert kd.related_summary(state, kd.BY_ID["K4"]) == (4, 2)
    assert kd.related_summary(state, kd.BY_ID["K2"]) == (1, 1)
    kd.apply_plan(state, plan)
    assert kd.recommended_plan(state) == [] and not state.config_overrides


def test_checklist_lines_follow_the_sheet_facts(state):
    lines = kd.checklist(state)
    assert [(s, t, p) for s, t, _c, p in lines] == [
        ("ok", "Geography and age", "plausibility"), ("ok", "Negative controls (blanks)", "samples"),
        ("ok", "Library build (UDG)", "samples"), ("ok", "Computing resources", "compute")]
    assert lines[1][2].startswith("Open Samples")
    bad = kd.checklist(state, {"libraries": 1, "controls": 0, "no_udg": 1})
    assert bad[1][0] == "attention" and bad[2][0] == "attention" and bad[0][0] == "ok"
    assert bad[1][2] == "0 of 1 libraries are marked as controls"
    good = kd.checklist(state, {"libraries": 2, "controls": 1, "no_udg": 0})
    assert [s for s, *_ in good] == ["ok"] * 4
