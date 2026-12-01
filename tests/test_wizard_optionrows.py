"""Qt-free tests of the option-row model: editor kinds, value routing, default dropping, coercion, blocking,
filtering, level selection, section planning, changed counts and presets."""
from __future__ import annotations

import pytest

from fillet.wizard import optionrows as rows
from fillet.wizard.catalogue import RUN_WORKFLOWS, load_catalogue
from fillet.wizard.state import WizardState

KINDS = {"bool", "choice", "int", "float", "text", "path_file", "path_dir", "path_prefix", "path_list", "str_list", "threads"}


@pytest.fixture()
def cat():
    return load_catalogue()


@pytest.fixture()
def state():
    return WizardState(workflow="batch")


def rec_of(cat, rid):
    rec = cat.find(rid)
    assert rec is not None, rid
    return rec


# ------------------------------------------------------------------------------------------ kinds

def test_every_run_record_has_a_known_editor_kind(cat):
    for rec in cat.records:
        if rec.scope == "sample":
            continue
        assert rows.editor_kind(rec) in KINDS, rec.id


@pytest.mark.parametrize("rid,kind", [
    ("min-kraken-unique-kmers", "int"), ("min-composite-authenticity", "float"), ("ref-mode", "choice"),
    ("damage-mode", "choice"), ("threads", "threads"), ("shared-db", "bool"), ("outdir", "path_dir"),
    ("log-file", "path_file"), ("captive-prone", "path_file"), ("never-implausible", "path_file"),
    ("custom-ref-fasta", "path_list"), ("plausible-taxon", "str_list"), ("last-db-prefix", "path_prefix"),
    ("eco-cache-dir", "path_dir"),
])
def test_editor_kind_examples(cat, rid, kind):
    assert rows.editor_kind(rec_of(cat, rid)) == kind


def test_damage_mode_choices_come_from_the_catalogue_notes(cat):
    assert set(rows.effective_choices(rec_of(cat, "damage-mode"))) == {"auto", "ancient", "modern"}
    assert rows.effective_choices(rec_of(cat, "ref-mode"))[0] == "full"
    assert rows.effective_choices(rec_of(cat, "min-length")) is None


def test_units_and_range_hint(cat):
    assert rows.unit_of(rec_of(cat, "min-kraken-unique-kmers")) == "k-mers"
    assert rows.unit_of(rec_of(cat, "min-bitscore")) == ""
    assert rows.range_hint(rec_of(cat, "min-composite-authenticity")) == "0.0 to 1.0"
    assert rows.range_hint(rec_of(cat, "min-kraken-unique-kmers")) == "at least 0"


# ------------------------------------------------------------------------------------------ values

def test_set_value_stores_and_drops_default_equal(cat, state):
    rec = rec_of(cat, "min-kraken-unique-kmers")
    assert rows.get_value(state, rec) == 50
    assert not rows.is_changed(state, rec)
    assert rows.set_value(state, rec, 100) is True
    assert state.options["min-kraken-unique-kmers"] == 100
    assert rows.is_changed(state, rec) and rows.get_value(state, rec) == 100
    assert rows.set_value(state, rec, 50) is False                  # equals the default: the override disappears
    assert "min-kraken-unique-kmers" not in state.options
    rows.set_value(state, rec, 7)
    rows.reset_value(state, rec)
    assert not rows.is_changed(state, rec)


def test_config_only_option_routes_through_set_config(cat, state):
    rec = rec_of(cat, "config.damage.ancient_damage_threshold")
    assert rows.is_config_only(rec)
    default = rows.get_value(state, rec)
    assert rows.set_value(state, rec, 0.005) is True
    assert state.config_overrides["damage"]["ancient_damage_threshold"] == 0.005
    assert rec.id not in state.options
    assert rows.is_changed(state, rec)
    rows.reset_value(state, rec)
    assert not rows.is_changed(state, rec) and rows.get_value(state, rec) == default
    rows.set_value(state, rec, 0.005)
    assert rows.set_value(state, rec, default) is False and not state.config_overrides


def test_inverted_switches_show_the_opposite_value(cat, state):
    rec = rec_of(cat, "no-captive-prone")
    assert rows.to_display(rec, True) is False and rows.from_display(rec, False) is True
    assert rows.format_value(rec, True) == "off"
    assert rows.to_display(rec_of(cat, "shared-db"), True) is True


def test_format_value(cat):
    r = rec_of(cat, "min-kraken-unique-kmers")
    assert rows.format_value(r, None) == "none"
    assert rows.format_value(r, 50) == "50"
    assert rows.format_value(rec_of(cat, "min-composite-authenticity"), 0.2) == "0.2"
    assert rows.format_value(rec_of(cat, "shared-db"), False) == "off"
    assert rows.format_value(rec_of(cat, "plausible-taxon"), ["a", "b"]) == "a, b"


def test_default_info_text(cat, state):
    defaults = state.defaults()
    info = rows.default_info(rec_of(cat, "min-kraken-unique-kmers"), defaults["min-kraken-unique-kmers"])
    assert info.text == "default: 50 (built in)" and not info.automatic
    auto = rows.default_info(rec_of(cat, "threads"), defaults["threads"])
    assert auto.text == "default: automatic" and auto.automatic
    assert "chooses" in auto.tooltip
    shipped = rows.default_info(rec_of(cat, "regional-prior-weight"), defaults["regional-prior-weight"])
    assert "shipped configuration" in shipped.text
    assert rows.default_info(rec_of(cat, "threads"), None).text == "default: not set"


def test_hint_text_unchanged_changed_automatic_and_missing(cat, state):
    defaults = state.defaults()
    kmers = rec_of(cat, "min-kraken-unique-kmers")
    assert rows.hint_text(kmers, defaults["min-kraken-unique-kmers"]) == "default"
    assert rows.hint_text(kmers, defaults["min-kraken-unique-kmers"], True) == "default 50"
    threads = rec_of(cat, "threads")
    assert rows.hint_text(threads, defaults["threads"]) == "default: automatic"
    assert rows.hint_text(threads, defaults["threads"], True) == "default: automatic"
    assert rows.hint_text(threads, defaults["threads"], automatic_text="the file Fillet supplies") == \
        "default: the file Fillet supplies"
    assert rows.hint_text(threads, None) == "default: not set"
    # the source of the default never appears in the hint (it is in default_info and the ? card)
    for rec in cat.records:
        if rec.scope == "sample" or rec.id not in defaults:
            continue
        for changed in (False, True):
            text = rows.hint_text(rec, defaults[rec.id], changed)
            assert text.startswith("default") and "(built in)" not in text and "shipped configuration" not in text, rec.id


def test_hint_text_truncates_a_long_default(cat, state):
    rec = rec_of(cat, "plausible-taxon")
    default = rows.Default(value=["x" * 80], source="argparse", note="")
    text = rows.hint_text(rec, default, True)
    assert text.endswith("...") and len(text) <= len("default ") + rows.MAX_DEFAULT_CHARS


def test_status_suffix_is_silent_for_validated_defaults(cat):
    seen = {}
    for rec in cat.records:
        seen.setdefault(rec.status, rows.status_suffix(rec))
    assert seen.get("validated-default") == ""
    for status, word in (("opt-in", "opt-in"), ("provisional", "provisional"), ("experimental", "experimental"),
                         ("unwired", "not wired")):
        if status in seen:
            assert seen[status] == word
    assert all(isinstance(v, str) for v in seen.values())


# ----------------------------------------------------------------------------------------- coercion

def test_coerce_int_float_choice_and_blank(cat):
    kmers = rec_of(cat, "min-kraken-unique-kmers")
    assert rows.coerce_text(kmers, " 75 ") == (75, None)
    assert rows.coerce_text(kmers, "75.0") == (75, None)
    assert rows.coerce_text(kmers, "") == (None, None)
    assert rows.coerce_text(kmers, "abc")[1] == "enter a whole number"
    assert rows.coerce_text(kmers, "7.5")[1] == "enter a whole number"
    assert rows.coerce_text(kmers, "-1")[1] == "must be at least 0"
    comp = rec_of(cat, "min-composite-authenticity")
    assert rows.coerce_text(comp, "0.35") == (0.35, None)
    assert rows.coerce_text(comp, "1.5")[1] == "must be at most 1.0"
    assert rows.coerce_text(comp, "x")[1] == "enter a number"
    assert rows.coerce_text(comp, "nan")[1] is not None
    mode = rec_of(cat, "ref-mode")
    assert rows.coerce_text(mode, "full") == ("full", None)
    assert "choose one of" in rows.coerce_text(mode, "everything")[1]


def test_coerce_lists_and_text(cat):
    lst = rec_of(cat, "plausible-taxon")
    assert rows.coerce_text(lst, "Zea mays:1.5, Bos taurus ; Ovis aries\nSus scrofa") == (
        ["Zea mays:1.5", "Bos taurus", "Ovis aries", "Sus scrofa"], None)
    assert rows.coerce_text(lst, " , ") == (None, None)
    assert rows.parse_list_text("a,,b") == ["a", "b"]
    assert rows.coerce_text(rec_of(cat, "prefix"), "  run_a ") == ("run_a", None)


# ------------------------------------------------------------------------------------------ blocking

def test_unwired_rows_are_blocked_with_the_catalogue_reason(cat, state):
    rec = rec_of(cat, "threads-per-sample")
    reason = rows.blocked_reason(state, rec)
    assert reason and "no effect" in reason.lower()
    info = rows.row_info(state, rec)
    assert not info.enabled and info.disabled_reason == reason


def test_dependency_blocks_until_the_other_option_is_set(cat, state):
    rec = rec_of(cat, "custom-ref-taxid-map")
    reason = rows.blocked_reason(state, rec)
    assert reason and rec_of(cat, "custom-ref-fasta").label in reason
    state.set_option("custom-ref-fasta", ["/x/a.fa"])
    assert rows.blocked_reason(state, rec) is None
    assert "custom-ref-taxid-map" in rows.dependents_of("custom-ref-fasta")
    sim = rec_of(cat, "simulation-min-resolution-fraction")
    assert rows.blocked_reason(state, sim)
    state.set_option("simulation", True)
    assert rows.blocked_reason(state, sim) is None


def test_condition_met_forms(state):
    state.set_option("simulation", True)
    assert rows.condition_met(state, {"id": "simulation", "when": "true"})
    assert not rows.condition_met(state, {"id": "simulation", "when": "false"})
    assert rows.condition_met(state, {"id": "does-not-exist", "when": "set"})
    state.set_option("ref-mode", "full")
    assert rows.condition_met(state, {"id": "ref-mode", "when": "== full"})
    assert rows.condition_met(state, {"id": "ref-mode", "when": "!= organelles-only"})


def test_bool_without_a_flag_for_the_other_value_is_blocked(cat):
    assert rows.bool_blocked(rec_of(cat, "verbose"), "batch")          # default on, no flag turns it off
    assert not rows.bool_blocked(rec_of(cat, "viewer"), "batch")
    assert not rows.bool_blocked(rec_of(cat, "yes"), "batch")
    assert not rows.bool_blocked(rec_of(cat, "min-length"), "batch")


def test_inert_option_is_blocked(cat, state):
    for rec in cat.records:
        if rec.inert_in and state.workflow in rec.inert_in:
            assert rows.blocked_reason(state, rec) in (rows.INERT_REASON, rec.user_status_note)
            return


def test_row_info_never_raises_for_any_record(cat):
    for wf in RUN_WORKFLOWS:
        st = WizardState(workflow=wf)
        defaults = st.defaults()
        for rec in cat.records_for(wf, "expert", scope="run"):
            info = rows.row_info(st, rec, defaults)
            assert info.id == rec.id and info.kind in KINDS
            assert info.default.text.startswith("default:")
            assert info.enabled == (not info.disabled_reason)


def test_row_info_changed_and_recommended(cat, state):
    rec = rec_of(cat, "ref-mode")
    info = rows.row_info(state, rec)
    assert not info.changed and info.recommended == "organelles-prokaryotes" and info.value == "organelles-prokaryotes"
    assert info.choices and "organelles-prokaryotes-no-plant-mito" in info.choices
    rows.set_value(state, rec, "full")
    assert rows.row_info(state, rec).changed
    assert rows.row_info(state, rec_of(cat, "min-kraken-unique-kmers")).why.endswith(".")


def test_first_sentence():
    assert rows.first_sentence("One thing. Another thing.") == "One thing."
    assert rows.first_sentence("Version 1.5 is used. Later.") == "Version 1.5 is used."
    assert rows.first_sentence("no stop") == "no stop"


# ------------------------------------------------------------------------- filter / level / sections

def test_filter_matches_label_summary_flag_and_key(cat):
    rec = rec_of(cat, "ref-mode")
    assert rows.matches_filter(rec, rows.parse_filter("reference scope"))
    assert rows.matches_filter(rec, rows.parse_filter("--ref-mode"))
    assert rows.matches_filter(rec, rows.parse_filter("REF-MODE"))
    assert not rows.matches_filter(rec, rows.parse_filter("reference zzzzqq"))
    assert rows.matches_filter(rec, [])
    cfg = rec_of(cat, "config.damage.ancient_damage_threshold")
    assert rows.matches_filter(cfg, rows.parse_filter("ancient_damage_threshold"))


def test_visibility_rules(cat, state):
    expert = next(r for r in rows.advanced_records("batch") if r.level == "expert")
    common = next(r for r in rows.advanced_records("batch") if r.level == "common")
    assert rows.visible_in_advanced(state, common, "common", [], False)
    assert not rows.visible_in_advanced(state, expert, "common", [], False)
    assert not rows.visible_in_advanced(state, expert, "advanced", [], False)
    assert rows.visible_in_advanced(state, expert, "expert", [], False)
    # a changed value is shown whatever the level (a hidden change would be a trap) ...
    rows.set_value(state, expert, _other_value(state, expert))
    assert rows.visible_in_advanced(state, expert, "common", [], False)
    # ... and "changed only" hides everything else
    assert rows.visible_in_advanced(state, expert, "common", [], True)
    assert not rows.visible_in_advanced(state, common, "common", [], True)
    # a text filter still applies to a changed value
    assert not rows.visible_in_advanced(state, expert, "common", ["zzzzqq"], False)


def _other_value(state, rec):
    kind = rows.editor_kind(rec)
    cur = rows.get_value(state, rec)
    if kind == "bool":
        return not cur
    if kind == "int":
        return (cur or 0) + 7
    if kind == "float":
        return (cur or 0.0) + 0.25
    if kind == "choice":
        return next(c for c in rows.effective_choices(rec) if c != cur)
    if kind == "str_list":
        return ["x"]
    return "value"


def test_experimental_group_needs_expert_level(cat, state):
    exp = [r for r in rows.advanced_records("batch") if r.group == "experimental"]
    assert exp
    assert not rows.visible_in_advanced(state, exp[0], "advanced", [], False)
    assert rows.visible_in_advanced(state, exp[0], "expert", [], False)


def test_filter_summary_counts_hidden_matches(cat, state):
    records = rows.advanced_records("batch")
    shown_c, hidden_c = rows.filter_summary(state, records, "common", [], False)
    shown_e, hidden_e = rows.filter_summary(state, records, "expert", [], False)
    assert shown_e == len(records) and hidden_e == 0
    assert shown_c + hidden_c == len(records) and hidden_c > 0


def test_section_plan_follows_group_order_and_covers_every_record(cat):
    order = [g["id"] for g in cat.groups]
    for wf in RUN_WORKFLOWS:
        plan = rows.section_plan(wf)
        ids = [p.group_id for p in plan]
        assert ids == sorted(ids, key=order.index)
        assert ids[-1] == "experimental" or "experimental" not in ids
        flat = [r.id for p in plan for r in p.records]
        assert len(flat) == len(set(flat))
        assert sorted(flat) == sorted(r.id for r in rows.advanced_records(wf))
        assert all(r.status != "unwired" for p in plan for r in p.records)
        assert all(p.records for p in plan)


def test_unwired_list_excludes_the_template_button(cat):
    ids = [r.id for r in rows.unwired_records("batch")]
    assert "threads-per-sample" in ids and "evalue" in ids
    assert "generate-template" not in ids
    assert all(r.status == "unwired" for r in rows.unwired_records("batch"))


def test_changed_counts_and_line(cat, state):
    assert rows.changed_line(state).startswith("0 of ")
    total = len(rows.all_setting_records("batch"))
    assert rows.changed_line(state) == "0 of %d settings changed from default." % total
    state.set_option("ref-mode", "full")
    state.set_config("damage", "ancient_damage_threshold", 0.005)
    assert rows.changed_line(state) == "2 of %d settings changed from default." % total
    assert rows.count_changed(state, [rec_of(cat, "ref-mode")]) == 1


# --------------------------------------------------------------------------------------------- presets

def test_presets_load_and_levels():
    presets = {p.id: p for p in rows.load_presets()}
    assert {"v1-validated-defaults", "benchmark-run-simulation"} <= set(presets)
    assert presets["v1-validated-defaults"].reset_all and not presets["v1-validated-defaults"].options
    common = [p.id for p in rows.presets_for_level("common")]
    assert "v1-validated-defaults" in common and "benchmark-run-simulation" not in common
    assert "benchmark-run-simulation" in [p.id for p in rows.presets_for_level("expert")]


def test_preset_diff_then_apply(cat, state):
    presets = {p.id: p for p in rows.load_presets()}
    bench = presets["benchmark-run-simulation"]
    changes = rows.preset_changes(state, bench)
    assert {c.option_id for c in changes} == {"track-dropped-reads", "benchmark", "stop-on-error", "yes", "per-sample-plausibility"}
    assert any(c.option_id == "per-sample-plausibility" and c.old == "on" and c.new == "off" for c in changes)
    rows.apply_preset(state, bench)
    assert state.options["benchmark"] is True and state.options["per-sample-plausibility"] is False
    assert rows.preset_changes(state, bench) == []                     # nothing left to change
    v1 = presets["v1-validated-defaults"]
    state.set_option("ref-mode", "full")
    diff = rows.preset_changes(state, v1)
    assert {c.option_id for c in diff} >= {"ref-mode", "benchmark"}
    assert all(c.new.endswith("(default)") for c in diff)
    rows.apply_preset(state, v1)
    assert state.options == {} and state.config_overrides == {}


def test_reset_all_changes_lists_everything(state):
    state.set_option("ref-mode", "full")
    state.set_config("damage", "ancient_damage_threshold", 0.005)
    ids = {c.option_id for c in rows.reset_all_changes(state)}
    assert ids == {"ref-mode", "config.damage.ancient_damage_threshold"}
    text = rows.changes_text(rows.reset_all_changes(state))
    assert "Reference scope: full -> default" in text
    many = [rows.Change("a%d" % i, "L%d" % i, "1", "2") for i in range(30)]
    assert rows.changes_text(many, 5).splitlines()[-1] == "... and 25 more"


def test_resettable_excludes_inputs_and_workflow_options(cat):
    assert rows.resettable(rec_of(cat, "ref-mode"))
    assert rows.resettable(rec_of(cat, "config.damage.ancient_damage_threshold"))
    assert rows.resettable(rec_of(cat, "threads"))
    for rid in ("outdir", "log-file", "nodes", "blast-db-dir", "metadata", "regional-taxa", "captive-prone", "from-stage",
                "custom-ref-fasta", "sample-id"):
        rec = cat.find(rid)
        if rec is not None:
            assert not rows.resettable(rec), rid


def test_reset_settings_keeps_paths_and_the_workflow_option(state):
    state.set_option("ref-mode", "full")
    state.set_option("outdir", "/data/out")
    state.set_option("nodes", "/db/nodes.dmp")
    state.set_option("from-stage", "classify")
    state.set_config("damage", "ancient_damage_threshold", 0.005)
    assert rows.reset_settings(state) == 2
    assert state.options == {"outdir": "/data/out", "nodes": "/db/nodes.dmp", "from-stage": "classify"}
    assert not state.config_overrides
    ids = {c.option_id for c in rows.reset_all_changes(state)}
    assert ids == set()


def test_v1_preset_does_not_wipe_inputs(state):
    v1 = {p.id: p for p in rows.load_presets()}["v1-validated-defaults"]
    state.set_option("outdir", "/data/out")
    state.set_option("min-length", 40)
    diff = rows.preset_changes(state, v1)
    assert [c.option_id for c in diff] == ["min-length"]
    rows.apply_preset(state, v1)
    assert state.options == {"outdir": "/data/out"}


def test_rich_tooltip_escapes_text(cat):
    html_text = rows.rich_tooltip(rec_of(cat, "min-kraken-unique-kmers"))
    assert html_text.startswith("<div") and "<b>Screening strictness</b>" in html_text
    assert "--min-kraken-unique-kmers" in html_text and "<b>Why this default.</b>" in html_text
    assert "<script" not in html_text


def test_path_must_exist(cat):
    assert not rows.path_must_exist(rec_of(cat, "outdir"))
    assert not rows.path_must_exist(rec_of(cat, "log-file"))
    assert not rows.path_must_exist(rec_of(cat, "eco-cache-dir"))
    assert rows.path_must_exist(rec_of(cat, "regional-taxa"))
