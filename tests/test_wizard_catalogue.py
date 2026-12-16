"""Structure tests for the wizard option catalogue (generated + human-owned text)."""
from __future__ import annotations

import argparse
import importlib.util
import inspect
import json
from pathlib import Path

import pytest

from fillet import batchmeta
from fillet import cli as fcli
from fillet.wizard import _toml

REPO_ROOT = Path(__file__).resolve().parents[1]
TOOL_PATH = REPO_ROOT / "tools" / "wizard" / "build_catalogue.py"
GENERATED = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "catalogue_generated.json"
TEXT = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "catalogue_text.toml"
DEFAULT_CONFIG = REPO_ROOT / "src" / "fillet" / "data" / "default_config.toml"


def _load_tool():
    spec = importlib.util.spec_from_file_location("wizard_build_catalogue", TOOL_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def tool():
    return _load_tool()


@pytest.fixture(scope="module")
def catalogue():
    with open(GENERATED, encoding="utf-8") as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def records(catalogue):
    return catalogue["records"]


@pytest.fixture(scope="module")
def by_id(records):
    return {r["id"]: r for r in records}


@pytest.fixture(scope="module")
def text_options():
    with open(TEXT, "rb") as fh:
        return _toml.load(fh)["option"]


@pytest.fixture(scope="module")
def live_subparsers():
    parser = fcli.build_parser()
    subs = {}
    for act in parser._actions:
        if isinstance(act, argparse._SubParsersAction):
            subs.update(act.choices)
    return subs


def test_imports_from_this_clone():
    assert Path(fcli.__file__).resolve().is_relative_to(REPO_ROOT / "src")


def test_generator_check_passes(tool):
    assert tool.main(["--check"]) == 0


def test_generator_is_deterministic(tool):
    first = tool.render(tool.build_catalogue())
    second = tool.render(tool.build_catalogue())
    assert first == second


def test_ids_unique(records):
    ids = [r["id"] for r in records]
    assert len(ids) == len(set(ids))


def test_every_cli_flag_has_exactly_one_record(tool, records, live_subparsers):
    owners = {}
    for rec in records:
        if not rec["cli"]:
            continue
        for command in rec["commands"]:
            for flag in rec["cli"]["per_command"][command]["flags"]:
                owners.setdefault((command, flag), []).append(rec["id"])
    for command in tool.WORKFLOWS + tool.PREPARE_COMMANDS:
        for act in live_subparsers[command]._actions:
            if isinstance(act, (argparse._HelpAction, argparse._SubParsersAction)):
                continue
            for flag in act.option_strings:
                assert len(owners.get((command, flag), [])) == 1, (command, flag, owners.get((command, flag)))


def test_every_record_maps_to_a_live_flag(tool, records, live_subparsers):
    for rec in records:
        if not rec["cli"]:
            continue
        for command in rec["commands"]:
            live_flags = set()
            for act in live_subparsers[command]._actions:
                live_flags.update(act.option_strings)
            for flag in rec["cli"]["per_command"][command]["flags"]:
                assert flag in live_flags, (rec["id"], command, flag)


def test_scope_matches_commands(tool, records):
    for rec in records:
        if rec["scope"] == "prepare":
            assert set(rec["commands"]) <= set(tool.PREPARE_COMMANDS), rec["id"]
            assert rec["id"].startswith("prepare.")
        elif rec["scope"] == "run":
            assert set(rec["commands"]) <= set(tool.WORKFLOWS), rec["id"]
        elif rec["scope"] == "site":
            assert set(rec["commands"]) <= set(tool.SITE_COMMANDS), rec["id"]
            assert rec["id"].startswith("site.")
        else:
            assert rec["scope"] == "sample"
            assert rec["id"].startswith("sheet.")


def test_every_toml_key_has_a_record(tool, records):
    rows = tool.parse_config_keys(DEFAULT_CONFIG)
    covered = {(r["config"]["section"], r["config"]["key"]) for r in records if r["config"]}
    for row in rows:
        assert (row["section"], row["key"]) in covered, row
    # live and commented keys are both present
    assert any(r["commented_out"] for r in rows)
    assert any(r["live"] for r in rows)


def test_toml_only_ids_follow_the_rule(records):
    for rec in records:
        if rec["cli"] is None and rec["config"]:
            c = rec["config"]
            assert rec["id"] == "config.%s.%s" % (c["section"], c["key"])


def test_toml_default_matches_live_file(records):
    with open(DEFAULT_CONFIG, "rb") as fh:
        live = _toml.load(fh)
    for rec in records:
        c = rec["config"]
        if not c or not c["live"]:
            continue
        node = live
        for part in c["section"].split("."):
            node = node[part]
        assert node[c["key"]] == c["toml_default"], rec["id"]


def test_quick_lca_join_counts(tool, records):
    quick = [r for r in records if r["cli"] and r["cli"].get("quick_lca")]
    assert len(quick) == len(fcli.QUICK_LCA_FLAGS) == 45
    assert sum(1 for r in quick if r["config"]["live"]) == 31
    by_flag = {r["cli"]["positive_flag"]: r for r in quick}
    for flag, section, key, _caster in fcli.QUICK_LCA_FLAGS:
        rec = by_flag[flag]
        assert rec["id"] == flag[2:]
        assert (rec["config"]["section"], rec["config"]["key"]) == (section, key)
        # a joined key never gets a second, TOML-only record
        assert "config.%s.%s" % (section, key) not in {r["id"] for r in records}


def test_toml_only_live_count_is_consistent(tool, records):
    rows = tool.parse_config_keys(DEFAULT_CONFIG)
    live_total = sum(1 for r in rows if r["live"])
    joined_live = sum(1 for r in records if r["cli"] and r["config"] and r["config"]["live"])
    only_live = sum(1 for r in records if r["cli"] is None and r["config"] and r["config"]["live"])
    assert joined_live + only_live == live_total
    assert only_live == 135        # 128 + the two [runtime] keys of follow-up 1 + the four T1-guard keys (W210) + export.gui_cache (1.1.1)


def test_sheet_columns(tool, records):
    sheet = {r["sheet"]["column"]: r for r in records if r["scope"] == "sample"}
    for col in batchmeta._TEMPLATE_HEADERS:
        assert col in sheet and not sheet[col]["sheet"]["hidden"]
        assert sheet[col]["help"] == batchmeta._TEMPLATE_DESCRIPTIONS[col]
    for col in batchmeta._TEMPLATE_MANDATORY:
        assert sheet[col]["sheet"]["mandatory"]
    for col in batchmeta._TEMPLATE_RECOMMENDED:
        assert sheet[col]["sheet"]["recommended"]
    assert sheet["platform"]["sheet"]["choices"] == list(batchmeta.PLATFORMS)
    assert sheet["control_type"]["sheet"]["choices"] == list(batchmeta.CONTROL_TYPES)
    assert sheet["udg_treatment"]["sheet"]["choices"] == sorted(batchmeta._VALID_UDG_TREATMENTS)
    assert sheet["sample_type"]["sheet"]["choices"] == sorted(batchmeta._VALID_SAMPLE_TYPES)
    hidden = {c for c, r in sheet.items() if r["sheet"]["hidden"]}
    assert hidden == set(tool.HIDDEN_SHEET_COLUMNS)
    source = inspect.getsource(batchmeta.load_batch_metadata)
    for col in hidden:
        assert '"%s"' % col in source, col
    for alias, canon in tool.SHEET_ALIASES.items():
        assert '"%s"' % alias in source, alias
        assert alias in sheet[canon]["sheet"]["aliases"]


# ---------------------------------------------------------------------------
# Id rules and edge cases
# ---------------------------------------------------------------------------

def test_negative_only_flags_collapse_to_positive_concept(by_id):
    rec = by_id["shared-db"]
    assert rec["commands"] == ["batch"]
    assert rec["cli"]["inverse"] == "--no-shared-db"
    assert rec["cli"]["positive_flag"] is None
    assert rec["cli"]["negative_only"] is True
    assert rec["cli"]["dest"] == "use_shared_db"
    assert rec["cli"]["bool_default"] is True
    assert "no-shared-db" not in by_id
    for rid, flag in (("dedup", "--no-dedup"), ("merge", "--no-merge"), ("viewer", "--no-viewer"),
                      ("curate-refs", "--no-curate-refs")):
        assert by_id[rid]["cli"]["inverse"] == flag
        assert by_id[rid]["cli"]["bool_default"] is True


def test_uniqweight_pair_collapses_across_parsers(by_id):
    rec = by_id["uniqweight"]
    assert rec["commands"] == ["batch", "metagenome", "classify"]
    assert rec["cli"]["positive_flag"] == "--uniqweight"
    assert rec["cli"]["inverse"] == "--no-uniqweight"
    assert rec["cli"]["dest"] == "no_uniweight"
    assert set(rec["cli"]["flags"]) == {"--uniqweight", "--uniweight", "--no-uniqweight", "--no-uniweight"}
    assert rec["cli"]["bool_default"] is True
    assert "no-uniqweight" not in by_id and "uniweight" not in by_id


def test_resume_pair(by_id):
    rec = by_id["resume"]
    assert rec["commands"] == ["batch", "metagenome"]
    assert rec["cli"]["positive_flag"] == "--resume"
    assert rec["cli"]["inverse"] == "--no-resume"
    assert "no-resume" not in by_id


def test_sqlite_viewer_pair_spans_negative_only_and_pair_commands(by_id):
    rec = by_id["sqlite-viewer"]
    assert rec["commands"] == ["batch", "metagenome", "classify"]
    assert rec["cli"]["inverse"] == "--no-sqlite-viewer"
    assert rec["cli"]["positive_flag"] == "--sqlite-viewer"


def test_value_flag_and_off_switch_with_similar_names_stay_separate(by_id):
    # --never-implausible FILE (path) and --no-never-implausible (switch) are not a boolean pair.
    for base in ("never-implausible", "captive-prone"):
        value = by_id[base]
        switch = by_id["no-" + base]
        assert value["cli"]["action"] == "store"
        assert value["cli"]["inverse"] is None
        assert switch["cli"]["action"] == "store_false"
        assert switch["cli"]["flags"] == ["--no-" + base]
        assert value["cli"]["dest"] != switch["cli"]["dest"]


def test_dest_flag_mismatches(by_id):
    rec = by_id["max-eukaryote-stacking-windows"]
    assert rec["cli"]["dest"] == "max_stack_concentration_filter_eukaryotes_max_windows"
    assert rec["cli"]["quick_lca"] is True
    assert (rec["config"]["section"], rec["config"]["key"]) == (
        "summary", "max_stack_concentration_filter_eukaryotes_max_windows")
    assert by_id["uniqweight"]["cli"]["dest"] == "no_uniweight"


def test_threads_default_is_runtime_and_help_is_masked(by_id):
    rec = by_id["threads"]
    assert rec["cli"]["argparse_default"] == "RUNTIME"
    assert str(fcli._DEFAULT_THREADS) not in rec["help"].split() or fcli._DEFAULT_THREADS < 10
    assert "<DEFAULT_THREADS>" in rec["help"]


def test_repeated_definitions_collapse_with_commands_list(by_id):
    for rid in ("min-kraken-unique-kmers", "ref-mode", "min-bitscore", "mode"):
        assert by_id[rid]["commands"] == ["batch", "metagenome", "classify"][: len(by_id[rid]["commands"])]
        assert len(by_id[rid]["commands"]) >= 2
    assert set(by_id["threads"]["commands"]) == {"batch", "metagenome"}


def test_prepare_ids_are_separate_from_run_ids(by_id):
    assert "prepare.threads" in by_id and "threads" in by_id
    assert by_id["prepare.threads"]["commands"] != by_id["threads"]["commands"]
    assert set(by_id["prepare.outdir"]["commands"]) == {"download-nt", "update-taxonomy"}


def test_no_machine_specific_values(catalogue):
    text = json.dumps(catalogue)
    assert "/home/" not in text


# ---------------------------------------------------------------------------
# Text file agreement
# ---------------------------------------------------------------------------

def test_text_and_generated_ids_agree(records, text_options):
    generated = {r["id"] for r in records}
    assert set(text_options) == generated


def test_levels_status_group_page_are_legal(tool, catalogue, text_options):
    meta = catalogue["meta"]
    groups = {g["id"] for g in meta["groups"]}
    for rid, t in text_options.items():
        assert t["level"] in meta["levels"], rid
        assert t["status"] in meta["statuses"], rid
        assert t["group"] in groups, rid
        assert t["page"] in meta["pages"], rid
        if "stage" in t:
            assert isinstance(t["stage"], int) and 0 <= t["stage"] <= 5, rid
        if t["status"] in ("unwired", "experimental", "deprecated"):
            assert t.get("status_note"), rid


def test_text_file_carries_only_known_fields(text_options):
    # Classification, the validation-rule fields (rules, range, depends_on, conflicts, risk, inert_in) and the
    # user-facing prose fields.
    allowed = {"level", "group", "page", "stage", "status", "status_note", "code_fallback_default",
               "rules", "range", "depends_on", "conflicts", "risk", "inert_in",
               "label", "question", "summary", "recommended", "why_default", "when_to_change", "effects",
               "default_note", "choice_notes", "manual", "source", "draft", "decision", "type", "choices",
               "aliases", "requires_tool", "optimised"}
    for rid, t in text_options.items():
        assert set(t) <= allowed, (rid, set(t) - allowed)
        if "optimised" in t:
            assert t["optimised"] is True and t["status"] == "validated-default", rid


def test_key_and_common_seeds(by_id, text_options):
    levels = [t["level"] for t in text_options.values()]
    assert levels.count("key") == 12
    assert levels.count("common") >= 45
    for rid in ("ref-mode", "min-composite-authenticity", "threads", "sheet.udg_treatment"):
        assert text_options[rid]["level"] == "key"
    for rid in text_options:
        if rid.startswith("config.weights."):
            assert text_options[rid]["level"] == "expert"


def test_seeded_statuses(text_options):
    assert text_options["threads-per-sample"]["status"] == "unwired"
    assert text_options["evalue"]["status"] == "unwired"
    assert text_options["dirichlet-alpha"]["status"] == "experimental"
    assert text_options["anchor-pull"]["status"] == "opt-in"
    assert text_options["min-bitscore"]["status"] == "validated-default"


def test_seed_text_refuses_to_overwrite(tool, tmp_path):
    existing = tmp_path / "text.toml"
    existing.write_text("# human edits\n", encoding="utf-8")
    assert tool.main(["--seed-text", str(existing)]) == 1
    assert existing.read_text(encoding="utf-8") == "# human edits\n"


# ---------------------------------------------------------------------------
# Merged catalogue (fillet.wizard.catalogue)
# ---------------------------------------------------------------------------

SCHEMA_TOOL_PATH = REPO_ROOT / "tools" / "wizard" / "build_schema.py"
SCHEMA = REPO_ROOT / "src" / "fillet" / "data" / "wizard" / "fillet_run.schema.json"


@pytest.fixture(scope="module")
def merged():
    from fillet.wizard.catalogue import load_catalogue
    return load_catalogue()


@pytest.fixture(scope="module")
def schema_tool():
    spec = importlib.util.spec_from_file_location("wizard_build_schema", SCHEMA_TOOL_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _raw_pair():
    import copy
    from fillet.wizard import catalogue as cmod
    gen = copy.deepcopy(cmod._read_json("catalogue_generated.json"))
    text = copy.deepcopy(cmod._read_text_toml())
    return cmod, gen, text


def test_merged_catalogue_loads_all_records(merged, records):
    assert len(merged) == len(records) == 435      # +pool-blanks (--no-pool-blanks); +export.gui_cache (1.1.1); 419 + 4 follow-up-1 + 4 T1-guard keys + --no-t1-guard + gbif-basis, site.gbif-basis, plausibility-region + refking-locus-fix, refking-locus-cap
    assert merged.get("ref-mode").level == "key"
    assert merged.find("ref-mode") is merged.get("ref-mode")
    assert merged.get("min-bitscore").emit == "cli" and merged.get("min-bitscore").is_quick_lca
    assert merged.get("config.assignment.outside_best_hit_floor").emit == "config"
    with pytest.raises(KeyError):
        merged.get("nope")


def test_lookups_by_flag_dest_config_alias(merged):
    assert merged.by_flag("--ref-mode").id == "ref-mode"
    assert merged.by_flag("--no-shared-db", "batch").id == "shared-db"
    assert merged.by_flag("--uniweight").id == "uniqweight"
    assert merged.by_flag("--threads", "classify") is None
    assert merged.by_dest("no_uniweight", "batch").id == "uniqweight"
    assert merged.by_dest("use_shared_db", "batch").id == "shared-db"
    assert merged.by_config("hit_filters", "min_bitscore").id == "min-bitscore"
    assert merged.by_config("damage.recovery", "max_clip_recover").id == "config.damage.recovery.max_clip_recover"
    assert merged.by_alias("nothing") is None


def test_records_for_levels_and_order(merged):
    common = merged.records_for("batch", "common")
    everything = merged.records_for("batch")
    assert 0 < len(common) < len(everything)
    assert {r.level for r in common} <= {"key", "common"}
    assert all(r.applies_to("batch") for r in everything)
    pages = [merged.pages.index(r.page) for r in everything]
    assert pages == sorted(pages)
    assert not any(r.applies_to("classify") is False for r in merged.records_for("classify"))
    assert {r.scope for r in merged.records_for("prepare-databases")} == {"prepare"}
    assert all(r.page == "databases" for r in merged.records_for("batch", page="databases"))
    grouped = merged.by_group(merged.records_for("batch", "common", page="databases"))
    assert grouped and grouped[0][0]["id"] == "databases"


def test_record_types(merged):
    assert merged.get("shared-db").type == "bool"
    assert merged.get("min-bitscore").type == "float"
    assert merged.get("max-hits-per-read").type == "int"
    assert merged.get("ref-mode").type == "choice" and "full" in merged.get("ref-mode").choices
    assert merged.get("threads").type == "threads"
    assert merged.get("kraken-db").type == "path"
    assert merged.get("input").type == "path_list"
    assert merged.get("plausible-taxon").type == "str_list"


def test_conflict_text_type_vs_generated_type_is_an_error():
    cmod, gen, text = _raw_pair()
    text["option"]["min-bitscore"]["type"] = "int"
    with pytest.raises(cmod.CatalogueError, match="min-bitscore"):
        cmod.build_catalogue(gen, text)


def test_conflict_choices_differ_is_an_error():
    cmod, gen, text = _raw_pair()
    text["option"]["ref-mode"]["choices"] = ["full", "other"]
    with pytest.raises(cmod.CatalogueError, match="ref-mode"):
        cmod.build_catalogue(gen, text)


def test_missing_and_stray_text_entries_are_errors():
    cmod, gen, text = _raw_pair()
    del text["option"]["ref-mode"]
    with pytest.raises(cmod.CatalogueError, match="without a text entry"):
        cmod.build_catalogue(gen, text)
    cmod, gen, text = _raw_pair()
    text["option"]["ghost"] = dict(text["option"]["min-bitscore"])
    with pytest.raises(cmod.CatalogueError, match="without a generated record"):
        cmod.build_catalogue(gen, text)


def test_illegal_level_is_an_error():
    cmod, gen, text = _raw_pair()
    text["option"]["ref-mode"]["level"] = "mega"
    with pytest.raises(cmod.CatalogueError, match="level"):
        cmod.build_catalogue(gen, text)


def test_duplicate_flag_and_alias_claims_are_errors():
    cmod, gen, text = _raw_pair()
    by_id = {r["id"]: r for r in gen["records"]}
    # make min-qcov claim another record's flag
    victim = by_id["min-pident"]["cli"]["per_command"]["batch"]["flags"][0]
    by_id["min-qcov"]["cli"]["per_command"]["batch"]["flags"] = [victim]
    with pytest.raises(cmod.CatalogueError, match="claimed by both"):
        cmod.build_catalogue(gen, text)
    cmod, gen, text = _raw_pair()
    text["option"]["ref-mode"]["aliases"] = ["old-name"]
    text["option"]["min-bitscore"]["aliases"] = ["old-name"]
    with pytest.raises(cmod.CatalogueError, match="alias"):
        cmod.build_catalogue(gen, text)


def test_alias_lookup_resolves_renamed_ids():
    cmod, gen, text = _raw_pair()
    text["option"]["ref-mode"]["aliases"] = ["reference-mode"]
    cat = cmod.build_catalogue(gen, text)
    assert cat.find("reference-mode").id == "ref-mode" and cat.by_alias("reference-mode").id == "ref-mode"


# ---------------------------------------------------------------------------
# JSON schema
# ---------------------------------------------------------------------------

def test_schema_check_passes(schema_tool):
    assert schema_tool.main(["--check"]) == 0


def test_schema_check_detects_staleness(schema_tool, tmp_path):
    stale = tmp_path / "stale.schema.json"
    stale.write_text("{}\n", encoding="utf-8")
    assert schema_tool.main(["--check", "--out", str(stale)]) == 1
    assert schema_tool.main(["--check", "--out", str(tmp_path / "absent.json")]) == 1


def test_schema_is_deterministic(schema_tool):
    assert schema_tool.render(schema_tool.build_schema()) == schema_tool.render(schema_tool.build_schema())


# ---------------------------------------------------------------------------
# Generated options reference (docs/OPTIONS_REFERENCE.md)
# ---------------------------------------------------------------------------

REFERENCE_TOOL_PATH = REPO_ROOT / "tools" / "wizard" / "build_options_reference.py"


@pytest.fixture(scope="module")
def reference_tool():
    spec = importlib.util.spec_from_file_location("wizard_build_options_reference", REFERENCE_TOOL_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_options_reference_check_passes(reference_tool):
    assert reference_tool.main(["--check"]) == 0


def test_options_reference_check_detects_staleness(reference_tool, tmp_path):
    stale = tmp_path / "OPTIONS_REFERENCE.md"
    stale.write_text("old\n", encoding="utf-8")
    assert reference_tool.main(["--check", "--out", str(stale)]) == 1
    assert reference_tool.main(["--check", "--out", str(tmp_path / "absent.md")]) == 1


def test_options_reference_is_deterministic_and_lists_every_option(reference_tool):
    from fillet.wizard.catalogue import load_catalogue
    text = reference_tool.render()
    assert text == reference_tool.render()
    cat = load_catalogue()
    assert "%d options in total." % len(cat.records) in text
    rows = [line for line in text.splitlines() if line.startswith("| ") and not line.startswith("| Option") and not line.startswith("| Source")
            and not line.startswith("| command-line") and not line.startswith("| default_config") and not line.startswith("| built-in")
            and not line.startswith("| chosen at") and not line.startswith("| this computer")]
    assert len(rows) == len(cat.records)
    for group in cat.groups:
        if any(r.group == group["id"] for r in cat.records):
            assert "## %s\n" % group["title"] in text


def test_options_reference_has_no_dates_paths_or_history(reference_tool):
    import re
    text = reference_tool.render()
    assert not re.search(r"\b20\d\d-\d\d-\d\d\b", text)
    assert "/home/" not in text and "/mnt/" not in text
    assert not re.search(r"\bTyler\b|\bCluster \d", text)


def test_schema_shape(schema_tool, merged):
    schema = json.loads(SCHEMA.read_text(encoding="utf-8"))
    assert schema["$schema"].endswith("2020-12/schema")
    props = schema["properties"]
    assert set(props) == {"profile", "inputs", "databases", "plausibility", "outputs", "compute", "options",
                          "prepare", "site", "config", "launch", "provenance", "wizard"}
    assert schema["additionalProperties"] is True
    for name, table in props.items():
        assert table["additionalProperties"] is True, name
    assert props["profile"]["properties"]["workflow"]["enum"] == ["batch", "metagenome", "classify", "prepare-databases",
                                                                         "prepare-site"]
    assert props["options"]["properties"]["ref-mode"]["enum"] == merged.get("ref-mode").choices
    assert props["options"]["properties"]["min-bitscore"]["type"] == "number"
    assert props["options"]["properties"]["max-hits-per-read"]["type"] == "integer"
    assert props["compute"]["properties"]["threads"]["oneOf"][0] == {"const": "auto"}
    assert props["plausibility"]["properties"]["per-sample-plausibility"]["type"] == "boolean"
    assert "outdir" in props["outputs"]["properties"] and "metadata" in props["inputs"]["properties"]
    rec = props["config"]["properties"]["damage"]["properties"]["recovery"]
    assert "max_clip_recover" in rec["properties"] and rec["additionalProperties"] is True
    assert "yes" in props["launch"]["properties"]
    # every non-sample option with a flag is described exactly once
    flat = [k for t in ("inputs", "databases", "plausibility", "outputs", "compute", "options", "prepare", "launch")
            for k in props[t]["properties"]]
    # site options are keyed by their id without the "site." prefix; the ones the site model writes itself are
    # described by the model's own entries instead
    model = {"point", "bbox", "precision", "radius-km", "age-years", "taxa", "out", "gbif", "palaeo"}
    cli_keys = [r.id[8:] if r.scope == "prepare" else r.id for r in merged.records
                if r.scope not in ("sample", "site") and r.cli]
    site_props = props["site"]["properties"]
    assert {r.id[5:] for r in merged.records if r.scope == "site" and r.id[5:] not in model} <= set(site_props)
    assert not {"point", "out", "age-years", "radius-km", "gbif", "palaeo"} & set(site_props)
    assert sorted(k for k in flat if k in set(cli_keys)) == sorted(cli_keys)


def test_schema_has_no_machine_specific_text():
    assert "/home/" not in SCHEMA.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Text completeness (prose written for the key and common records)
# ---------------------------------------------------------------------------

KNOWN_TOPICS = {"overview", "stage0", "stage1", "stage2", "stage3", "stage4", "stage5", "mode", "samples",
                "databases", "prepare_dbs", "plausibility", "key_decisions", "advanced", "compute", "review",
                "launch", "glossary"}
DECISIONS = ["K%d" % n for n in range(1, 11)]


def _words(rec, names=("question", "summary", "why_default", "when_to_change", "risk", "effects")):
    total = sum(len((getattr(rec, n) or "").split()) for n in names)
    return total + sum(len(v.split()) for v in rec.choice_notes.values())


def test_every_record_has_a_label(merged):
    assert [r.id for r in merged.records if not (r.label or "").strip()] == []


def test_key_records_have_all_decision_text(merged):
    keys = [r for r in merged.records if r.level == "key"]
    assert len(keys) == 12
    for rec in keys:
        for name in ("label", "question", "summary", "why_default", "when_to_change", "risk", "source"):
            assert (getattr(rec, name) or "").strip(), (rec.id, name)
        assert rec.manual and rec.manual["topic"] in KNOWN_TOPICS, rec.id
        assert rec.decision in DECISIONS, rec.id
        assert rec.draft and rec.draft.startswith("DRAFT"), rec.id


def test_the_ten_decisions_are_all_covered_with_a_reasonable_amount_of_text(merged):
    groups = {}
    for rec in merged.records:
        if rec.decision:
            groups.setdefault(rec.decision, []).append(rec)
    assert sorted(groups, key=lambda d: int(d[1:])) == DECISIONS
    for decision, recs in groups.items():
        words = sum(_words(r) for r in recs)
        # K4 carries the measured cost of every relaxation, so it is allowed to be longer.
        assert 120 <= words <= (800 if decision == "K4" else 360), (decision, words)


def test_common_records_have_all_text(merged):
    common = [r for r in merged.records if r.level == "common"]
    assert len(common) >= 45
    for rec in common:
        for name in ("label", "summary", "why_default", "when_to_change", "risk"):
            assert (getattr(rec, name) or "").strip(), (rec.id, name)
        words = sum(len((getattr(rec, n) or "").split()) for n in ("summary", "why_default", "when_to_change", "risk"))
        assert 15 <= words <= 80, (rec.id, words)
        if rec.manual:
            assert rec.manual["topic"] in KNOWN_TOPICS, rec.id


def test_every_manual_topic_is_a_known_topic(merged):
    for rec in merged.records:
        if rec.manual:
            assert set(rec.manual) == {"doc", "anchor", "topic"}, rec.id
            assert rec.manual["topic"] in KNOWN_TOPICS, rec.id


def test_options_with_an_automatic_default_explain_it(merged):
    from fillet.wizard.defaults import effective_defaults
    missing = set()
    for workflow in ("batch", "metagenome", "classify"):
        for rid, default in effective_defaults(workflow).items():
            rec = merged.get(rid)
            if rec.level in ("key", "common") and default.source == "auto" and not (rec.default_note or "").strip():
                missing.add(rid)
    assert sorted(missing) == []


def test_every_record_that_is_not_validated_has_a_status_note(merged):
    for rec in merged.records:
        if rec.status != "validated-default":
            assert rec.user_status_note, (rec.id, rec.status)
    assert not [r.id for r in merged.records if (r.status_note or "").upper().startswith("TODO")]


def test_status_follows_the_manual_for_the_documented_opt_ins(merged):
    for rid in ("config.assignment.unconfigured_rank_entropy_ceiling", "config.assignment.entropy_ceiling_ladder_cap_at_order",
                "config.assignment.entropy_pullup_cap_at_lca", "config.assignment.walk_posterior_tolerance",
                "composite-damage-weight-fungi", "cross-clade-graduated", "anchor-pull"):
        assert merged.get(rid).status == "opt-in", rid
    # The shipped values of these two are the validated ones; the opt-in alternatives are described under the choices.
    for rid in ("config.assignment.outside_best_hit_floor_min_score_margin", "config.damage.ancient_damage_threshold"):
        assert merged.get(rid).status == "validated-default", rid
    for rid in ("config.assignment.assignment_package_b", "config.summary.windows_capped_composite_gate",
                "config.assignment.outside_best_hit_floor", "config.assignment.cross_clade_tie_broad_unclassified",
                "config.weights.cross_clade_tie_symmetric", "composite-version"):
        assert merged.get(rid).status == "validated-default", rid
    for rid in ("damage-weight", "dirichlet-alpha", "taxon-damage-weight"):
        assert merged.get(rid).status == "experimental", rid
    # configuration keys that no code reads are marked as not wired
    for rid in ("config.weights.habitat_prior", "config.weights.control_penalty", "config.assignment.allow_unresolved",
                "config.assignment.prefer_stable_ancestor", "config.summary.min_hard_reads_report",
                "config.summary.min_weighted_reads_report", "config.damage.udg_partial_terminal_bases",
                "config.summary.include_zero_regional_taxa", "config.viewer.default_top_rank",
                "config.weights.database_weight"):
        assert merged.get(rid).status == "unwired", rid


def test_unwired_configuration_keys_really_are_not_read_by_the_classifier():
    import re
    sources = "".join(p.read_text(encoding="utf-8", errors="ignore")
                      for p in (REPO_ROOT / "src" / "fillet").glob("*.py"))
    for key in ("habitat_prior", "control_penalty", "allow_unresolved", "prefer_stable_ancestor",
                "min_hard_reads_report", "min_weighted_reads_report", "udg_partial_terminal_bases",
                "include_zero_regional_taxa", "default_top_rank"):
        assert not re.search(r"""["']%s["']""" % key, sources), key


def test_prefix_options_are_text_not_paths(merged):
    assert merged.get("prefix").type == "str"
    assert merged.get("prepare.db-name-prefix").type == "str"


def test_decision_text_makes_the_required_statements(merged):
    ref = merged.get("ref-mode")
    assert "22.6" in ref.effects and "99.6" in ref.effects and "simulated" in ref.effects
    assert set(ref.choice_notes) == set(ref.choices)
    assert ref.choice_notes["organelles-prokaryotes-no-plant-mito"].startswith("Not recommended")
    damage = merged.get("damage-mode")
    text = " ".join((damage.why_default, damage.when_to_change)).lower()
    assert "auto is the validated setting" in text and "did not select ancient" in text and "not been validated" in text
    assert set(damage.choice_notes) == {"auto", "ancient", "modern"}
    mode = merged.get("mode")
    assert set(mode.choice_notes) == set(mode.choices)
    assert mode.choice_notes["auto"].startswith("Recommended")
    assert "review page" in mode.when_to_change.lower()
    version = merged.get("composite-version")
    assert set(version.choice_notes) == set(version.choices)
    assert "18,671" in version.effects and "simulated" in version.effects
    margin = merged.get("config.assignment.outside_best_hit_floor_min_score_margin")
    assert "1,249" in margin.effects and "simulated" in margin.effects
