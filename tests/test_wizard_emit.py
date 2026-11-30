"""Emitter tests: state -> argv / config TOML / sheet, with golden files for six scenarios."""
from __future__ import annotations

import os
import shlex

import pytest

from fillet.cli import build_parser
from fillet.wizard import emit, profile, tomlw
from fillet.wizard.emit import (
    EmitError, Sheet, THREADS_PLACEHOLDER, build_config_toml, build_invocation, read_sheet, resolve_placeholders,
    shell_command_text, sheet_to_tsv,
)
from fillet.wizard.state import WizardState

import wizard_golden_support as gold

FOLDER = gold.ROOT + "/files"


def _state(workflow="batch", name="t", options=None, launch=None, config=None) -> WizardState:
    return gold._state(workflow, name, options or {}, launch, config)


def _batch(**extra) -> WizardState:
    options = {"metadata": "/w/m.tsv", "outdir": "/w/out", "nodes": "/w/n.dmp", "names": "/w/na.dmp"}
    options.update(extra)
    return _state("batch", "t", options)


def _inv(**extra):
    return build_invocation(_batch(**extra), folder=FOLDER)


def _flags(inv):
    return [g[0] for g in inv.groups]


# ------------------------------------------------------------------------------------ golden

@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_golden_command_profile_config(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    inv = build_invocation(state, folder=FOLDER)
    gold.check_golden(scenario, "command.txt", shell_command_text(inv) + "\n")
    profile_path = tmp_path / "p.fillet_run.toml"
    text = profile.save_profile(state, str(profile_path), now=gold.FIXED_NOW)
    gold.check_golden(scenario, "profile.toml", text)
    if inv.config_toml is not None:
        gold.check_golden(scenario, "config.toml", gold.normalise(inv.config_toml, FOLDER))
    else:
        assert not (gold.GOLDEN_DIR / scenario / "config.toml").exists() or gold.update_golden()


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_scenario_arguments_are_accepted_by_the_real_parser(scenario):
    inv = build_invocation(gold.SCENARIOS[scenario](), folder=FOLDER)
    parser = build_parser()
    if inv.steps:
        for step in inv.steps:
            parser.parse_args([step.subcommand] + resolve_placeholders(
                [t for g in step.groups for t in g], threads=8, nodes="/n/nodes.dmp"))
    else:
        parser.parse_args(resolve_placeholders(inv.cli_args, threads=8))


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_emission_is_deterministic(scenario):
    a = build_invocation(gold.SCENARIOS[scenario](), folder=FOLDER)
    b = build_invocation(gold.SCENARIOS[scenario](), folder=FOLDER)
    assert (a.argv, a.config_toml, shell_command_text(a)) == (b.argv, b.config_toml, shell_command_text(b))


# ------------------------------------------------------------------------------- flag rules

def test_only_changed_options_become_flags():
    inv = _inv()
    assert inv.argv[:3] == ["-m", "fillet.cli", "batch"]
    assert sorted(_flags(inv)) == ["--metadata", "--names", "--nodes", "--outdir", "--yes"]


def test_default_values_are_not_emitted():
    state = _batch()
    assert state.set_option("min-kraken-unique-kmers", 50) is False
    assert "--min-kraken-unique-kmers" not in _flags(build_invocation(state, folder=FOLDER))


def test_pinned_value_equal_to_default_is_emitted():
    state = _batch()
    state.launch["pin"] = ["min-kraken-unique-kmers"]
    state.set_option("min-kraken-unique-kmers", 50)
    inv = build_invocation(state, folder=FOLDER)
    assert ["--min-kraken-unique-kmers", "50"] in inv.groups


def test_bool_pairs_use_the_inverse_flag():
    inv = _inv(**{"per-sample-plausibility": False, "uniqweight": False, "shared-db": False})
    flags = _flags(inv)
    assert "--no-per-sample-plausibility" in flags and "--no-uniqweight" in flags and "--no-shared-db" in flags
    assert "--per-sample-plausibility" not in flags


def test_true_bool_uses_positive_flag():
    assert ["--stop-on-error"] in _inv(**{"stop-on-error": True}).groups


def test_float_and_int_values_are_written_plainly():
    inv = _inv(**{"min-qcov": 0.25, "min-kraken-unique-kmers": 75})
    assert ["--min-qcov", "0.25"] in inv.groups and ["--min-kraken-unique-kmers", "75"] in inv.groups


def test_flag_order_follows_the_catalogue_not_insertion_order():
    a = _batch(**{"kraken-db": "/k", "regional-taxa": "/r.tsv"})
    b = _state("batch", "t", {"regional-taxa": "/r.tsv", "kraken-db": "/k", "names": "/w/na.dmp", "nodes": "/w/n.dmp",
                              "outdir": "/w/out", "metadata": "/w/m.tsv"})
    assert build_invocation(a, folder=FOLDER).argv == build_invocation(b, folder=FOLDER).argv


def test_list_options_emit_one_flag_with_all_values():
    state = _state("classify", "c", {"input": ["/a/1.tsv", "/a/2.tsv"], "outdir": "/o", "nodes": "/n", "names": "/m"})
    assert ["--input", "/a/1.tsv", "/a/2.tsv"] in build_invocation(state, folder=FOLDER).groups


def test_append_options_repeat_the_flag():
    state = _state("classify", "c", {"input": ["/a"], "outdir": "/o", "nodes": "/n", "names": "/m",
                                     "reroute-taxid": ["1:2", "3:4"]})
    groups = build_invocation(state, folder=FOLDER).groups
    assert ["--reroute-taxid", "1:2"] in groups and ["--reroute-taxid", "3:4"] in groups


def test_option_not_applicable_to_workflow_is_left_out_with_a_warning():
    state = _state("classify", "c", {"input": ["/a"], "outdir": "/o", "nodes": "/n", "names": "/m"})
    state.options["kraken-db"] = "/k"          # bypass set_option: simulate a stale value
    inv = build_invocation(state, folder=FOLDER)
    assert "--kraken-db" not in _flags(inv) and any("kraken-db" in w for w in inv.warnings)


# ---------------------------------------------------------------------------------- threads

def test_threads_auto_emits_no_flag():
    assert "--threads" not in _flags(_inv())
    assert _inv().threads_intent == "auto"


def test_threads_percent_uses_placeholder():
    inv = _inv(threads="60%")
    assert ["--threads", THREADS_PLACEHOLDER] in inv.groups and inv.threads_intent == "60%"
    assert inv.uses_thread_placeholder


def test_threads_integer_is_explicit():
    inv = _inv(threads=48)
    assert ["--threads", "48"] in inv.groups and not inv.uses_thread_placeholder


def test_percent_resolution_has_a_floor_of_four():
    assert emit.resolve_thread_percent(60, 10) == 6
    assert emit.resolve_thread_percent(10, 8) == 4
    assert emit.resolve_thread_percent(100, 2) == 4


def test_resolve_placeholders_replaces_only_placeholders():
    assert resolve_placeholders(["--threads", THREADS_PLACEHOLDER, "x"], threads=12) == ["--threads", "12", "x"]
    with pytest.raises(EmitError):
        resolve_placeholders([THREADS_PLACEHOLDER])


# -------------------------------------------------------------------------------------- yes

def test_detached_methods_force_yes():
    for method in ("screen", "nohup", "none"):
        state = _batch()
        state.launch["method"] = method
        assert ["--yes"] in build_invocation(state, folder=FOLDER).groups


def test_foreground_and_terminal_do_not_force_yes():
    for method in ("foreground", "terminal"):
        state = _batch()
        state.launch["method"] = method
        assert ["--yes"] not in build_invocation(state, folder=FOLDER).groups


def test_force_yes_argument_overrides():
    state = _batch()
    assert ["--yes"] not in build_invocation(state, folder=FOLDER, force_yes=False).groups
    state.launch["method"] = "foreground"
    assert ["--yes"] in build_invocation(state, folder=FOLDER, force_yes=True).groups


def test_yes_is_not_added_to_classify_which_has_no_such_flag():
    state = _state("classify", "c", {"input": ["/a"], "outdir": "/o", "nodes": "/n", "names": "/m"})
    assert "--yes" not in _flags(build_invocation(state, folder=FOLDER))


# ------------------------------------------------------------------------------ paths, tokens

def test_tokens_are_expanded_and_paths_made_absolute(tmp_path):
    state = _batch(**{"log-file": "{outdir}/{name}.log", "regional-taxa": "rel/regional.tsv"})
    inv = build_invocation(state, folder=str(tmp_path))
    assert ["--log-file", "/w/out/t.log"] in inv.groups
    assert ["--regional-taxa", os.path.join(str(tmp_path), "rel/regional.tsv")] in inv.groups


def test_relative_paths_resolve_against_the_profile_folder(tmp_path):
    state = _batch(**{"regional-taxa": "rel/regional.tsv"})
    state.profile_path = str(tmp_path / "x" / "t.fillet_run.toml")
    inv = build_invocation(state, folder=str(tmp_path))
    assert ["--regional-taxa", str(tmp_path / "x" / "rel" / "regional.tsv")] in inv.groups


def test_name_fragments_are_not_turned_into_paths():
    state = _state("classify", "c", {"input": ["/a"], "outdir": "/o", "nodes": "/n", "names": "/m", "prefix": "sample1"})
    assert ["--prefix", "sample1"] in build_invocation(state, folder=FOLDER).groups


def test_string_typed_path_options_are_absolute(tmp_path):
    state = _state("metagenome", "m", {"sample-id": "s", "fastq-r1": "r1.fq.gz", "outdir": "/o", "nodes": "/n", "names": "/m"})
    inv = build_invocation(state, folder=str(tmp_path))
    assert ["--fastq-r1", os.path.join(str(tmp_path), "r1.fq.gz")] in inv.groups


# ------------------------------------------------------------------------------ shell text

def test_shell_text_round_trips_through_shlex_for_awkward_values():
    state = _batch(**{"kraken-db": "/a b/$HOME/it's", "regional-taxa": "/r;rm -rf x.tsv"})
    inv = build_invocation(state, folder=FOLDER)
    tokens = shlex.split(shell_command_text(inv).replace("\\\n", " "))
    assert tokens[0] == inv.python and tokens[1:] == inv.argv


def test_shell_text_is_one_flag_per_line_with_continuations():
    lines = shell_command_text(_inv(threads=4)).splitlines()
    assert lines[0].endswith(" \\") and not lines[-1].endswith("\\")
    assert all(line.startswith("  --") or line.startswith("  -m") for line in lines[1:])


def test_thread_placeholder_stays_expandable_in_shell_text():
    text = shell_command_text(_inv(threads="50%"))
    assert '--threads "${FILLET_THREADS}"' in text


def test_env_is_prefixed():
    state = _batch()
    state.launch["env"] = {"PYTHONPATH": "/pinned/src"}
    inv = build_invocation(state, folder=FOLDER)
    assert inv.env == {"PYTHONPATH": "/pinned/src"}
    assert shell_command_text(inv).splitlines()[:2] == ["env \\", "  PYTHONPATH=/pinned/src \\"]


# ------------------------------------------------------------------------------- config TOML

def test_no_config_when_nothing_toml_only_changed():
    inv = _inv()
    assert inv.config_toml is None and inv.config_path is None and "--config" not in _flags(inv)


def test_config_toml_holds_only_toml_only_keys_and_is_loadable():
    state = _batch()
    state.set_config("weights", "habitat_prior", 0.2)
    state.set_config("damage.recovery", "enabled", True) if state.catalogue.by_config("damage.recovery", "enabled") else None
    inv = build_invocation(state, folder=FOLDER)
    assert inv.config_path == FOLDER + "/t.config.toml"
    assert ["--config", inv.config_path] in inv.groups
    data = tomlw_load(inv.config_toml)
    assert data["weights"]["habitat_prior"] == 0.2
    assert "# Fillet version:" in inv.config_toml and "sha256" in inv.config_toml
    assert "default 0.15" in inv.config_toml


def tomlw_load(text):
    from fillet.wizard import _toml
    return _toml.loads(text)


def test_quick_lca_keys_never_reach_the_config_toml():
    state = _batch()
    state.set_option("min-qcov", 0.1)
    inv = build_invocation(state, folder=FOLDER)
    assert inv.config_toml is None and ["--min-qcov", "0.1"] in inv.groups
    state.config_overrides["summary"] = {"min_direct_reads_for_output": 7}
    with pytest.raises(EmitError):
        build_config_toml(state)


def test_a_user_chosen_config_flag_is_replaced_with_a_warning():
    state = _batch(config="/mine.toml")
    state.set_config("weights", "habitat_prior", 0.2)
    inv = build_invocation(state, folder=FOLDER)
    assert [g for g in inv.groups if g[0] == "--config"] == [["--config", FOLDER + "/t.config.toml"]]
    assert inv.warnings


def test_code_only_config_key_is_written():
    state = _batch()
    state.set_config("assignment", "entropy_pool_by_species", False)
    inv = build_invocation(state, folder=FOLDER)
    assert tomlw_load(inv.config_toml)["assignment"]["entropy_pool_by_species"] is False


# ----------------------------------------------------------------------------------- sheet

def _write(path, text):
    path.write_text(text, encoding="utf-8")
    return str(path)


def test_untouched_sheet_is_referenced_by_original_path(tmp_path):
    sheet = read_sheet(_write(tmp_path / "m.tsv", "library_id\tfastq_r1\nA\ta.fq\n"))
    inv = build_invocation(_batch(), folder=str(tmp_path), sheet=sheet)
    assert inv.sheet_tsv is None and ["--metadata", "/w/m.tsv"] in inv.groups


def test_edited_sheet_is_written_beside_with_columns_preserved(tmp_path):
    sheet = read_sheet(_write(tmp_path / "m.tsv", "library_id\tage_years_bp\tmy_extra\tsite_country\nA\t100\tx\tCanada\nB\t200\ty\tPeru\n"))
    sheet.rows[0][1] = "150"
    sheet.edited = True
    inv = build_invocation(_batch(), folder=str(tmp_path), sheet=sheet)
    assert inv.sheet_path == str(tmp_path / "t.batch_metadata.tsv")
    assert ["--metadata", inv.sheet_path] in inv.groups
    assert inv.sheet_tsv.splitlines()[0] == "library_id\tage_years_bp\tmy_extra\tsite_country"
    assert inv.sheet_tsv.splitlines()[1] == "A\t150\tx\tCanada"


def test_sheet_round_trip_is_identical(tmp_path):
    text = "library_id\tage_years_bp\tmy_extra\nA\t100\tx\nB\t\ty\n"
    sheet = read_sheet(_write(tmp_path / "m.tsv", text))
    assert sheet_to_tsv(sheet) == text


def test_csv_sheet_is_read_and_written_as_tsv(tmp_path):
    sheet = read_sheet(_write(tmp_path / "m.csv", "library_id,fastq_r1\nA,a.fq\n"))
    assert sheet_to_tsv(sheet) == "library_id\tfastq_r1\nA\ta.fq\n"


def test_sheet_is_ignored_for_other_workflows(tmp_path):
    sheet = Sheet(columns=["a"], rows=[["1"]], edited=True)
    state = _state("metagenome", "m", {"sample-id": "s", "fastq-r1": "/r", "outdir": "/o", "nodes": "/n", "names": "/m"})
    assert build_invocation(state, folder=str(tmp_path), sheet=sheet).sheet_tsv is None


# ---------------------------------------------------------------------------------- prepare

def test_prepare_steps_in_order():
    inv = build_invocation(gold.prepare_databases(), folder=FOLDER)
    assert [s.key for s in inv.steps] == ["taxonomy", "nt", "index", "kraken"]
    assert inv.argv == [] and inv.workflow == "prepare-databases"
    kraken = inv.steps[-1].argv
    assert "--auto-name-db-dir" in kraken and "--build-tier" in kraken and THREADS_PLACEHOLDER in kraken


def test_prepare_chain_runs_download_without_its_own_extra_steps():
    nt = [s for s in build_invocation(gold.prepare_databases(), folder=FOLDER).steps if s.key == "nt"][0]
    assert {"--skip-taxonomy", "--skip-index", "--skip-healthcheck"} <= set(nt.argv)


def test_prepare_needs_at_least_one_step():
    with pytest.raises(EmitError):
        build_invocation(_state("prepare-databases", "p", {}), folder=FOLDER)


def test_kraken_step_needs_taxonomy_or_nodes():
    state = _state("prepare-databases", "p", {"prepare.db-dir": "/k", "prepare.blast-db-dir": "/nt",
                                              "prepare.accession-index": "/nt/idx.tsv.gz"})
    with pytest.raises(EmitError):
        build_invocation(state, folder=FOLDER)


def test_unknown_workflow_is_refused():
    state = _batch()
    state.workflow = "nonsense"
    with pytest.raises(EmitError):
        build_invocation(state, folder=FOLDER)


def test_safe_name_cleans_awkward_names():
    assert emit.safe_name("My run / 1") == "My_run_1"
    assert emit.safe_name("") == "fillet_run"


# ------------------------------------------------------------------------------------------ site

def _site(name="yukon", site=None, **options) -> WizardState:
    state = _state("prepare-site", name, options)
    state.site.update({"name": name, "mode": "point", "lat": 64.06, "lon": -139.43, "precision": "site",
                       "age_years": 14000.0, "taxa": ["animals", "plants"]})
    state.site.update(site or {})
    return state


def test_site_invocation_is_one_plausibility_step_golden():
    inv = build_invocation(_site(), folder=FOLDER)
    assert inv.workflow == "prepare-site" and inv.argv == [] and [s.key for s in inv.steps] == ["site"]
    step = inv.steps[0]
    assert step.subcommand == "plausibility" and step.target == FOLDER
    assert step.argv == ["-m", "fillet.cli", "plausibility", "--point=64.06,-139.43", "--precision", "site",
                         "--age-years", "14000", "--taxa", "animals", "plants",
                         "--out", FOLDER + "/yukon.regional_taxa.tsv"]
    assert step.extra == {"table": FOLDER + "/yukon.regional_taxa.tsv", "name": "yukon", "id": "site_yukon",
                          "note": "64.06,-139.43 r=60km age=14000"}


def test_site_shell_text_prints_the_plausibility_line():
    text = shell_command_text(build_invocation(_site(), folder=FOLDER), python="/py")
    assert "# Build the site plausibility table" in text
    assert "-m fillet.cli plausibility" in text and "--point=64.06,-139.43" in text
    assert shlex.split(text.replace("\\\n", " ").split("\n", 1)[1])[:4] == ["/py", "-m", "fillet.cli", "plausibility"]


def test_site_box_with_evidence_and_taxonomy_options(tmp_path):
    state = _site(site={"mode": "bbox", "bbox": [-130.0, 48.0, -120.0, 55.0], "use_gbif": False}, **{
        "site.nodes": "tax/nodes.dmp", "site.names": "tax/names.dmp", "site.pollen-max-tier": "native",
        "site.implausible-weight": 0.4, "site.no-captive-prone": False})
    inv = build_invocation(state, folder=FOLDER, base_dir=str(tmp_path))
    argv = inv.steps[0].argv
    assert argv[3] == "--bbox=-130,48,-120,55" and "--no-gbif" in argv
    assert argv[argv.index("--nodes") + 1] == str(tmp_path / "tax" / "nodes.dmp")
    assert argv[argv.index("--pollen-max-tier") + 1] == "native"
    assert argv[argv.index("--implausible-weight") + 1] == "0.4" and "--no-captive-prone" in argv


def test_site_taxonomy_falls_back_to_the_databases_choice():
    state = _site(nodes="/t/nodes.dmp", names="/t/names.dmp")
    argv = build_invocation(state, folder=FOLDER).steps[0].argv
    assert argv[argv.index("--nodes") + 1] == "/t/nodes.dmp" and argv[argv.index("--names") + 1] == "/t/names.dmp"


def test_site_radius_precision_gbif_and_palaeo_switches():
    argv = build_invocation(_site(site={"radius_km": 25.0, "use_palaeo": False}, **{"site.gbif": False}),
                            folder=FOLDER).steps[0].argv
    assert "--radius-km" in argv and "--precision" not in argv and "--no-palaeo" in argv and "--no-gbif" in argv


def test_site_default_valued_options_are_not_emitted():
    argv = build_invocation(_site(**{"site.pollen-max-tier": "nearby"}), folder=FOLDER).steps[0].argv
    assert "--pollen-max-tier" not in argv


def test_site_without_coordinates_is_refused():
    state = _site(site={"lat": None})
    state.site.pop("lat")
    with pytest.raises(EmitError):
        build_invocation(state, folder=FOLDER)


def test_site_command_is_accepted_by_the_real_parser():
    from fillet import cli
    argv = build_invocation(_site(**{"site.gbif-palaeo-conflict": "support"}), folder=FOLDER).steps[0].argv[2:]
    ns = build_parser().parse_args(cli._normalize_negative_valued_args(argv))
    assert ns.gbif_palaeo_conflict == "support" and ns.output.endswith("yukon.regional_taxa.tsv")


def test_site_name_falls_back_to_the_profile_name():
    state = _site(name="Dawson City")
    state.site["name"] = ""
    step = build_invocation(state, folder=FOLDER).steps[0]
    assert step.extra["table"].endswith("/Dawson_City.regional_taxa.tsv")
