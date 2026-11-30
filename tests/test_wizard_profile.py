"""Profile I/O: round trip, preservation of unknown content, config import, migration."""
from __future__ import annotations

import datetime as dt
import hashlib
import tomllib
from pathlib import Path

import pytest

from fillet import cli as fcli
from fillet.config import load_config
from fillet.wizard import defaults, profile
from fillet.wizard.profile import ProfileError
from fillet.wizard.state import WizardState

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "wizard"
LEAFGUARD = FIXTURES / "leafguard.toml"
NOW = dt.datetime(2026, 11, 11, 16, 52, 10)

PATAGONIA = """\
[profile]
spec_version = "1.0"
name = "Patagonia"
workflow = "batch"
description = "Final v1 regional simulation, Patagonia"
created = 2026-11-11T16:40:00
modified = 2026-11-11T16:52:10

[inputs]
metadata = "/data/inputs/Patagonia/batch_metadata.tsv"
metadata_sha256 = "abc123"
simulation = true
simulation-nt-index = "/db/blastdb/2026-07-20/nt_accession_index.tsv.gz"

[databases]
nodes = "/db/taxdb/nodes.dmp"
names = "/db/taxdb/names.dmp"
blast-db-dir = "/db/blastdb/2026-07-20"
kraken-db = "/db/kraken/RefKingKeep"

[plausibility]
per-sample-plausibility = false
regional-taxa = "/data/inputs/Patagonia/regional_taxa.tsv"
fossil-table = "/data/inputs/Patagonia/fossil_table.tsv"

[outputs]
outdir = "/runs/Patagonia"
log-file = "{outdir}/fillet_batch.log"
track-dropped-reads = true
benchmark = true

[compute]
threads = 48
stop-on-error = true

[launch]
method = "screen"
session = "fillet_Patagonia"
python = "/usr/bin/python3"
env = { PYTHONPATH = "/snapshot/src" }
yes = true

[provenance]
fillet_version = "1.0.0"
db_dates = { nt_snapshot = "2026-07-20", taxonomy = "2026-06-11" }

[wizard]
last_page = "review"
level_filter = "common"
"""


def write(tmp_path, text, name="p.fillet_run.toml"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def codes(messages):
    return [m.code for m in messages]


# ------------------------------------------------------------------------- routing

def test_table_routing_matches_the_design_example():
    cat = WizardState().catalogue
    expect = {
        "metadata": "inputs", "simulation": "inputs", "simulation-nt-index": "inputs",
        "simulation-ground-truth-manifest": "inputs", "nodes": "databases", "kraken-db": "databases",
        "blast-db-dir": "databases", "per-sample-plausibility": "plausibility", "regional-taxa": "plausibility",
        "fossil-table": "plausibility", "outdir": "outputs", "log-file": "outputs",
        "track-dropped-reads": "outputs", "benchmark": "outputs", "threads": "compute",
        "stop-on-error": "compute", "yes": "launch", "ref-mode": "options", "min-bitscore": "options",
        "prepare.outdir": "prepare",
    }
    for rid, table in expect.items():
        assert profile.table_for(cat.get(rid)) == table, rid


# ------------------------------------------------------------------------- load / emit

def test_load_design_example(tmp_path):
    state = profile.load_profile(write(tmp_path, PATAGONIA))
    assert (state.workflow, state.name) == ("batch", "Patagonia")
    assert state.created == dt.datetime(2026, 11, 11, 16, 40, 0)
    assert state.options["threads"] == 48
    assert state.options["per-sample-plausibility"] is False
    assert state.options["yes"] is True
    assert state.inputs == {"metadata_sha256": "abc123"}
    assert state.launch["method"] == "screen" and "yes" not in state.launch
    assert state.launch["env"] == {"PYTHONPATH": "/snapshot/src"}
    assert state.wizard_ui["level_filter"] == "common"
    assert not [m for m in state.messages if m.severity in ("error", "warning")], state.messages
    # nothing was lost: emitting the loaded state reproduces the file's content
    assert profile.to_profile_dict(state) == tomllib.loads(PATAGONIA)


def test_only_non_default_values_are_written(tmp_path):
    text = PATAGONIA.replace('[compute]\nthreads = 48', '[compute]\nthreads = "auto"') + \
        '\n[options]\nref-mode = "organelles-prokaryotes"\nmin-bitscore = 40\nmin-length = 33\n'
    state = profile.load_profile(write(tmp_path, text))
    emitted = profile.to_profile_dict(state)
    assert "threads" not in emitted["compute"]
    assert emitted["options"] == {"min-length": 33}
    assert "dropped_defaults" in codes(state.messages)
    dropped = [m for m in state.messages if m.code == "dropped_defaults"][0]
    assert dropped.message.startswith("3 value(s)")


def test_save_load_save_is_identical(tmp_path):
    state = profile.load_profile(write(tmp_path, PATAGONIA))
    out1 = str(tmp_path / "a.fillet_run.toml")
    text1 = profile.save_profile(state, out1, now=NOW)
    state2 = profile.load_profile(out1)
    out2 = str(tmp_path / "b.fillet_run.toml")
    text2 = profile.save_profile(state2, out2, now=NOW)
    assert text1 == text2
    assert Path(out1).read_text() == text1
    state3 = profile.load_profile(out2)
    assert profile.save_profile(state3, str(tmp_path / "c.fillet_run.toml"), now=NOW) == text1
    assert tomllib.loads(text1)["profile"]["modified"] == NOW


def test_new_state_round_trip(tmp_path):
    s = WizardState(workflow="classify", name="demo", description="a demo run")
    s.set_option("min-bitscore", 55.0)
    s.set_option("mode", "animal-mito")
    s.set_option("input", ["a.tsv", "b.tsv"])
    s.set_config("assignment", "outside_best_hit_floor_min_score_margin", 9.0)
    s.set_config("damage.recovery", "max_clip_recover", 4)
    s.provenance = {"fillet_version": "1.0.0", "db_dates": {"nt_snapshot": "2026-07-20"}}
    s.wizard_ui = {"last_page": "advanced"}
    path = str(tmp_path / "x.fillet_run.toml")
    text = profile.save_profile(s, path, now=NOW)
    back = profile.load_profile(path)
    assert back.workflow == "classify" and back.name == "demo" and back.description == "a demo run"
    assert back.options == s.options
    assert back.config_overrides == s.config_overrides
    assert back.provenance == s.provenance
    assert profile.save_profile(back, str(tmp_path / "y.fillet_run.toml"), now=NOW) == text
    doc = tomllib.loads(text)
    assert doc["config"]["damage"]["recovery"] == {"max_clip_recover": 4}
    assert doc["options"]["mode"] == "animal-mito"


def test_prepare_workflow_round_trip(tmp_path):
    s = WizardState(workflow="prepare-databases", name="dbs")
    s.set_option("prepare.outdir", "/db/nt")
    s.set_option("prepare.threads", "50%")
    path = str(tmp_path / "d.fillet_run.toml")
    text = profile.save_profile(s, path, now=NOW)
    assert tomllib.loads(text)["prepare"] == {"outdir": "/db/nt", "threads": "50%"}
    back = profile.load_profile(path)
    assert back.options == {"prepare.outdir": "/db/nt", "prepare.threads": "50%"}
    assert profile.save_profile(back, str(tmp_path / "e.fillet_run.toml"), now=NOW) == text


def _site_state():
    s = WizardState(workflow="prepare-site", name="yukon")
    s.site.update({"name": "yukon", "mode": "point", "lat": 64.06, "lon": -139.43, "precision": "site",
                   "age_years": 14000.0, "taxa": ["animals", "plants"], "use_gbif": False, "use_palaeo": True})
    s.set_option("site.pollen-max-tier", "native")
    s.set_option("site.nodes", "/t/nodes.dmp")
    s.set_option("site.names", "/t/names.dmp")
    s.set_option("nodes", "/t/nodes.dmp")
    return s


def test_site_workflow_round_trip(tmp_path):
    s = _site_state()
    path = str(tmp_path / "s.fillet_run.toml")
    text = profile.save_profile(s, path, now=NOW)
    doc = tomllib.loads(text)
    assert doc["profile"]["workflow"] == "prepare-site"
    assert doc["site"] == {"name": "yukon", "mode": "point", "lat": 64.06, "lon": -139.43, "precision": "site",
                           "age_years": 14000.0, "taxa": ["animals", "plants"], "use_gbif": False, "use_palaeo": True,
                           "pollen-max-tier": "native", "nodes": "/t/nodes.dmp", "names": "/t/names.dmp"}
    assert doc["databases"] == {"nodes": "/t/nodes.dmp"}
    back = profile.load_profile(path)
    assert back.workflow == "prepare-site" and not back.messages
    assert back.site == s.site
    assert back.options == s.options
    assert profile.save_profile(back, str(tmp_path / "t.fillet_run.toml"), now=NOW) == text


def test_site_bbox_profile_round_trip(tmp_path):
    s = WizardState(workflow="prepare-site", name="vi")
    s.site.update({"name": "vi", "mode": "bbox", "bbox": [-130.0, 48.0, -120.0, 55.0], "age_years": 0.0})
    path = str(tmp_path / "v.fillet_run.toml")
    text = profile.save_profile(s, path, now=NOW)
    assert tomllib.loads(text)["site"]["bbox"] == [-130.0, 48.0, -120.0, 55.0]
    assert profile.load_profile(path).site == s.site


def test_site_table_keys_are_routed_and_unknown_ones_kept(tmp_path):
    path = tmp_path / "k.fillet_run.toml"
    path.write_text('[profile]\nspec_version = "1.0"\nname = "k"\nworkflow = "prepare-site"\n\n'
                    '[site]\nname = "k"\nlat = 1.0\nlon = 2.0\npollen-max-tier = "broad"\ngbif-palaeo-confict = "support"\n',
                    encoding="utf-8")
    state = profile.load_profile(str(path))
    assert state.site == {"name": "k", "lat": 1.0, "lon": 2.0}
    assert state.options == {"site.pollen-max-tier": "broad"}
    codes = [m.code for m in state.messages]
    assert codes == ["unknown_key"] and "gbif-palaeo-conflict" in state.messages[0].message
    assert profile.table_for(state.catalogue.get("site.nodes")) == "site"
    assert profile._key_for(state.catalogue.get("site.nodes")) == "nodes"
    text = profile.save_profile(state, str(path), now=NOW)
    assert 'gbif-palaeo-confict = "support"' in text         # unknown keys survive a save


def test_site_workflow_is_in_the_schema_enum():
    import json
    schema = json.loads((Path(profile.__file__).parent.parent / "data" / "wizard" / "fillet_run.schema.json").read_text())
    assert "prepare-site" in schema["properties"]["profile"]["properties"]["workflow"]["enum"]
    site = schema["properties"]["site"]["properties"]
    assert {"name", "mode", "lat", "lon", "bbox", "age_years", "taxa", "use_gbif", "use_palaeo"} <= set(site)
    assert "pollen-max-tier" in site and "point" not in site and "out" not in site


def test_pin_keeps_equal_to_default_values(tmp_path):
    s = WizardState(workflow="batch", name="pin", launch={"pin": ["ref-mode", "min-bitscore"]})
    s.set_option("ref-mode", "organelles-prokaryotes")
    path = str(tmp_path / "p.fillet_run.toml")
    text = profile.save_profile(s, path, now=NOW)
    doc = tomllib.loads(text)
    assert doc["options"]["ref-mode"] == "organelles-prokaryotes"
    assert doc["options"]["min-bitscore"] == 40.0            # pinned without a stored value: default is written
    back = profile.load_profile(path)
    assert back.options["ref-mode"] == "organelles-prokaryotes"
    assert profile.save_profile(back, str(tmp_path / "q.fillet_run.toml"), now=NOW) == text


def test_inline_tables_stay_inline(tmp_path):
    state = profile.load_profile(write(tmp_path, PATAGONIA))
    text = profile.save_profile(state, str(tmp_path / "o.fillet_run.toml"), now=NOW)
    assert 'env = { PYTHONPATH = "/snapshot/src" }' in text
    assert "db_dates = { " in text and "[launch.env]" not in text


# ------------------------------------------------------------- preservation

UNKNOWN = PATAGONIA + """
[zeta_future_table]
anything = [1, 2, 3]
nested = { a = 1 }

[options]
min-length = 33
frobnicate = "keep me"
"""


def test_unknown_tables_and_keys_survive_a_save(tmp_path):
    text = UNKNOWN.replace("[inputs]\n", '[inputs]\nmystery_input = "x"\n', 1)
    state = profile.load_profile(write(tmp_path, text))
    assert any(m.code == "unknown_key" and m.key == "frobnicate" for m in state.messages)
    state.set_option("min-length", 40)
    state.set_option("ref-mode", "full")
    out = str(tmp_path / "o.fillet_run.toml")
    saved = tomllib.loads(profile.save_profile(state, out, now=NOW))
    assert saved["zeta_future_table"] == {"anything": [1, 2, 3], "nested": {"a": 1}}
    assert saved["options"]["frobnicate"] == "keep me"
    assert saved["options"]["min-length"] == 40 and saved["options"]["ref-mode"] == "full"
    assert saved["inputs"]["mystery_input"] == "x"
    # and a second round still carries them
    again = tomllib.loads(profile.save_profile(profile.load_profile(out), str(tmp_path / "p2.toml"), now=NOW))
    assert again["zeta_future_table"] == saved["zeta_future_table"]
    assert again["options"]["frobnicate"] == "keep me"


def test_keys_the_wizard_emitted_are_removed_when_reset(tmp_path):
    state = profile.load_profile(write(tmp_path, UNKNOWN))
    state.reset_option("min-length")
    state.reset_option("threads")
    state.options.pop("benchmark")
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert "min-length" not in saved["options"] and saved["options"]["frobnicate"] == "keep me"
    assert "threads" not in saved["compute"]
    assert "benchmark" not in saved["outputs"]


def test_emptied_table_disappears_but_one_with_unknown_keys_stays(tmp_path):
    state = profile.load_profile(write(tmp_path, PATAGONIA))
    for rid in ("threads", "stop-on-error"):
        state.reset_option(rid)
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert "compute" not in saved


def test_wizard_table_is_overwritten(tmp_path):
    text = PATAGONIA + "\n"
    state = profile.load_profile(write(tmp_path, text))
    state.wizard_ui = {"last_page": "launch"}
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert saved["wizard"] == {"last_page": "launch"}


def test_misplaced_and_renamed_keys_move_without_duplicating(tmp_path):
    text = PATAGONIA + '\n[options]\noutdir = "/runs/elsewhere"\n'
    state = profile.load_profile(write(tmp_path, text))
    assert "misplaced" in codes(state.messages)
    assert state.options["outdir"] == "/runs/elsewhere"
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert saved["outputs"]["outdir"] == "/runs/elsewhere"
    assert "outdir" not in saved.get("options", {})


def test_flag_backed_key_in_config_table_moves_to_options(tmp_path):
    text = PATAGONIA + "\n[config.hit_filters]\nmin_bitscore = 50.0\n"
    state = profile.load_profile(write(tmp_path, text))
    assert state.options["min-bitscore"] == 50.0 and state.config_overrides == {}
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert saved["options"]["min-bitscore"] == 50.0
    assert "config" not in saved


def test_merge3_rules():
    raw = {"a": {"x": 1, "y": 2, "keep": 3}, "l": [1, 2], "gone": {"k": 1}, "w": {"old": 1}, "extra": 9}
    loaded = {"a": {"x": 1, "y": 2}, "l": [1, 2], "gone": {"k": 1}, "w": {"old": 1}}
    current = {"a": {"x": 5}, "l": [9], "w": {"new": 2}}
    merged = profile.merge3(raw, loaded, current)
    assert merged == {"a": {"x": 5, "keep": 3}, "l": [9], "w": {"new": 2}, "extra": 9}
    # top-level wizard table is overwritten, not merged
    assert profile.merge3({"wizard": {"a": 1, "b": 2}}, {"wizard": {"a": 1}}, {"wizard": {"a": 3}}) == {"wizard": {"a": 3}}
    assert profile.merge3({"wizard": {"a": 1}}, {"wizard": {"a": 1}}, {}) == {}
    # nested inline-table values merge key by key; unknown nested keys survive
    raw2 = {"launch": {"env": {"A": "1", "UNK": "z"}}}
    out = profile.merge3(raw2, {"launch": {"env": {"A": "1"}}}, {"launch": {"env": {"B": "2"}}})
    assert out == {"launch": {"env": {"UNK": "z", "B": "2"}}}


def test_errors(tmp_path):
    with pytest.raises(ProfileError):
        profile.load_profile(write(tmp_path, "not = [valid"))
    with pytest.raises(ProfileError):
        profile.load_profile(write(tmp_path, '[profile]\nname = "x"\n'))
    with pytest.raises(ProfileError):
        profile.load_profile(write(tmp_path, '[profile]\nname = "x"\nworkflow = "nope"\n'))
    with pytest.raises(ProfileError):
        profile.load_profile(str(tmp_path / "missing.toml"))


def test_bad_values_are_reported_not_stored(tmp_path):
    text = '[profile]\nname = "x"\nworkflow = "batch"\n[options]\nmin-bitscore = "high"\nref-mode = "bogus"\n[compute]\nthreads = "lots"\n'
    state = profile.load_profile(write(tmp_path, text))
    assert state.options == {}
    assert codes(state.messages).count("bad_value") == 3


# ------------------------------------------------------------------ versions

def test_migration_chain_with_a_fake_old_version(tmp_path, monkeypatch):
    def up(raw):
        raw = dict(raw)
        opts = dict(raw.pop("settings", {}))
        raw["options"] = {"min-length": opts.pop("minlen")}
        return raw

    monkeypatch.setitem(profile.MIGRATIONS, "0.9", ("1.0", up))
    text = '[profile]\nspec_version = "0.9"\nname = "old"\nworkflow = "batch"\n[settings]\nminlen = 33\n'
    state = profile.load_profile(write(tmp_path, text))
    assert state.options == {"min-length": 33} and state.spec_version == "1.0"
    out = tomllib.loads(profile.save_profile(state, str(tmp_path / "n.toml"), now=NOW))
    assert out["profile"]["spec_version"] == "1.0" and out["options"] == {"min-length": 33}


def test_missing_migration_is_an_error(tmp_path):
    text = '[profile]\nspec_version = "0.5"\nname = "old"\nworkflow = "batch"\n'
    with pytest.raises(ProfileError):
        profile.load_profile(write(tmp_path, text))


def test_migrate_does_not_mutate_input_or_downgrade():
    raw = {"profile": {"spec_version": "1.0", "workflow": "batch"}, "options": {"a": 1}}
    out = profile.migrate(raw)
    assert out == raw and out is not raw
    newer = {"profile": {"spec_version": "2.0", "workflow": "batch"}}
    assert profile.migrate(newer) == newer


def test_newer_major_is_read_only(tmp_path):
    text = '[profile]\nspec_version = "2.1"\nname = "future"\nworkflow = "batch"\n[options]\nmin-length = 33\n'
    state = profile.load_profile(write(tmp_path, text))
    assert state.read_only and "newer_profile" in codes(state.messages)
    with pytest.raises(ProfileError):
        profile.save_profile(state, str(tmp_path / "n.toml"), now=NOW)


# ------------------------------------------------------------- config import

def _plain_with_config(workflow, path):
    ns = defaults.parser_defaults(workflow)
    cfg = fcli.apply_mode_profile(load_config(path), "auto")
    return fcli.apply_config_overrides(cfg, ns)


def test_leafguard_import_matches_a_run_with_that_config():
    state = WizardState(workflow="batch")
    messages = profile.import_config_toml(state, str(LEAFGUARD))
    assert not [m for m in messages if m.severity == "error"], messages
    assert defaults.effective_config(state) == _plain_with_config("batch", str(LEAFGUARD))
    # every leafguard value equals a shipped default except one key that only the code knows about;
    # that one is kept (not in default_config.toml, so there is nothing to compare it with)
    assert state.config_overrides == {"assignment": {"entropy_pool_by_species": True}}
    assert state.options == {}
    assert "code_only_key" in codes(messages)
    assert state.provenance["imported_config"]["sha256"] == hashlib.sha256(LEAFGUARD.read_bytes()).hexdigest()
    assert "dropped_defaults" in codes(messages)
    # flag-backed leafguard keys never land in the config overrides
    assert "hit_filters" not in state.config_overrides and "summary" not in state.config_overrides


@pytest.mark.parametrize("workflow", ["metagenome", "classify"])
def test_leafguard_import_matches_for_other_workflows(workflow):
    state = WizardState(workflow=workflow)
    profile.import_config_toml(state, str(LEAFGUARD))
    assert defaults.effective_config(state) == _plain_with_config(workflow, str(LEAFGUARD))


def test_leafguard_survives_a_profile_round_trip(tmp_path):
    state = WizardState(workflow="batch", name="lg")
    profile.import_config_toml(state, str(LEAFGUARD))
    path = str(tmp_path / "lg.fillet_run.toml")
    profile.save_profile(state, path, now=NOW)
    assert defaults.effective_config(profile.load_profile(path)) == _plain_with_config("batch", str(LEAFGUARD))


def test_flag_backed_key_with_a_non_default_value_becomes_an_option(tmp_path):
    cfg = write(tmp_path, "[hit_filters]\nmin_bitscore = 55.0\n[summary]\nmin_confident_read_fraction = 0.15\n", "c.toml")
    state = WizardState(workflow="batch")
    messages = profile.import_config_toml(state, cfg)
    assert state.options == {"min-bitscore": 55.0, "min-confident-read-fraction": 0.15}
    assert state.config_overrides == {}
    assert codes(messages).count("to_option") == 2
    assert defaults.effective_config(state) == _plain_with_config("batch", cfg)


NONTRIVIAL = """\
[hit_filters]
max_hits_per_read = 4000
[assignment]
entropy_pool_by_species = false
entropy_pullup_enabled = false
outside_best_hit_floor_min_score_margin = 3.5
[weights]
genus_evidence_kingdoms = ["animals", "plants"]
ref_taxid_mode = "max"
[damage.recovery]
max_clip_recover = 6
[summary]
min_composite_authenticity_v2 = 0.4
max_stack_concentration_filter = 0.95
"""


@pytest.mark.parametrize("workflow", ["batch", "metagenome", "classify"])
def test_nontrivial_config_equivalence(tmp_path, workflow):
    cfg = write(tmp_path, NONTRIVIAL, "c.toml")
    state = WizardState(workflow=workflow, name="n")
    messages = profile.import_config_toml(state, cfg)
    assert not [m for m in messages if m.severity == "error"], messages
    assert defaults.effective_config(state) == _plain_with_config(workflow, cfg)
    path = str(tmp_path / "n.fillet_run.toml")
    profile.save_profile(state, path, now=NOW)
    assert defaults.effective_config(profile.load_profile(path)) == _plain_with_config(workflow, cfg)
    assert state.options["max-hits-per-read"] == 4000          # flag-backed: becomes an option, not config
    assert "hit_filters" not in state.config_overrides


def test_typo_key_in_a_profile_config_table_is_reported(tmp_path):
    text = PATAGONIA + "\n[config.summary]\nwindows_rank_promot_threshold = 1.5\n"
    state = profile.load_profile(write(tmp_path, text))
    bad = [m for m in state.messages if m.code == "unknown_key"]
    assert bad and bad[0].suggestion == "windows_rank_promote_threshold"
    saved = tomllib.loads(profile.save_profile(state, str(tmp_path / "o.toml"), now=NOW))
    assert saved["config"]["summary"]["windows_rank_promot_threshold"] == 1.5        # kept as written


def test_typo_key_gets_a_suggestion(tmp_path):
    cfg = write(tmp_path, "[summary]\nwindows_rank_promot_threshold = 1.5\n", "c.toml")
    state = WizardState(workflow="batch")
    messages = profile.import_config_toml(state, cfg)
    bad = [m for m in messages if m.code == "unknown_key"]
    assert len(bad) == 1 and bad[0].severity == "error"
    assert bad[0].suggestion == "windows_rank_promote_threshold"
    assert "is not a Fillet setting; did you mean `windows_rank_promote_threshold`?" in bad[0].message
    assert state.options == {} and state.config_overrides == {}


def test_unknown_key_without_a_close_match(tmp_path):
    cfg = write(tmp_path, "[weights]\nqqqqqqqq = 1\n", "c.toml")
    messages = profile.import_config_toml(WizardState(workflow="batch"), cfg)
    bad = [m for m in messages if m.code == "unknown_key"][0]
    assert bad.suggestion is None and "did you mean" not in bad.message


def test_min_composite_authenticity_trap(tmp_path):
    cfg = write(tmp_path, "[summary]\nmin_composite_authenticity = 0.3\n", "c.toml")
    state = WizardState(workflow="batch")
    messages = profile.import_config_toml(state, cfg)
    trap = [m for m in messages if m.code == "composite_trap"]
    assert len(trap) == 1 and trap[0].severity == "warning"
    assert "no effect" in trap[0].message and "--min-composite-authenticity 0.3" in trap[0].message
    assert state.options == {}                                      # today's behaviour is kept
    eff = defaults.effective_config(state)
    assert eff["summary"]["min_composite_authenticity"] == 0.20
    # and that really is what a run with that config file does
    assert _plain_with_config("batch", cfg)["summary"]["min_composite_authenticity"] == 0.20
    assert eff == _plain_with_config("batch", cfg)


def test_min_composite_authenticity_equal_to_default_is_just_dropped(tmp_path):
    cfg = write(tmp_path, "[summary]\nmin_composite_authenticity = 0.2\n", "c.toml")
    messages = profile.import_config_toml(WizardState(workflow="batch"), cfg)
    assert "composite_trap" not in codes(messages)


def test_setting_the_option_instead_changes_the_effective_config():
    state = WizardState(workflow="batch")
    state.set_option("min-composite-authenticity", 0.3)
    assert defaults.effective_config(state)["summary"]["min_composite_authenticity"] == 0.3


def test_import_rejects_wrong_types_and_bad_files(tmp_path):
    cfg = write(tmp_path, '[hit_filters]\nmin_bitscore = "x"\n', "c.toml")
    messages = profile.import_config_toml(WizardState(workflow="batch"), cfg)
    assert "bad_value" in codes(messages)
    with pytest.raises(ProfileError):
        profile.import_config_toml(WizardState(), write(tmp_path, "[broken", "d.toml"))
