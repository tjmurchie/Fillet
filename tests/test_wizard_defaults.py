"""Effective-default resolver: sources, code-fallback values re-read from the code, effective config."""
from __future__ import annotations

import ast
import inspect

import pytest

from fillet import cli as fcli
from fillet import relic_lca
from fillet.config import load_config
from fillet.wizard import defaults
from fillet.wizard.catalogue import load_catalogue
from fillet.wizard.state import WizardState

CAT = load_catalogue()
QUICK_IDS = {r.id for r in CAT.records if r.is_quick_lca}


@pytest.fixture(scope="module")
def batch():
    return defaults.effective_defaults("batch")


def test_unknown_workflow_rejected():
    with pytest.raises(ValueError):
        defaults.effective_defaults("nonsense")


def test_batch_quick_flag_source_counts(batch):
    counts = defaults.counts_by_source(batch, QUICK_IDS)
    assert counts["toml"] == 31
    assert counts["cli_only"] == 1
    assert counts["code_fallback"] == 13
    assert sum(counts.values()) == len(QUICK_IDS) == 45


@pytest.mark.parametrize("workflow", ["batch", "metagenome", "classify"])
def test_quick_counts_hold_for_every_workflow(workflow):
    d = defaults.effective_defaults(workflow)
    counts = defaults.counts_by_source(d, QUICK_IDS)
    assert (counts["toml"], counts["cli_only"], counts["code_fallback"]) == (31, 1, 13)


def test_toml_values_come_from_the_shipped_file(batch):
    raw = load_config(None)
    for rec in CAT.records:
        if rec.id in batch and batch[rec.id].source == "toml" and rec.config and rec.config["live"]:
            node = raw
            for part in rec.config["section"].split("."):
                node = node[part]
            assert batch[rec.id].value == node[rec.config["key"]], rec.id


def test_cli_only_composite_default(batch):
    d = batch["min-composite-authenticity"]
    assert d.source == "cli_only" and d.value == fcli._QUICK_LCA_CLI_DEFAULTS["min_composite_authenticity"] == 0.20


def test_threads_is_runtime_and_not_baked(batch):
    d = batch["threads"]
    assert d.source == "runtime" and d.value == "auto"
    assert str(fcli._DEFAULT_THREADS) in d.note and "80% of CPUs" in d.note
    assert defaults.threads_display(10) == "max(4, 80% of CPUs) = 8 on this computer"
    assert defaults.threads_display(2) == "max(4, 80% of CPUs) = 4 on this computer"


def test_bool_concepts_use_the_positive_default(batch):
    assert batch["shared-db"].value is True          # --no-shared-db is the only flag
    assert batch["viewer"].value is True
    assert batch["uniqweight"].value is True
    assert batch["cross-clade-graduated"].value is True
    assert batch["suppress-unclassified-nodes"].value is False
    assert batch["stop-on-error"].value is False


def test_argparse_and_auto_sources(batch):
    assert (batch["ref-mode"].value, batch["ref-mode"].source) == ("organelles-prokaryotes", "argparse")
    assert batch["mode"].value == "auto"
    for rid in ("kraken-db", "last-train-file", "regional-taxa"):
        assert batch[rid].source == "auto" and batch[rid].value is None and batch[rid].note


def test_sheet_records_have_no_default(batch):
    assert not any(rid.startswith("sheet.") for rid in batch)


def test_prepare_defaults():
    d = defaults.effective_defaults("prepare-databases")
    assert set(d) == {r.id for r in CAT.records if r.scope == "prepare"}
    assert d["prepare.threads"].source == "runtime"


def test_result_is_a_copy():
    a = defaults.effective_defaults("batch")
    a.pop("ref-mode")
    assert "ref-mode" in defaults.effective_defaults("batch")


def test_mode_profile_changes_are_labelled():
    d = defaults.effective_defaults("batch", "bacteria-genome")
    auto = defaults.effective_defaults("batch", "auto")
    for rid, value in d.items():
        if value.note and "--mode" in value.note:
            assert auto[rid].value != value.value or auto[rid].source != value.source


# ------------------------------------------------------------------ code fallbacks

FALLBACK_IDS = sorted(r.id for r in CAT.records if r.has_code_fallback)


def test_thirteen_code_fallbacks_declared():
    assert len(FALLBACK_IDS) == 13
    assert set(FALLBACK_IDS) <= QUICK_IDS


def _literal_gets(tree):
    """Map key -> list of literal defaults found in ``<expr>.get("key", <literal>)`` calls."""
    found = {}
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get"):
            continue
        if len(node.args) != 2 or not isinstance(node.args[0], ast.Constant) or not isinstance(node.args[0].value, str):
            continue
        try:
            literal = ast.literal_eval(node.args[1])
        except ValueError:
            continue
        found.setdefault(node.args[0].value, []).append(literal)
    return found


@pytest.fixture(scope="module")
def code_defaults():
    # Method: parse relic_lca.py and collect the literal second argument of every
    # `.get("<config key>", <literal>)` call. A fallback is accepted only when at least one such call
    # exists and every call for that key agrees, so a changed or duplicated fallback fails loudly.
    return _literal_gets(ast.parse(inspect.getsource(relic_lca)))


@pytest.mark.parametrize("rid", FALLBACK_IDS)
def test_code_fallback_matches_relic_lca(rid, code_defaults):
    rec = CAT.get(rid)
    key = rec.config["key"]
    literals = code_defaults.get(key)
    assert literals, "no .get(%r, <literal>) call found in relic_lca.py" % key
    assert all(lit == rec.code_fallback_default and type(lit) is type(rec.code_fallback_default)
               for lit in literals), (rid, literals, rec.code_fallback_default)


def test_code_fallback_resolution(batch):
    for rid in FALLBACK_IDS:
        assert batch[rid].source == "code_fallback"
        assert batch[rid].value == CAT.get(rid).code_fallback_default


# ----------------------------------------------------------------- effective_config

def _plain_run_config(workflow="batch", mode="auto", config_path=None):
    """Config exactly as cmd_* build it for a run with no other flags."""
    ns = defaults.parser_defaults(workflow)
    cfg = load_config(config_path)
    cfg = fcli.apply_mode_profile(cfg, mode)
    return fcli.apply_config_overrides(cfg, ns)


def test_effective_config_of_empty_state_matches_plain_run():
    state = WizardState(workflow="batch")
    assert defaults.effective_config(state) == _plain_run_config()
    assert defaults.effective_config(state) == fcli._cli_default_classifier_config()


def test_effective_config_applies_options_and_overrides():
    state = WizardState(workflow="batch")
    state.set_option("min-bitscore", 55.0)
    state.set_option("cross-clade-graduated", False)
    state.set_config("assignment", "outside_best_hit_floor_min_score_margin", 7.5)
    cfg = defaults.effective_config(state)
    assert cfg["hit_filters"]["min_bitscore"] == 55.0
    assert cfg["weights"]["cross_clade_graduated"] is False
    assert cfg["assignment"]["outside_best_hit_floor_min_score_margin"] == 7.5
    assert cfg["summary"]["min_composite_authenticity"] == 0.20


def test_effective_config_uses_the_mode_profile():
    state = WizardState(workflow="classify")
    state.set_option("mode", "bacteria-genome")
    assert defaults.effective_config(state) == _plain_run_config("classify", "bacteria-genome")


def test_effective_config_rejects_prepare():
    with pytest.raises(ValueError):
        defaults.effective_config(WizardState(workflow="prepare-databases"))
