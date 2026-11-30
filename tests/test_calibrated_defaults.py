"""Calibrated v1 defaults for whole-read LAST alignment (-T 1): above-genus outside-best-hit floor margin 0.0 plus a
0.60 composite-v2 bar for plurality-collecting high-rank rows (lca-above fraction >= 0.25). placeholder_lift is "off".

Covers: the packaged default values, that every config path the CLI / pipeline / GUI uses agrees, that the
values reach the classifier, that an explicit user config can change them, and that run info records them."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from fillet.config import default_config, load_config
from fillet.relic_lca import RelicLCAClassifier
from fillet.taxonomy import Taxon, Taxonomy

ASG = "outside_best_hit_floor_above_genus_min_score_margin"
HR = "min_composite_authenticity_v2_high_rank"
HRF = "composite_high_rank_min_lca_above_fraction"


def test_packaged_default_values():
    c = default_config()
    assert c["assignment"][ASG] == 0.0
    assert c["summary"][HR] == 0.60
    assert c["summary"][HRF] == 0.25
    assert c["assignment"]["placeholder_lift"] == "off"
    # the base floor and the other targeted clause are unchanged
    assert c["assignment"]["outside_best_hit_floor"] is True
    assert c["assignment"]["outside_best_hit_floor_min_score_margin"] == 5.0
    assert c["summary"]["plurality_collector_min_direct_reads"] == 0


def test_load_config_none_and_empty_file_agree(tmp_path):
    empty = tmp_path / "empty.toml"
    empty.write_text("")
    for cfg in (load_config(None), load_config(str(empty))):
        assert cfg["assignment"][ASG] == 0.0
        assert cfg["summary"][HR] == 0.60
        assert cfg["summary"][HRF] == 0.25


def test_explicit_config_can_override_the_calibrated_values(tmp_path):
    p = tmp_path / "off.toml"
    p.write_text(f"[assignment]\n{ASG} = -1.0\n[summary]\n{HR} = 0.0\n")
    cfg = load_config(str(p))
    assert cfg["assignment"][ASG] == -1.0
    assert cfg["summary"][HR] == 0.0
    assert cfg["summary"][HRF] == 0.25  # untouched keys keep the packaged default


def test_cli_config_path_carries_defaults_to_classifier():
    """The exact config a plain (no-flags) CLI run builds (load_config -> apply_mode_profile -> apply_config_overrides)
    holds the calibrated values and the classifier instance picks them up."""
    from fillet.cli import _cli_default_classifier_config
    cfg = _cli_default_classifier_config()
    assert cfg["assignment"][ASG] == 0.0
    assert cfg["summary"][HR] == 0.60
    assert cfg["summary"][HRF] == 0.25
    assert cfg["assignment"]["placeholder_lift"] == "off"
    taxa = {"1": Taxon("1", "1", "no rank", "root"), "2": Taxon("2", "1", "superkingdom", "Eukaryota")}
    clf = RelicLCAClassifier(Taxonomy(taxa, root_taxid="1"), cfg)
    assert clf._outside_best_hit_floor_margin_above_genus == 0.0
    assert clf._outside_best_hit_floor_margin == 5.0


@pytest.mark.parametrize("mode", ["auto", "ancient", "modern"])
def test_mode_profiles_do_not_override_calibrated_values(mode):
    from fillet.cli import apply_mode_profile
    cfg = apply_mode_profile(load_config(None), mode)
    assert cfg["assignment"][ASG] == 0.0
    assert cfg["summary"][HR] == 0.60


def test_summary_stage_reads_the_summary_default():
    """The summary stage consumes [summary] via the same dict the CLI passes: with the shipped defaults a
    high-rank plurality-collecting row is held to 0.60 (see tests/test_targeted_gate_clauses.py for the
    mechanism); here only that the effective summary section carries the values end to end."""
    from fillet.cli import _cli_default_classifier_config
    s = _cli_default_classifier_config()["summary"]
    assert float(s.get(HR, 0.0)) == 0.60
    assert float(s.get(HRF, 0.25)) == 0.25


def test_run_dialog_defaults_come_from_default_config():
    src = (Path(__file__).resolve().parents[1] / "src" / "fillet" / "gui" / "run_dialog.py").read_text()
    # the dialog reads shipped defaults from default_config.toml (no hard-coded copy of these keys)
    assert "default_config" in src
    assert ASG not in src and HR not in src


def test_no_hardcoded_default_in_cli_source():
    cli = (Path(__file__).resolve().parents[1] / "src" / "fillet" / "cli.py").read_text()
    assert ASG not in cli and HR not in cli  # no CLI flag/default can disagree with default_config.toml


def test_run_info_records_effective_calibration(tmp_path):
    from fillet.runinfo import _config_diff, effective_calibration_block
    d = _config_diff(None)
    e = d["_effective_calibration"]
    assert e[f"assignment.{ASG}"] == 0.0
    assert e[f"summary.{HR}"] == 0.60
    assert e[f"summary.{HRF}"] == 0.25
    assert e["assignment.placeholder_lift"] == "off"
    json.dumps(d)  # serialisable for 00_RUN_INFO.json
    # a user config that changes a value is visible both as a non-default leaf and in the effective block
    p = tmp_path / "off.toml"
    p.write_text(f"[summary]\n{HR} = 0.0\n")
    d2 = _config_diff(str(p))
    assert d2[f"summary.{HR}"] == 0.0
    assert d2["_effective_calibration"][f"summary.{HR}"] == 0.0


def test_effective_calibration_block_accepts_old_and_new_key():
    from fillet.runinfo import effective_calibration_block
    assert effective_calibration_block({"_effective_calibration": {"a": 1}}) == {"a": 1}
    assert effective_calibration_block({"_effective_combo_e": {"b": 2}}) == {"b": 2}  # RUN_INFO files from earlier builds
    assert effective_calibration_block({}) == {}
    assert effective_calibration_block(None) == {}


def test_default_config_toml_comments_do_not_claim_off():
    text = (Path(__file__).resolve().parents[1] / "src" / "fillet" / "data" / "default_config.toml").read_text()
    assert "Off (-1) by default" not in text
    assert "Both clauses are OFF" not in text
