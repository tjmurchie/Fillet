"""Validation and ``fillet run`` handling of a site-preparation state (Qt-free, offline)."""
from __future__ import annotations

import io
from argparse import Namespace

import pytest

from fillet.wizard import profile, runner, sitegeo
from fillet.wizard.state import WizardState
from fillet.wizard.validate import validate

import wizard_golden_support as gold


def _state(**site) -> WizardState:
    state = gold._state("prepare-site", "yukon", {})
    state.site.update({"name": "yukon", "mode": "point", "lat": 64.06, "lon": -139.43, "age_years": 14000.0,
                       "use_gbif": False})
    state.site.update(site)
    return state


def _codes(report):
    return [i.code for i in report.issues]


def test_a_good_site_has_no_errors_or_warnings(tmp_path):
    report = validate(_state(), tiers=("cheap", "medium"), folder=str(tmp_path))
    assert report.errors == [] and report.warnings == []
    assert "SITE_NO_TAXONOMY" in _codes(report)


def test_the_site_checks_come_with_the_cheap_tier():
    codes = _codes(validate(_state(lat=95.0, age_years=-3.0), tiers=("cheap",)))
    assert "SITE_LAT_RANGE" in codes and "SITE_AGE_RANGE" in codes and "SITE_GBIF_UNAVAILABLE" not in codes


def test_unreadable_description_is_reported_by_the_command_builder():
    state = _state()
    state.site.pop("lat")
    assert "ARGV_BUILD_ERROR" in _codes(validate(state, tiers=("cheap",)))


def test_missing_flyguide_is_a_warning_when_modern_records_are_wanted(monkeypatch, tmp_path):
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    report = validate(_state(use_gbif=True), tiers=("cheap", "medium"), folder=str(tmp_path))
    assert "SITE_GBIF_UNAVAILABLE" in [i.code for i in report.warnings]
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: tmp_path)
    assert "SITE_GBIF_UNAVAILABLE" not in _codes(validate(_state(use_gbif=True), tiers=("cheap", "medium"), folder=str(tmp_path)))


def test_a_chosen_flyguide_folder_must_hold_the_query_script(tmp_path):
    state = _state(use_gbif=True)
    state.set_option("site.flyguide-dir", str(tmp_path))
    assert "SITE_GBIF_UNAVAILABLE" in _codes(validate(state, tiers=("cheap", "medium"), folder=str(tmp_path)))
    (tmp_path / "gbif_query.py").write_text("")
    assert "SITE_GBIF_UNAVAILABLE" not in _codes(validate(state, tiers=("cheap", "medium"), folder=str(tmp_path)))


def test_missing_taxonomy_files_are_errors(tmp_path):
    state = _state()
    state.set_option("site.nodes", str(tmp_path / "nodes.dmp"))
    state.set_option("site.names", str(tmp_path / "names.dmp"))
    codes = _codes(validate(state, tiers=("cheap", "medium"), folder=str(tmp_path)))
    assert "DB_NODES_MISSING" in codes and "DB_NAMES_MISSING" in codes


def test_the_real_parser_rejects_nothing_for_a_good_site(tmp_path):
    assert "ARGV_PARSE_ERROR" not in _codes(validate(_state(), tiers=("cheap",), folder=str(tmp_path)))


def test_site_options_are_not_checked_against_run_workflow_rules(tmp_path):
    state = _state()
    state.set_option("site.pollen-max-tier", "native")
    assert [c for c in _codes(validate(state, tiers=("cheap", "medium"), folder=str(tmp_path))) if c.startswith("OPTION_")] == []


def test_print_command_shows_the_plausibility_line(tmp_path):
    state = _state()
    state.profile_path = str(tmp_path / "yukon.fillet_run.toml")
    text = runner.command_text(state)
    assert "-m fillet.cli plausibility" in text and "--point=64.06,-139.43" in text
    assert "--out %s/yukon.regional_taxa.tsv" % tmp_path in text


def test_run_refuses_to_run_a_site_profile_in_process(tmp_path):
    path = tmp_path / "yukon.fillet_run.toml"
    profile.save_profile(_state(), str(path))
    out, err = io.StringIO(), io.StringIO()
    args = Namespace(profile=[str(path)], print_command=False, check=False, emit=False, strict=False, yes=False,
                     folder=None, tiers="cheap")
    code = runner.run_one(runner.load_state(str(path), err), args, ("cheap",), out, err)
    assert code == 2 and "site profile" in err.getvalue() and "--emit" in err.getvalue()


def test_emit_writes_the_profile_script_and_readme(tmp_path):
    from fillet.wizard import launch
    written = [p.name for p in launch.write_artifacts(_state(), str(tmp_path / "f"))]
    assert written == ["yukon.fillet_run.toml", "prepare_site_yukon.sh", "yukon.README.md"]
    readme = (tmp_path / "f" / "yukon.README.md").read_text(encoding="utf-8")
    assert "site preparation" in readme and "prepare_site_yukon.sh" in readme
    assert (tmp_path / "f" / "prepare_site_yukon.sh").stat().st_mode & 0o100
