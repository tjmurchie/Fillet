"""Qt-free tests of the v7 review fixes: regional mode without a table, tooltip wording, changed-setting reasons,
the bounded tool-version probe, the preprocessing-tool readiness rule and the one taxonomy-date rule."""
from __future__ import annotations

import time

from fillet.wizard import helpcore, manifest_run, plausmodel as pm, readiness as rd, validate
from fillet.wizard.catalogue import load_catalogue
from fillet.wizard.optionrows import changed_reason
from fillet.wizard.state import WizardState

import wizard_golden_support as gold

REAL_TOOL_VERSIONS = manifest_run.tool_versions            # the conftest stub replaces the module attribute per test


def _which(*present):
    return lambda name: ("/usr/bin/" + name) if name in present else None


def _checks(state, which, exists=lambda p: False):
    return rd.run_checks(state, method="screen", which=which, flyguide=lambda: "/opt/FlyGuide", meminfo=lambda: (256 << 30, 200 << 30),
                         free_gb=lambda p: 1000.0, exists=exists)


# ------------------------------------------------------------------------------------------------ M1

def test_regional_mode_without_a_table_warns_in_validate_and_readiness_but_changes_no_flags():
    state = gold.batch_minimal()
    before = pm.mode_flags(state)
    pm.apply_mode(state, pm.MODE_REGIONAL)
    assert pm.regional_table_missing(state)
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility"] and "--regional-taxa" not in pm.mode_flags(state)
    assert before == [] or before != pm.mode_flags(state)
    report = validate.validate(state, ("cheap",))
    found = [i for i in report.issues if i.code == "PLAUSIBILITY_REGIONAL_NO_TABLE"]
    assert len(found) == 1 and found[0].severity == "warning" and found[0].page == "plausibility"
    assert "no plausibility check" in found[0].message
    checks = _checks(state, _which("fastp", "lastal", "lastdb", "blastdbcmd", "krakenuniq", "screen", "setsid"))
    warn = [c for c in checks if c.key == "regional_table"]
    assert len(warn) == 1 and warn[0].status == rd.WARN


def test_no_warning_once_a_table_is_set_or_in_the_other_modes(tmp_path):
    state = gold.batch_minimal()
    for mode in (pm.MODE_PER_SAMPLE, pm.MODE_NONE):
        pm.apply_mode(state, mode)
        assert not pm.regional_table_missing(state)
        assert not [i for i in validate.validate(state, ("cheap",)).issues if i.code == "PLAUSIBILITY_REGIONAL_NO_TABLE"]
    table = tmp_path / "regional.tsv"
    table.write_text("taxon\tstatus\nUrsus arctos\tplausible\n")
    pm.use_site_table(state, str(table))
    assert not pm.regional_table_missing(state)
    assert not [i for i in validate.validate(state, ("cheap",)).issues if i.code == "PLAUSIBILITY_REGIONAL_NO_TABLE"]
    assert not [c for c in _checks(state, _which("fastp", "lastal", "lastdb", "blastdbcmd", "krakenuniq", "screen", "setsid"))
                if c.key == "regional_table"]


# ------------------------------------------------------------------------------------------------ M2, S1

def _rec(option_id):
    return load_catalogue().find(option_id)


def test_pullup_rescue_tooltip_says_cumulative_and_names_the_three_step_mammal_chain():
    rec = _rec("config.assignment.unranked_threshold_lookdown_max_pullup_rescues")
    text = (rec.summary + " " + rec.why_default).lower()
    assert "consecutive" not in text and "over the whole walk" in text
    assert "boreoeutheria" in text and "theria" in text and "covers the short" not in text


def test_package_b_and_promote_threshold_and_composite_version_wording():
    assert "together with the windows-capped composite gate" in _rec("config.assignment.assignment_package_b").why_default
    promote = _rec("windows-rank-promote-threshold").why_default
    assert "Measured over long production use" not in promote and "known truth" in promote and "60 to 66" in promote
    composite = _rec("composite-version")
    assert "plain hybrid choice" in composite.risk and "plain hybrid choice" in composite.when_to_change


# ------------------------------------------------------------------------------------------------ S2

def test_changed_reason_keeps_the_status_warning_for_options_without_a_summary():
    rec = _rec("cross-clade-graduated")
    assert not rec.summary and rec.status != "validated-default"
    assert "Do not use in production" in changed_reason(rec)
    plain = _rec("config.assignment.assignment_package_b")
    assert plain.summary and changed_reason(plain) == plain.summary.strip()


def test_readme_and_review_rows_carry_the_warning_for_a_changed_opt_in_option():
    from fillet.wizard import launch, reviewmodel
    state = gold.batch_minimal()
    state.set_option("cross-clade-graduated", False)
    rows = [r for r in reviewmodel.changed_rows(state) if r.option_id == "cross-clade-graduated"]
    assert rows and "Do not use in production" in rows[0].reason
    from fillet.wizard import emit
    readme = launch.build_readme(state, emit.build_invocation(state))
    assert "Do not use in production" in readme


# ------------------------------------------------------------------------------------------------ S3

def test_bounded_run_returns_output_and_kills_a_child_that_holds_the_pipe():
    done = manifest_run._bounded_run(["sh", "-c", "echo hello"], timeout=2.0)
    assert done.stdout.strip() == "hello" and done.returncode == 0
    start = time.monotonic()
    try:
        manifest_run._bounded_run(["sh", "-c", "sleep 20 & sleep 20"], timeout=0.3)
    except Exception as exc:                                       # noqa: BLE001
        assert type(exc).__name__ == "TimeoutExpired"
    else:
        raise AssertionError("the probe should have timed out")
    assert time.monotonic() - start < 5.0


def test_tool_versions_are_cached_per_process_and_each_call_is_capped_at_one_second(monkeypatch):
    calls = []

    def fake(statuses, runner=None, timeout=8.0):
        calls.append((runner, timeout))
        return {s.name: "x 1" for s in statuses if s.path}

    monkeypatch.setattr(helpcore, "tool_versions", fake)
    monkeypatch.setattr(helpcore, "detect_tools", lambda *a, **k: [helpcore.ToolStatus("fastp", True, "p", "/usr/bin/fastp")])
    REAL_TOOL_VERSIONS.cache_clear()
    try:
        first = REAL_TOOL_VERSIONS()
        second = REAL_TOOL_VERSIONS()
    finally:
        REAL_TOOL_VERSIONS.cache_clear()
    assert first is second and len(calls) == 1
    assert calls[0][0] is manifest_run._bounded_run and calls[0][1] <= 1.0
    assert manifest_run.VERSION_TIMEOUT_S <= 1.0


def test_the_suite_never_probes_real_host_tools(monkeypatch):
    assert manifest_run.tool_versions is not REAL_TOOL_VERSIONS          # the autouse stub is active in wizard tests
    assert "fastp" in manifest_run.tool_versions()


# ------------------------------------------------------------------------------------------------ S4

def _batch(**options):
    state = WizardState(workflow="batch", name="demo")
    for key, value in options.items():
        state.set_option(key.replace("_", "-"), value)
    return state


_BASE = ("lastal", "lastdb", "blastdbcmd", "krakenuniq", "screen", "setsid")


def _by_key(checks):
    return {c.key: c for c in checks}


def test_auto_preprocessing_falls_back_to_adapterremoval_without_blocking():
    got = _by_key(_checks(_batch(), _which(*_BASE, "AdapterRemoval")))
    assert got["fastp"].status == rd.NOTE and "AdapterRemoval" in got["fastp"].title


def test_auto_preprocessing_blocks_only_when_neither_tool_is_found():
    got = _by_key(_checks(_batch(), _which(*_BASE)))
    assert got["fastp"].status == rd.BLOCKER and "Neither fastp nor AdapterRemoval" in got["fastp"].title


def test_explicit_fastp_still_blocks_and_conda_folders_are_searched():
    state = _batch(preprocess_tool="fastp")
    assert _by_key(_checks(state, _which(*_BASE, "AdapterRemoval")))["fastp"].status == rd.BLOCKER
    in_conda = lambda p: p.endswith("/miniforge3/bin/fastp")                    # noqa: E731
    assert "fastp" not in _by_key(_checks(state, _which(*_BASE), exists=in_conda))
    assert "fastp" not in _by_key(_checks(_batch(), _which(*_BASE), exists=in_conda))
    assert _by_key(_checks(_batch(preprocess_tool="AdapterRemoval"), _which(*_BASE)))["AdapterRemoval"].status == rd.BLOCKER
