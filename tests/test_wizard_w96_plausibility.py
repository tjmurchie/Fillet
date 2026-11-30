"""W96: plausibility is ON by default in the wizard; setup checks, trouble helpers, fallbacks in profile and manifest.

No test here touches the network: the probe is always a fake or the opener is replaced."""
from __future__ import annotations

import io
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import socket  # noqa: E402
import urllib.error  # noqa: E402

import pytest  # noqa: E402

from fillet.wizard import manifest_run, plauscheck as pc, plausmodel as pm, readiness  # noqa: E402
from fillet.wizard.profile import load_profile, save_profile  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


def _state():
    return WizardState(workflow="batch", name="t")


def _keys(checks):
    return {c.key: c for c in checks}


def _ok_probe():
    return pc.ProbeResult(True, "", "HTTP 200", 0.1)


def _good_db(tmp_path):
    p = tmp_path / "builtin_palaeo.sqlite"
    p.write_bytes(pc.SQLITE_MAGIC + b"\x00" * 100)
    return p


# ------------------------------------------------------------------------------------------------ default ON

def test_fresh_state_has_plausibility_on_per_sample():
    state = _state()
    assert pm.NEW_RUN_DEFAULT_MODE == pm.MODE_PER_SAMPLE
    assert state.get_option(pm.PER_SAMPLE_ID) is True
    assert pm.mode_of(state) == pm.MODE_PER_SAMPLE
    assert "ON" in pc.status_text(state)
    assert "--no-per-sample-plausibility" not in pm.mode_flags(state)          # the command keeps the program default (on)


def test_status_text_for_every_mode():
    state = _state()
    pm.apply_mode(state, pm.MODE_REGIONAL)
    assert "OFF until" in pc.status_text(state)
    state.set_option(pm.REGIONAL_ID, "/x/table.tsv")
    assert "ON" in pc.status_text(state) and "regional" in pc.status_text(state)
    pm.apply_mode(state, pm.MODE_NONE)
    assert "OFF" in pc.status_text(state) and "no ecological line" in pc.status_text(state)


def test_two_modes_text_names_both_modes_and_recommends():
    assert "Per-sample" in pc.TWO_MODES_TEXT and "regional table" in pc.TWO_MODES_TEXT and "Recommendation" in pc.TWO_MODES_TEXT


# ------------------------------------------------------------------------------------------------ the checks

def test_checks_all_good(tmp_path):
    checks = pc.checks_for(_state(), probe=_ok_probe, flyguide=lambda: "/fg", palaeo_path=_good_db(tmp_path),
                           free_gb=lambda p: 500.0, n_sites=3)
    k = _keys(checks)
    assert k["flyguide"].status == readiness.OK and k["network"].status == readiness.OK
    assert k["palaeo_db"].status == readiness.OK and k["disk_plausibility"].status == readiness.OK
    assert "3 sites" in k["plausibility_time"].detail and "minutes" in k["plausibility_time"].detail
    assert not pc.trouble(checks)


@pytest.mark.parametrize("exc, kind", [
    (urllib.error.URLError(OSError(-2, "Name or service not known")), "no-network"),
    (socket.timeout("timed out"), "timeout"),
    (urllib.error.HTTPError("u", 429, "Too Many Requests", {}, io.BytesIO(b"")), "rate-limit"),
])
def test_network_failures_are_classified_with_what_to_do(exc, kind, tmp_path):
    def boom(url, timeout=None):
        assert timeout == pc.PROBE_TIMEOUT_S                      # always bounded
        raise exc
    res = pc.default_network_probe(opener=boom)                   # the env switch is cleared by the fixture below
    assert not res.ok and res.kind == kind
    checks = pc.checks_for(_state(), probe=lambda: res, flyguide=lambda: "/fg", palaeo_path=_good_db(tmp_path),
                           free_gb=lambda p: 500.0)
    net = _keys(checks)["network"]
    assert net.status == readiness.WARN and "GBIF cannot be reached" in net.title
    assert pc.FAILURE_HELP[kind][1].split(",")[0][:20] in net.fix                # the 'what to do' text is carried
    assert "Skip plausibility for this run" in net.fix                            # and the safe alternatives are named
    assert pc.trouble(checks)


@pytest.fixture(autouse=True)
def _probe_enabled_only_where_asked(monkeypatch):
    # conftest switches the probe off for the whole suite; tests of the probe pass a fake opener and need it on.
    monkeypatch.delenv("FILLET_WIZARD_NO_NETWORK_PROBE", raising=False)
    # a real connection must never be possible from here
    import urllib.request
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: (_ for _ in ()).throw(AssertionError("real network use")))


def test_probe_never_raises_and_switch_skips_it(monkeypatch):
    res = pc.default_network_probe(opener=lambda url, timeout=None: (_ for _ in ()).throw(RuntimeError("weird")))
    assert not res.ok and res.kind in pc.FAILURE_HELP
    monkeypatch.setenv("FILLET_WIZARD_NO_NETWORK_PROBE", "1")
    assert pc.default_network_probe().ok                                          # skipped, not a failure


def test_probe_ok_with_fake_opener():
    class Resp:
        status = 200
        def __enter__(self): return self
        def __exit__(self, *a): return False
    assert pc.default_network_probe(opener=lambda url, timeout=None: Resp()).ok


def test_a_probe_that_raises_is_caught(tmp_path):
    def probe():
        raise socket.timeout("timed out")
    checks = pc.checks_for(_state(), probe=probe, flyguide=lambda: "/fg", palaeo_path=_good_db(tmp_path), free_gb=lambda p: 9.0)
    assert _keys(checks)["network"].status == readiness.WARN


def test_missing_flyguide_warns_with_fix(tmp_path):
    checks = pc.checks_for(_state(), probe=_ok_probe, flyguide=lambda: None, palaeo_path=_good_db(tmp_path), free_gb=lambda p: 9.0)
    fg = _keys(checks)["flyguide"]
    assert fg.status == readiness.WARN and "FLYGUIDE_DIR" in fg.fix and pc.trouble(checks)


def test_disk_full_warns(tmp_path):
    checks = pc.checks_for(_state(), probe=_ok_probe, flyguide=lambda: "/fg", palaeo_path=_good_db(tmp_path),
                           free_gb=lambda p: 0.2)
    assert _keys(checks)["disk_plausibility"].status == readiness.WARN


def test_missing_palaeo_db_is_loud(tmp_path):
    missing = tmp_path / "nope" / "builtin_palaeo.sqlite"
    checks = pc.checks_for(_state(), probe=_ok_probe, flyguide=lambda: "/fg", palaeo_path=missing, free_gb=lambda p: 9.0)
    c = _keys(checks)["palaeo_db"]
    assert c.status == readiness.WARN and c.title.startswith("BUNDLED PALAEO DATABASE MISSING")
    assert "THE BUNDLED PALAEO DATABASE IS MISSING" in c.detail and "HOW TO GET IT" in c.detail
    assert "fillet build-palaeo-db" in c.detail and str(missing) in c.detail
    assert pc.trouble(checks)
    assert pc.check_palaeo_db(missing, required=True).status == readiness.BLOCKER
    empty = tmp_path / "empty.sqlite"
    empty.write_bytes(b"")
    assert pc.palaeo_db_problem(empty) == "empty"
    junk = tmp_path / "junk.sqlite"
    junk.write_bytes(b"not sqlite at all")
    assert pc.palaeo_db_problem(junk) == "not an SQLite file"


def test_shipped_palaeo_db_is_present_in_this_clone():
    assert pc.palaeo_db_problem() is None


def test_none_mode_gives_an_off_warning_and_regional_mode_is_quiet(tmp_path):
    state = _state()
    pm.apply_mode(state, pm.MODE_NONE)
    assert _keys(pc.checks_for(state))["plausibility_off"].status == readiness.WARN
    table = tmp_path / "t.tsv"
    table.write_text("taxid\n1\n")
    pm.use_site_table(state, str(table))
    k = _keys(pc.checks_for(state))
    assert k["plausibility_mode"].status == readiness.OK and "network" not in k and "flyguide" not in k


def test_no_probe_means_no_network_use():
    checks = pc.checks_for(_state(), flyguide=lambda: "/fg", free_gb=lambda p: 9.0)
    assert _keys(checks)["network"].status == readiness.NOTE                     # a note only; nothing was requested


def test_readiness_run_checks_reports_the_same_plausibility_checks(tmp_path, monkeypatch):
    seen = []
    def probe():
        seen.append(1)
        return _ok_probe()
    out = readiness.run_checks(_state(), folder=str(tmp_path), method="nohup", flyguide=lambda: "/fg",
                               free_gb=lambda p: 500.0, network_probe=probe, which=lambda n: "/bin/" + n)
    keys = {c.key for c in out}
    assert {"flyguide", "network", "palaeo_db", "plausibility_time"} <= keys and seen == [1]


def test_report_text_lists_alternatives_only_on_trouble(tmp_path):
    good = pc.checks_for(_state(), probe=_ok_probe, flyguide=lambda: "/fg", palaeo_path=_good_db(tmp_path), free_gb=lambda p: 9.0)
    assert "Safe alternatives" not in pc.report_text(good)
    bad = pc.checks_for(_state(), probe=lambda: pc.ProbeResult(False, "no-network", "x"), flyguide=lambda: None,
                        palaeo_path=_good_db(tmp_path), free_gb=lambda p: 9.0)
    text = pc.report_text(bad)
    assert "Safe alternatives" in text and "Skip plausibility for this run" in text and "no ecological line" in text


def test_error_messages_have_a_what_to_do_line():
    cases = {"OSError: [Errno 28] No space left on device": "disk-full", "HTTP 429 Too Many Requests": "rate-limit",
             "The read operation timed out": "timeout", "Temporary failure in name resolution": "no-network",
             "FlyGuide not found - set FLYGUIDE_DIR": "no-flyguide", "the query returned no records for this box": "empty-bbox",
             "something strange": "other"}
    for text, kind in cases.items():
        assert pc.classify_error(text) == kind
        assert "What to do:" in pc.explain_error(text)


# ------------------------------------------------------------------------------------------------ fallbacks

def test_fallback_skip_is_in_profile_and_manifest(tmp_path):
    state = _state()
    rec = pc.apply_fallback(state, pc.FB_SKIP, reason="network down")
    assert pm.mode_of(state) == pm.MODE_NONE and rec["kind"] == pc.FB_SKIP
    path = str(tmp_path / "t.fillet_run.toml")
    text = save_profile(state, path)
    assert "[wizard.plausibility_fallback]" in text and 'kind = "skip"' in text
    again = load_profile(path)
    fb = pc.fallback_of(again)
    assert fb is not None and fb["kind"] == pc.FB_SKIP and fb["reason"] == "network down"
    entry = pc.manifest_entry(again)
    assert entry["mode"] == pm.MODE_NONE and entry["fallback"]["kind"] == pc.FB_SKIP and "no ecological line" in entry["warning"]
    data, _w = manifest_run.build_manifest(again, path)
    assert data["plausibility"]["fallback"]["kind"] == pc.FB_SKIP
    assert any(c.key == "plausibility_fallback" and c.status == readiness.WARN for c in pc.checks_for(again))


def test_fallback_regional_and_palaeo_with_table(tmp_path):
    table = tmp_path / "t.tsv"
    table.write_text("taxid\n1\n")
    for kind in (pc.FB_REGIONAL, pc.FB_PALAEO):
        state = _state()
        pc.apply_fallback(state, kind, reason="no flyguide", table=str(table))
        assert pm.mode_of(state) == pm.MODE_REGIONAL and state.options[pm.REGIONAL_ID] == str(table)
        assert pm.PER_SAMPLE_ID in state.options and state.options[pm.PER_SAMPLE_ID] is False
        entry = pc.manifest_entry(state)
        assert entry["fallback"]["kind"] == kind and entry["regional_table"] == str(table)
        assert "fallback" in pc.status_text(state)


def test_fallback_without_table_leaves_the_regional_no_table_state():
    state = _state()
    pc.apply_fallback(state, pc.FB_REGIONAL)
    assert pm.regional_table_missing(state)


def test_fallback_goes_stale_when_the_mode_is_changed_by_hand():
    state = _state()
    pc.apply_fallback(state, pc.FB_SKIP)
    pm.apply_mode(state, pm.MODE_PER_SAMPLE)
    assert pc.fallback_of(state) is None
    assert "fallback" not in pc.manifest_entry(state)


def test_unknown_fallback_is_rejected():
    with pytest.raises(ValueError):
        pc.apply_fallback(_state(), "bogus")


def test_manifest_default_entry_is_per_sample():
    entry = pc.manifest_entry(_state())
    assert entry == {"mode": pm.MODE_PER_SAMPLE, "default_mode_for_new_runs": pm.MODE_PER_SAMPLE}


# ------------------------------------------------------------------------------------------------ CLI and text wizard

def test_run_check_prints_the_plausibility_setup(tmp_path, monkeypatch):
    from fillet.wizard import runner
    monkeypatch.setattr(pc, "default_network_probe", lambda *a, **k: pc.ProbeResult(False, "no-network", "mock"))
    text = runner.plausibility_setup_text(_state())
    assert text.startswith("Plausibility setup:") and "GBIF cannot be reached" in text and "Safe alternatives" in text
    assert runner.plausibility_setup_text(WizardState(workflow="prepare-databases", name="t")) == ""


def test_text_wizard_offers_the_alternatives_on_trouble(monkeypatch):
    from fillet.wizard import text_wizard as tw
    monkeypatch.setattr(pc, "default_network_probe", lambda *a, **k: pc.ProbeResult(False, "timeout", "mock"))
    out = io.StringIO()
    p = tw.Prompter(io.StringIO("4\n"), out)                    # the menu: 4 = skip
    state = _state()
    tw._plausibility_trouble(p, state)
    assert pm.mode_of(state) == pm.MODE_NONE and pc.fallback_of(state)["kind"] == pc.FB_SKIP
    assert "WARNING: plausibility is skipped" in out.getvalue()
    # keeping per-sample changes nothing
    state2 = _state()
    tw._plausibility_trouble(tw.Prompter(io.StringIO("1\n"), io.StringIO()), state2)
    assert pm.mode_of(state2) == pm.MODE_PER_SAMPLE and pc.fallback_of(state2) is None
