"""Progress model, event parser, log tail, per-sample runner and the opt-in progress events (no Qt, no network)."""
from __future__ import annotations

import io
import json
import os
import subprocess
import sys

import pytest

from fillet import plausibility
from fillet.wizard import buildprogress as bp
from fillet.wizard import buildrun, buildspecs, prebuild, sitegeo

P = bp.PROGRESS_PREFIX


def ev(event, **kw):
    return P + json.dumps({"event": event, **kw})


SAMPLE_EVENTS = [
    ev("plan", age_years=14000, period="late Pleistocene", gbif=True, palaeo=True, groups=["animals", "plants"]),
    ev("stage", stage="gbif", state="start", total=4),
    ev("query", state="start", source="GBIF", group="animals", tier=0, n=1, total=4),
    ev("query", state="done", source="GBIF", group="animals", tier=0, n=1, total=4, ok=True, seconds=12.5,
       species=210, records=5400),
    ev("query", state="start", source="GBIF", group="plants", tier=0, n=2, total=4),
    ev("query", state="done", source="GBIF", group="plants", tier=0, n=2, total=4, ok=True, seconds=0.2,
       species=80, records=900),
    ev("query", state="start", source="GBIF", group="animals", tier=1, n=3, total=4),
    ev("query", state="done", source="GBIF", group="animals", tier=1, n=3, total=4, ok=False, seconds=300.0),
    ev("stage", stage="gbif", state="done", total=4),
    ev("stage", stage="palaeo", state="start"),
    ev("stage", stage="palaeo", state="done", records=1200, points=900, sources={"neotoma": 700}),
    ev("stage", stage="merge", state="start"),
    ev("stage", stage="merge", state="done", rows=3100),
    ev("stage", stage="write", state="start"),
    ev("stage", stage="write", state="done"),
    ev("result", rows=3100, taxa=3000, census={"native": 1200, "genus_neutral": 100}, output="/t/x.tsv"),
]


def feed(lines, clock=None):
    m = bp.BuildProgress(clock=clock or (lambda: 100.0))
    m.start(now=0.0)
    for line in lines:
        m.feed_line(line)
    return m


def test_stages_weights_and_fraction_grow():
    m = feed(SAMPLE_EVENTS[:4], clock=lambda: 30.0)
    assert m.has_plan and m.queries_total == 4 and m.queries_done == 1
    gbif = m.stages[0]
    assert gbif.state == "active" and gbif.done == 1 and gbif.total == 4
    f1 = m.fraction()
    m.feed_line(SAMPLE_EVENTS[5])
    assert m.fraction() > f1 > 0.0
    assert m.fraction() < 0.7


def test_full_run_counters_activity_and_result():
    m = feed(SAMPLE_EVENTS)
    m.finish(0, now=60.0)
    assert m.succeeded and m.fraction() == 1.0
    assert m.queries_done == 3 and m.records == 5400 + 900 + 1200 and m.species == 290
    assert m.cache_hits == 1 and m.errors == 1
    rows = list(m.activity)
    assert [r.status for r in rows[:3]] == ["done", "cached", "failed"]
    assert rows[0].area == "closest area" and rows[2].area == "nearby area"
    assert m.result.rows == 3100 and m.result.census["native"] == 1200
    assert "3,100 rows written." in m.summary_lines()[0] and "native: 1200" in m.summary_lines()[2]
    assert "queries" in m.counters_text()


def test_skipped_stage_is_left_out_of_the_weights():
    m = feed([ev("plan", gbif=False, palaeo=True), ev("stage", stage="palaeo", state="start"),
              ev("stage", stage="palaeo", state="done", records=5, points=5)])
    assert m.stages[0].state == "skipped"
    assert m.stage_fraction() == pytest.approx(0.10 / 0.30)


def test_eta_needs_pace_and_is_none_when_finished():
    m = feed(SAMPLE_EVENTS[:6], clock=lambda: 40.0)
    secs = m.eta_seconds()
    assert secs is not None and secs > 0
    assert "min" in m.eta_text()
    m.finish(0, now=50.0)
    assert m.eta_seconds() is None
    assert bp.BuildProgress().eta_text() == "estimating ..."


def test_unfinished_clean_exit_without_result_is_not_success():
    m = feed(SAMPLE_EVENTS[:6])
    m.finish(0)
    assert not m.succeeded
    m2 = feed(SAMPLE_EVENTS[:6])
    m2.finish(2)
    assert not m2.succeeded and "exit code 2" in m2.error_text
    m3 = feed(SAMPLE_EVENTS[:6])
    m3.user_stopped = True
    m3.finish(130)
    assert m3.stopped and not m3.error_text


def test_plain_log_lines_are_followed_too():
    log = """INFO: Plausibility: age=14000 yr, period=late Pleistocene
INFO: GBIF query: taxon=animals bbox=-139.9,63.8,-138.9,64.3 basis=human_machine
INFO: GBIF query: taxon=plants bbox=-139.9,63.8,-138.9,64.3 basis=human_machine
WARNING: gbif_query.py exited 1: boom
INFO: Plausibility: 2500 rows (native=1000, plausible_global=1500) → /t/site.tsv
[fillet plausibility] 2400 taxa written → /t/site.tsv
"""
    m = feed(log.splitlines())
    m.finish(0)
    assert not m.structured and [a.taxon for a in m.activity][:2] == ["animals", "plants"]
    assert m.warnings and m.result.rows == 2500 and m.result.taxa == 2400 and m.result.output == "/t/site.tsv"
    assert m.result.census == {"native": 1000, "plausible_global": 1500} and m.succeeded


def test_error_line_and_garbage():
    m = feed(["Error: --bbox must be minLon,minLat,maxLon,maxLat (four numbers).", P + "{not json", "random text"])
    m.finish(1)
    assert "--bbox" in m.error_text and not m.succeeded


def test_cached_table_event():
    m = feed([ev("cached", output="/c/plaus_1.tsv")])
    assert m.cache_hits == 1 and list(m.activity)[0].status == "cached"


def test_per_sample_events_give_site_k_of_n():
    m = bp.BuildProgress(kind="samples", clock=lambda: 50.0)
    m.start(now=0.0)
    for line in [ev("samples", total=3), ev("sample", state="start", k=1, total=3, label="64.06, -139.43 (14,000 yr)"),
                 ev("plan", gbif=True, palaeo=True), ev("stage", stage="gbif", state="start", total=2),
                 ev("query", state="start", group="animals", tier=0, source="GBIF", total=2),
                 ev("query", state="done", group="animals", tier=0, source="GBIF", ok=True, seconds=5, records=10, species=2)]:
        m.feed_line(line)
    assert m.sample_total == 3 and m.sample_label.startswith("64.06") and "Pulling animals" in m.now_text
    f = m.fraction()
    assert 0 < f < 1 / 3.0 + 1e-9
    m.feed_line(ev("sample", state="done", k=1, total=3, label="a"))
    m.feed_line(ev("sample", state="start", k=2, total=3, label="b"))
    m.feed_line(ev("sample", state="failed", k=2, total=3, label="b", error="no network"))
    assert m.sample_done == 2 and m.sample_failed == [("b", "no network")]
    assert m.stage_fraction() == 0.0                 # the next site starts at zero
    m.finish(0)
    assert not m.succeeded                            # a failed site is not a clean success
    assert "Built 1 of 3 sites." == m.summary_lines()[0] and "b: no network" in m.summary_lines()[1]


def test_ring_buffer_is_bounded():
    m = bp.BuildProgress()
    for i in range(bp.RING_SIZE + 50):
        m.feed_line(ev("query", state="start", group="g%d" % i, source="GBIF", tier=0))
    assert len(m.activity) == bp.RING_SIZE


def test_confirmation_and_expected_queries():
    assert bp.expected_queries(["plants"], [(0, 0, 1, 1)] * 3) == 1
    n = bp.expected_queries(["animals", "plants"], [(0, 0, 1, 1), (0, 0, 2, 2), (0, 0, 3, 3)])
    assert n >= 6
    lines = bp.confirmation_lines(groups=["animals"], use_gbif=True, use_palaeo=True, queries=7)
    assert "about 7 queries" in lines[0] and "network" in lines[0] and "no network" in lines[1]
    assert "switched off" in bp.confirmation_lines(groups=[], use_gbif=False, use_palaeo=False)[1]


# ------------------------------------------------------------------ the opt-in events in plausibility.py

def test_events_are_silent_by_default(monkeypatch, capsys):
    monkeypatch.delenv(plausibility.PROGRESS_ENV, raising=False)
    plausibility.emit_progress("plan", x=1)
    assert capsys.readouterr().err == ""


def test_events_go_to_stderr_when_enabled_and_to_a_sink(monkeypatch, capsys):
    monkeypatch.setenv(plausibility.PROGRESS_ENV, "1")
    got = []
    plausibility.set_progress_sink(got.append)
    try:
        plausibility.emit_progress("stage", stage="gbif", state="start")
    finally:
        plausibility.set_progress_sink(None)
    err = capsys.readouterr().err
    assert err.startswith(plausibility.PROGRESS_PREFIX) and got == [{"event": "stage", "stage": "gbif", "state": "start"}]
    monkeypatch.setenv(plausibility.PROGRESS_ENV, "0")
    assert not plausibility.progress_enabled()


def test_generate_plausibility_emits_stages_without_network(tmp_path, monkeypatch):
    monkeypatch.delenv(plausibility.PROGRESS_ENV, raising=False)
    monkeypatch.setattr(plausibility, "_find_flyguide_dir", lambda cfg: None)
    got = []
    plausibility.set_progress_sink(got.append)
    try:
        cfg = plausibility.PlausibilityConfig(bbox=(-140.0, 63.0, -139.0, 64.0), age_years=14000, include_gbif=False,
                                              cache_dir=str(tmp_path / "c"))
        plausibility.generate_plausibility(cfg, tmp_path / "t.tsv")
    finally:
        plausibility.set_progress_sink(None)
    kinds = [(e["event"], e.get("stage"), e.get("state")) for e in got]
    assert kinds[0][0] == "plan" and ("stage", "merge", "done") in kinds and kinds[-1][0] == "result"
    assert got[-1]["output"].endswith("t.tsv") and got[0]["gbif"] is False
    m = feed([P + json.dumps(e) for e in got])
    assert m.result is not None and m.stages[0].state == "skipped"


def test_collect_gbif_layer_reports_each_query(tmp_path, monkeypatch):
    calls = []

    def fake_run(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None, env=None):
        calls.append(taxon)
        out_csv.write_text("species,taxonKey\n")
        return True

    monkeypatch.setattr(plausibility, "_run_gbif_query", fake_run)
    got = []
    plausibility.set_progress_sink(got.append)
    try:
        cfg = plausibility.PlausibilityConfig(bbox=(-140.0, 63.0, -139.0, 64.0), age_years=14000, taxa_groups=["plants"])
        plausibility.collect_gbif_layer(cfg, tmp_path, plausibility.gbif_tier_bboxes(cfg)[1], str(tmp_path / "c"))
    finally:
        plausibility.set_progress_sink(None)
    starts = [e for e in got if e["event"] == "query" and e["state"] == "start"]
    dones = [e for e in got if e["event"] == "query" and e["state"] == "done"]
    assert len(starts) == len(dones) == len(calls) == 3 and starts[-1]["total"] == 3
    assert [e["tier"] for e in starts] == [0, 1, 2] and all(e["ok"] for e in dones)


# ------------------------------------------------------------------ prebuild runner, log tail, run files

def test_prebuild_runner_reports_sites_and_failures(tmp_path, capsys):
    jobs = [type("J", (), {"label": "a", "lat": 1.0, "lon": 2.0, "kwargs": {"age_years": 5}})(),
            type("J", (), {"label": "b", "lat": 3.0, "lon": 4.0, "kwargs": {}})()]
    path = prebuild.write_jobs(str(tmp_path / "j.json"), jobs)

    def builder(lat, lon, **kw):
        if lat == 3.0:
            raise RuntimeError("no network")
        return tmp_path / "x.tsv"

    code = prebuild.main([path], builder=builder)
    err = capsys.readouterr().err.splitlines()
    m = feed([l for l in err if l.startswith(P)])
    assert code == 0 and m.kind == "samples" and m.sample_built == ["a"] and m.sample_failed == [("b", "no network")]


def test_log_tail_handles_partial_lines_and_carriage_returns(tmp_path):
    f = tmp_path / "l.log"
    tail = buildrun.LogTail(str(f))
    assert tail.read_new() == []
    f.write_text("one\ntw")
    assert tail.read_new() == ["one"]
    with open(f, "a") as fh:
        fh.write("o\rthree\n")
    assert tail.read_new() == ["two", "three"]
    with open(f, "a") as fh:
        fh.write("rest")
    assert tail.read_new() == [] and tail.flush() == ["rest"]


def _spec(tmp_path, code):
    return bp.BuildSpec(argv=(sys.executable, "-c", code), log_path=str(tmp_path / "b.log"),
                        state_dir=str(tmp_path / "state"), folder=str(tmp_path))


def test_detached_run_writes_exit_state_and_log(tmp_path):
    import time
    spec = _spec(tmp_path, "import os,sys; sys.stderr.write('hello ' + os.environ['FILLET_PROGRESS_EVENTS'] + '\\n'); sys.exit(3)")
    assert buildrun.start(spec) > 0
    for _ in range(100):
        state, code, _pid = buildrun.exit_state(spec)
        if state != "running" and state != "not-started":
            break
        time.sleep(0.05)
    assert (state, code) == ("failed", 3)
    assert "hello 1" in open(spec.log_path).read()


def test_stop_signals_the_group_and_records_130(tmp_path):
    import signal
    import time
    spec = _spec(tmp_path, "import time; time.sleep(60)")
    buildrun.start(spec)
    for _ in range(100):
        if buildrun.exit_state(spec)[0] == "running":
            break
        time.sleep(0.05)
    assert buildrun.stop(spec, signal.SIGINT).ok
    for _ in range(100):
        state, code, _pid = buildrun.exit_state(spec)
        if state not in ("running", "not-started"):
            break
        time.sleep(0.05)
    # an interrupted python exits 130, or 1 when it handles KeyboardInterrupt itself; the screen relies on its own stop flag
    assert state in ("stopped", "failed") and code in (130, 1)


def test_stop_without_pid_is_refused(tmp_path):
    assert not buildrun.stop(_spec(tmp_path, "pass")).ok


def test_regional_spec_header_command_and_registry(tmp_path):
    site = sitegeo.SiteSpec(name="Lake A", lat=64.06, lon=-139.43, age_years=14000, taxa_groups=("animals", "plants"))
    spec = buildspecs.regional_spec(site, str(tmp_path), python="py", flyguide_found=True)
    assert spec.argv[:5] == ("py", "-m", "fillet.cli", "plausibility", "--verbose") and "--point=64.06,-139.43" in spec.argv
    assert spec.table.endswith("Lake_A.regional_taxa.tsv") and spec.registry_id == "site_Lake_A"
    text = "\n".join(spec.header_lines)
    assert "Site: Lake A" in text and "14,000 years" in text and "GBIF" in text
    assert spec.confirm_lines and "network" in spec.confirm_lines[0]
    off = buildspecs.regional_spec(site, str(tmp_path), flyguide_found=False)
    assert "nothing is fetched" in off.confirm_lines[0]


def test_samples_spec_writes_the_jobs_file(tmp_path):
    jobs = [type("J", (), {"label": "x %d" % i, "lat": float(i), "lon": 1.0, "kwargs": {}})() for i in range(8)]
    spec = buildspecs.samples_spec(jobs, str(tmp_path / "pb"), groups=["animals"])
    assert spec.kind == "samples" and spec.argv[-1].endswith(".jobs.json") and os.path.isfile(spec.argv[-1])
    assert "and 2 more" in spec.header_lines and "8 sites" in spec.confirm_lines[0]
    assert len(json.load(open(spec.argv[-1]))["jobs"]) == 8


def test_second_start_for_a_running_build_is_refused(tmp_path):
    import signal
    import time
    spec = _spec(tmp_path, "import time; time.sleep(60)")
    buildrun.start(spec)
    try:
        for _ in range(100):
            if buildrun.exit_state(spec)[0] == "running":
                break
            time.sleep(0.05)
        pid_before = open(os.path.join(spec.state_dir, "pid")).read()
        with pytest.raises(OSError, match="already running"):
            buildrun.start(spec)
        assert open(os.path.join(spec.state_dir, "pid")).read() == pid_before     # state of the live build untouched
        assert buildrun.exit_state(spec)[0] == "running"
    finally:
        buildrun.stop(spec, signal.SIGTERM)


def test_prebuild_main_restores_the_progress_environment(tmp_path, monkeypatch):
    monkeypatch.delenv("FILLET_PROGRESS_EVENTS", raising=False)
    path = prebuild.write_jobs(str(tmp_path / "j.json"), [])
    prebuild.main([path], builder=lambda *a, **k: None)
    assert "FILLET_PROGRESS_EVENTS" not in os.environ
    monkeypatch.setenv("FILLET_PROGRESS_EVENTS", "0")
    prebuild.main([path], builder=lambda *a, **k: None)
    assert os.environ["FILLET_PROGRESS_EVENTS"] == "0"
