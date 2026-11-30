"""Launch-readiness checks: every probe is injected, nothing touches the real PATH, memory or network."""
from __future__ import annotations

import builtins
import json

from fillet.wizard import plausmodel, prelaunch, readiness as rd
from fillet.wizard.state import WizardState

GB = 1024 ** 3


def _which(*present):
    return lambda name: ("/usr/bin/" + name) if name in present else None


def _batch(**options):
    state = WizardState(workflow="batch", name="demo")
    for key, value in options.items():
        state.set_option(key.replace("_", "-"), value)
    return state


def _keys(checks, status=None):
    return {c.key for c in checks if status is None or c.status == status}


def _run(state, **kw):
    kw.setdefault("which", _which("fastp", "lastal", "lastdb", "blastdbcmd", "krakenuniq", "screen", "setsid"))
    kw.setdefault("flyguide", lambda: "/opt/FlyGuide")
    kw.setdefault("meminfo", lambda: (256 * GB, 200 * GB))
    kw.setdefault("free_gb", lambda p: 1000.0)
    kw.setdefault("exists", lambda p: False)
    return rd.run_checks(state, method=kw.pop("method", "screen"), **kw)


def test_meminfo_is_read_from_a_proc_style_file(tmp_path):
    path = tmp_path / "meminfo"
    path.write_text("MemTotal:       1000 kB\nMemFree: 5 kB\nMemAvailable:    400 kB\n")
    assert rd.read_meminfo(str(path)) == (1000 * 1024, 400 * 1024)
    assert rd.read_meminfo(str(tmp_path / "missing")) == (None, None)


def test_screening_db_size_uses_the_manifest_then_file_sizes_and_never_opens_a_database_file(tmp_path, monkeypatch):
    folder = tmp_path / "kdb"
    folder.mkdir()
    (folder / "database.kdb").write_bytes(b"x" * 3000)
    (folder / "database.idx").write_bytes(b"y" * 500)
    opened = []
    real_open = builtins.open

    def spy(path, *a, **k):
        opened.append(str(path))
        return real_open(path, *a, **k)

    monkeypatch.setattr(builtins, "open", spy)
    assert rd.screening_db_bytes(str(folder)) == 3500
    (folder / "fillet_manifest.json").write_text(json.dumps({"size_bytes": 12345}))
    assert rd.screening_db_bytes(str(folder)) == 12345
    assert rd.screening_db_bytes(str(tmp_path / "nope")) is None
    assert not [p for p in opened if p.endswith((".kdb", ".idx"))]


def test_screening_database_larger_than_80_percent_of_memory_warns_and_names_the_loading():
    big = rd.check_screening_ram("/db", 300 * GB, 256 * GB, 200 * GB)
    assert big.status == rd.WARN and "--db" in big.detail and "loads" in big.detail and big.fix
    assert "preload" in big.detail                      # states that Fillet adds no preload option
    near = rd.check_screening_ram("/db", int(0.79 * 256 * GB), 256 * GB, 256 * GB)
    assert near.status == rd.OK
    busy = rd.check_screening_ram("/db", 100 * GB, 256 * GB, 50 * GB)
    assert busy.status == rd.WARN and "free right now" in busy.detail
    assert rd.check_screening_ram("/db", None, 256 * GB, 1).status == rd.NOTE
    assert rd.check_screening_ram("/db", GB, None, None).status == rd.NOTE


def test_per_sample_plausibility_without_flyguide_warns_with_a_fix_and_a_network_note():
    state = _batch()
    plausmodel.apply_mode(state, plausmodel.MODE_PER_SAMPLE)
    checks = _run(state, flyguide=lambda: None)
    fly = next(c for c in checks if c.key == "flyguide")
    assert fly.status == rd.WARN and "FLYGUIDE_DIR" in fly.fix and "500 years" in fly.detail
    assert next(c for c in checks if c.key == "network").status == rd.NOTE
    assert next(c for c in _run(state) if c.key == "flyguide").status == rd.OK


def test_no_flyguide_check_when_plausibility_is_regional_or_off():
    for mode in (plausmodel.MODE_REGIONAL, plausmodel.MODE_NONE):
        state = _batch()
        plausmodel.apply_mode(state, mode)
        assert "flyguide" not in _keys(_run(state, flyguide=lambda: None))


def test_blastdbcmd_is_a_blocker_only_when_a_reference_build_from_the_nt_database_is_needed():
    state = _batch(blast_db_dir="/nt")
    checks = _run(state, which=_which("lastal", "lastdb"))
    blocker = next(c for c in checks if c.key == "blastdbcmd")
    assert blocker.status == rd.BLOCKER and "extracts the reference sequences" in blocker.detail and "BLAST+" in blocker.detail
    assert "reuse an existing LAST database" in blocker.fix
    reuse = _run(_batch(blast_db_dir="/nt", last_db_prefix="/x/db"), which=_which("lastal", "lastdb"))
    assert "blastdbcmd" not in _keys(reuse)
    skip = _run(_batch(blast_db_dir="/nt", skip_build_db=True), which=_which("lastal", "lastdb"))
    assert "blastdbcmd" not in _keys(skip)
    assert next(c for c in _run(state) if c.key == "blastdbcmd").status == rd.OK


def test_missing_last_and_screener_programs_block():
    state = _batch(kraken_db="/k")
    checks = _run(state, which=_which(), db_size=lambda p: GB)
    assert {"lastdb", "lastal", "screener"} <= _keys(checks, rd.BLOCKER)


def test_screening_ram_check_runs_for_a_screening_database(tmp_path):
    state = _batch(kraken_db=str(tmp_path))
    checks = _run(state, db_size=lambda p: 300 * GB)
    assert next(c for c in checks if c.key == "screening_ram").status == rd.WARN
    assert rd.counts(checks) == (0, 1)
    assert rd.summary_line(checks).startswith("1 warning")
    assert checks[0].status in (rd.BLOCKER, rd.WARN)              # worst first


def test_disk_space_and_a_previous_run_are_reported(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "old_result").write_text("x")
    state = _batch(outdir=str(out), resume=False)
    checks = _run(state, free_gb=lambda p: 10.0, exists=lambda p: True, listing=lambda p: ["old_result"])
    assert next(c for c in checks if c.key == "disk").status == rd.WARN
    prev = next(c for c in checks if c.key == "previous_run")
    assert prev.status == rd.WARN and "overwritten" in prev.detail
    resumed = _run(_batch(outdir=str(out), resume=True), exists=lambda p: True, listing=lambda p: ["old_result"])
    assert next(c for c in resumed if c.key == "previous_run").status == rd.NOTE
    assert "previous_run" not in _keys(_run(state, exists=lambda p: True, listing=lambda p: []))


def test_launch_method_checks():
    state = _batch()
    no_screen = _run(state, method="screen", which=_which("lastal", "lastdb", "setsid"))
    assert next(c for c in no_screen if c.key == "method").status == rd.WARN
    neither = _run(state, method="screen", which=_which("lastal", "lastdb"))
    assert next(c for c in neither if c.key == "method").status == rd.BLOCKER
    assert next(c for c in _run(state, method="nohup", which=_which("lastal", "lastdb")) if c.key == "method").status == rd.BLOCKER
    assert next(c for c in _run(state, method="terminal", terminal=lambda: None) if c.key == "method").status == rd.BLOCKER
    assert next(c for c in _run(state, method="terminal", terminal=lambda: "xterm") if c.key == "method").status == rd.OK
    assert "method" not in _keys(_run(state, method="foreground"))


def test_database_set_up_and_site_workflows_have_their_own_checks(tmp_path):
    import wizard_golden_support as gold
    from fillet.wizard import pagecore
    state = gold.prepare_databases()
    checks = rd.run_checks(state, folder=str(tmp_path), method="screen", which=_which("screen"), free_gb=lambda p: 1.0)
    assert "network" in _keys(checks) and _keys(checks, rd.BLOCKER)               # no update_blastdb.pl on this fake PATH
    assert any(c.key.startswith("disk_") and c.status == rd.WARN for c in checks)
    site = WizardState()
    pagecore.apply_mode(site, "site", "")
    site.name = "site"
    found = rd.run_checks(site, folder=str(tmp_path), method="screen", which=_which("screen"), flyguide=lambda: None,
                          free_gb=lambda p: 100.0)
    assert next(c for c in found if c.key == "flyguide").status == rd.WARN


def test_a_failing_probe_becomes_a_note_never_an_exception():
    def boom():
        raise RuntimeError("probe")
    checks = rd.run_checks(_batch(kraken_db="/k"), method="foreground", which=_which("lastal", "lastdb", "krakenuniq"),
                           meminfo=boom)
    assert any(c.key == "probe" for c in checks)


def test_reminder_task_names_cover_the_three_task_types():
    assert set(prelaunch.TASKS) == {"run", "database", "plausibility"}
