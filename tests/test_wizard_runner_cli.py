"""`fillet run` and `fillet wizard`: exit codes, printed command, GUI/CLI parity, in-process run path."""
from __future__ import annotations

import io
import os
import sys
import time
import types
from pathlib import Path

import pytest

import wizard_validate_support as S
from fillet import cli
from fillet.wizard import preflight, runner
from fillet.wizard.emit import build_invocation, resolve_thread_percent, shell_command_text
from fillet.wizard.issues import ALL_TIERS
from fillet.wizard.profile import load_profile, save_profile
from fillet.wizard.validate import validate


@pytest.fixture(autouse=True)
def stand_ins(monkeypatch):
    monkeypatch.setattr(preflight, "which", S.fake_which)
    monkeypatch.setattr(preflight, "free_gb", lambda path: 5000.0)
    monkeypatch.setattr(preflight, "host_facts", lambda: S.quiet_host())
    from fillet import manifest, versions
    monkeypatch.setattr(manifest, "get_nt_snapshot_date", lambda d, db_name="nt": "2026-07-20")
    monkeypatch.setattr(versions, "collect_versions", lambda **kw: {"fillet": {"version": "1.0.0"}})
    preflight.clear_cache()
    yield
    preflight.clear_cache()


@pytest.fixture()
def world(tmp_path):
    return S.build_world(tmp_path)


def _save(state, world, name):
    folder = world.root / "profiles"
    folder.mkdir(exist_ok=True)
    path = folder / ("%s.fillet_run.toml" % name)
    save_profile(state, str(path))
    return str(path)


@pytest.fixture()
def profiles(world):
    """Three valid profiles: batch, metagenome, classify."""
    aln = world.root / "aln.tsv"
    aln.write_text("x\n", encoding="utf-8")
    from fillet.wizard.state import WizardState
    classify = WizardState(workflow="classify", name="cls")
    classify.launch = {"python": "/opt/fillet/bin/python", "method": "foreground"}
    for key, value in (("input", [str(aln)]), ("outdir", str(world.outdir)), ("nodes", str(world.nodes))):
        classify.set_option(key, value)
    return {
        "batch": _save(S.batch_state(world, "bat"), world, "bat"),
        "metagenome": _save(S.metagenome_state(world, "single"), world, "single"),
        "classify": _save(classify, world, "cls"),
    }


def call(argv, capsys):
    code = cli.main(argv)
    captured = capsys.readouterr()
    return code, captured.out, captured.err


# ---------------------------------------------------------------------------------- --check

def test_check_valid_profile_exits_zero_and_prints_a_grouped_report(profiles, capsys):
    code, out, err = call(["run", "--profile", profiles["batch"], "--check"], capsys)
    assert code == 0 and err == ""
    assert out.rstrip().endswith("0 error(s), 0 warning(s), 4 note(s)")
    assert "Notes (4)" in out and "SHEET_NO_AGE" in out
    assert "NT_SNAPSHOT_DATE" in out and "VERSIONS_COLLECTED" in out      # the heavy tier runs by default


def test_check_is_fast_on_fixtures_without_the_heavy_tier(profiles, capsys):
    started = time.perf_counter()
    code, out, _err = call(["run", "--profile", profiles["batch"], "--check", "--tiers", "cheap,medium"], capsys)
    assert code == 0 and time.perf_counter() - started < 5.0


def test_check_reports_errors_with_exit_one(world, capsys):
    state = S.batch_state(world, "broken", nodes=str(world.root / "no_nodes.dmp"))
    path = _save(state, world, "broken")
    code, out, _err = call(["run", "--profile", path, "--check"], capsys)
    assert code == 1
    assert "Errors (1)" in out and "DB_NODES_MISSING" in out


def test_strict_turns_warnings_into_exit_two(world, capsys):
    path = _save(S.batch_state(world, "busy", threads=100000), world, "busy")
    code, out, _err = call(["run", "--profile", path, "--check"], capsys)
    assert code == 0 and "THREADS_ABOVE_80PCT" in out
    code, out, _err = call(["run", "--profile", path, "--check", "--strict"], capsys)
    assert code == 2
    code, _out, _err = call(["run", "--profile", path, "--check", "--strict", "--tiers", "cheap"], capsys)
    assert code == 2


def test_strict_does_not_change_a_clean_or_failing_result(profiles, world, capsys):
    assert call(["run", "--profile", profiles["batch"], "--check", "--strict"], capsys)[0] == 0
    path = _save(S.batch_state(world, "broken2", nodes=str(world.root / "no.dmp"), threads=100000), world, "broken2")
    assert call(["run", "--profile", path, "--check", "--strict"], capsys)[0] == 1


def test_bad_tiers_and_missing_profile_file(profiles, world, capsys):
    code, _out, err = call(["run", "--profile", profiles["batch"], "--check", "--tiers", "cheap,sloppy"], capsys)
    assert code == 1 and "--tiers" in err
    code, _out, err = call(["run", "--profile", str(world.root / "none.fillet_run.toml"), "--check"], capsys)
    assert code == 1 and err.startswith("Error:")
    bad = world.root / "bad.fillet_run.toml"
    bad.write_text("[profile\nname=", encoding="utf-8")
    code, _out, err = call(["run", "--profile", str(bad), "--check"], capsys)
    assert code == 1 and "not valid TOML" in err


def test_run_requires_a_profile():
    with pytest.raises(SystemExit) as exc:
        cli.main(["run"])
    assert exc.value.code == 2


# ----------------------------------------------------------------- GUI and CLI report the same

@pytest.mark.parametrize("kind", ["batch", "metagenome", "classify"])
def test_cli_check_prints_exactly_what_the_validation_function_returns(profiles, capsys, kind):
    state = load_profile(profiles[kind])
    report = validate(state, tiers=ALL_TIERS)
    code, out, _err = call(["run", "--profile", profiles[kind], "--check"], capsys)
    printed = out.rstrip("\n")
    assert printed == report.format()
    for line in report.lines():
        assert line in printed
    assert code == (0 if report.ok else 1)


def test_parity_holds_for_a_profile_with_errors_and_warnings(world, capsys):
    rows = S.sheet_rows(world.reads)
    rows[0].update(latitude="95", platform="X")
    S.write_sheet(world.sheet, rows)
    path = _save(S.batch_state(world, "mixed", threads=100000, **{"em-iterations": 0}), world, "mixed")
    state = load_profile(path)
    report = validate(state, tiers=ALL_TIERS)
    code, out, _err = call(["run", "--profile", path, "--check"], capsys)
    assert out.rstrip("\n") == report.format()
    assert report.errors and report.warnings and code == 1


# ------------------------------------------------------------------------- --print-command

@pytest.mark.parametrize("kind", ["batch", "metagenome", "classify"])
def test_print_command_equals_the_emitters_shell_text(profiles, capsys, kind):
    expected = shell_command_text(build_invocation(load_profile(profiles[kind])))
    code, out, err = call(["run", "--profile", profiles[kind], "--print-command"], capsys)
    assert code == 0 and err == ""
    assert out == expected + "\n"
    assert out.startswith("/opt/fillet/bin/python \\\n  -m fillet.cli %s" % kind)


def test_print_command_includes_the_config_file_text(world, capsys):
    state = S.batch_state(world, "withcfg")
    state.set_config("weights", "habitat_prior", 0.2)
    path = _save(state, world, "withcfg")
    code, out, _err = call(["run", "--profile", path, "--print-command"], capsys)
    inv = build_invocation(load_profile(path))
    assert code == 0
    assert out.startswith(shell_command_text(inv))
    assert "# config file: %s" % inv.config_path in out and "habitat_prior = 0.2" in out
    assert "--config" in out


def test_print_command_with_yes_adds_the_flag(profiles, capsys):
    _code, out, _err = call(["run", "--profile", profiles["batch"], "--print-command", "--yes"], capsys)
    assert "--yes" in out
    _code, plain, _err = call(["run", "--profile", profiles["batch"], "--print-command"], capsys)
    assert "--yes" not in plain


def test_print_command_does_not_need_a_valid_profile(world, capsys):
    path = _save(S.batch_state(world, "novalid", nodes=str(world.root / "gone.dmp")), world, "novalid")
    assert call(["run", "--profile", path, "--print-command"], capsys)[0] == 0


def test_print_command_for_unbuildable_profile_is_an_error(world, capsys):
    from fillet.wizard.state import WizardState
    state = WizardState(workflow="prepare-databases", name="empty")
    path = _save(state, world, "empty")
    code, _out, err = call(["run", "--profile", path, "--print-command"], capsys)
    assert code == 1 and err.startswith("Error:")


# --------------------------------------------------------------------------------- --emit

def test_emit_writes_the_generated_files_next_to_the_profile(profiles, world, capsys):
    code, out, _err = call(["run", "--profile", profiles["batch"], "--emit"], capsys)
    assert code == 0
    names = sorted(Path(line).name for line in out.splitlines())
    assert names == ["bat.README.md", "bat.fillet_run.toml", "launch_bat.sh"]
    folder = world.root / "profiles"
    assert (folder / "launch_bat.sh").is_file() and os.access(folder / "launch_bat.sh", os.X_OK)


def test_emit_into_another_folder_and_refusal_on_errors(world, tmp_path, capsys):
    path = _save(S.batch_state(world, "e2"), world, "e2")
    target = tmp_path / "elsewhere"
    code, out, _err = call(["run", "--profile", path, "--emit", "--folder", str(target)], capsys)
    assert code == 0 and (target / "launch_e2.sh").is_file()
    bad = _save(S.batch_state(world, "e3", nodes=str(world.root / "none.dmp")), world, "e3")
    code, out, err = call(["run", "--profile", bad, "--emit", "--folder", str(tmp_path / "nothing")], capsys)
    assert code == 1 and "Not writing files" in err and not (tmp_path / "nothing").exists()


# ----------------------------------------------------------------------- in-process running

def _args(profile_args, *flags):
    return cli.build_parser().parse_args(["run"] + [t for p in profile_args for t in ("--profile", p)] + list(flags))


class Recorder:
    def __init__(self, codes=None):
        self.calls = []
        self.codes = list(codes or [])

    def __call__(self, argv):
        self.calls.append(list(argv))
        return self.codes.pop(0) if self.codes else 0


def test_run_calls_main_with_the_cli_arguments(profiles, capsys):
    rec = Recorder()
    code = runner.run_main(_args([profiles["batch"]]), main=rec)
    assert code == 0 and len(rec.calls) == 1
    argv = rec.calls[0]
    assert argv[0] == "batch" and "--metadata" in argv and "--yes" not in argv
    assert argv == build_invocation(load_profile(profiles["batch"]), force_yes=False).cli_args


def test_run_passes_yes_and_resolves_percent_threads(world, capsys):
    path = _save(S.batch_state(world, "pct", threads="50%"), world, "pct")
    rec = Recorder()
    assert runner.run_main(_args([path], "--yes"), main=rec) == 0
    argv = rec.calls[0]
    assert "--yes" in argv
    assert argv[argv.index("--threads") + 1] == str(resolve_thread_percent(50, os.cpu_count() or 1))
    assert not any("${" in tok for tok in argv)


def test_run_writes_the_config_file_first(world, capsys):
    state = S.batch_state(world, "cfgrun")
    state.set_config("weights", "habitat_prior", 0.2)
    path = _save(state, world, "cfgrun")
    seen = {}

    def fake(argv):
        cfg = argv[argv.index("--config") + 1]
        seen["exists"] = os.path.isfile(cfg)
        seen["text"] = Path(cfg).read_text(encoding="utf-8")
        return 0

    assert runner.run_main(_args([path]), main=fake) == 0
    assert seen["exists"] and "habitat_prior = 0.2" in seen["text"]


def test_run_with_folder_passes_the_config_file_it_wrote(world, tmp_path, capsys):
    state = S.batch_state(world, "folderrun")
    state.set_config("weights", "habitat_prior", 0.2)
    path = _save(state, world, "folderrun")
    elsewhere = tmp_path / "elsewhere"
    seen = {}

    def fake(argv):
        seen["cfg"] = argv[argv.index("--config") + 1]
        return 0

    assert runner.run_main(_args([path], "--folder", str(elsewhere)), main=fake) == 0
    assert seen["cfg"] == str(elsewhere / "folderrun.config.toml")
    assert os.path.isfile(seen["cfg"])
    assert not (world.root / "profiles" / "folderrun.config.toml").exists()


def test_emit_prints_warnings_and_strict_refuses_to_write(world, tmp_path, capsys):
    path = _save(S.batch_state(world, "emitwarn", threads=100000), world, "emitwarn")
    target = tmp_path / "emit_warn_out"
    code, out, _err = call(["run", "--profile", path, "--emit", "--folder", str(target)], capsys)
    assert code == 0 and "warning" in out.lower() and (target / "launch_emitwarn.sh").is_file()
    target2 = tmp_path / "emit_strict_out"
    code, out, err = call(["run", "--profile", path, "--emit", "--strict", "--folder", str(target2)], capsys)
    assert code == 2 and "Not writing files" in err and not target2.exists()


def test_emit_keeps_the_old_defaults_fingerprint_so_the_drift_signal_survives(world, tmp_path, capsys):
    state = S.batch_state(world, "drift")
    state.provenance = {**state.provenance, "defaults_sha256": "0" * 64}
    path = _save(state, world, "drift")
    target = tmp_path / "drift_out"
    code, out, err = call(["run", "--profile", path, "--emit", "--folder", str(target)], capsys)
    assert code == 0 and "DEFAULTS_CHANGED" in out
    assert "fingerprint" in err
    assert load_profile(str(target / "drift.fillet_run.toml")).provenance.get("defaults_sha256") == "0" * 64


def test_run_stops_at_the_first_failing_profile(profiles, capsys):
    rec = Recorder([3])
    code = runner.run_main(_args([profiles["batch"], profiles["metagenome"]]), main=rec)
    assert code == 3 and len(rec.calls) == 1
    out = capsys.readouterr().out
    assert "== %s ==" % profiles["batch"] in out and profiles["metagenome"] not in out


def test_run_runs_every_profile_in_order(profiles):
    rec = Recorder([0, 0, 0])
    assert runner.run_main(_args([profiles["classify"], profiles["batch"], profiles["metagenome"]]), main=rec) == 0
    assert [c[0] for c in rec.calls] == ["classify", "batch", "metagenome"]


def test_run_does_not_start_when_validation_fails_and_stops_the_sequence(world, profiles, capsys):
    bad = _save(S.batch_state(world, "bad", nodes=str(world.root / "none.dmp")), world, "bad")
    rec = Recorder()
    code = runner.run_main(_args([bad, profiles["batch"]]), main=rec)
    assert code == 1 and rec.calls == []
    captured = capsys.readouterr()
    assert "DB_NODES_MISSING" in captured.out and "Not running" in captured.err


def test_run_with_strict_stops_on_warnings(world, capsys):
    path = _save(S.batch_state(world, "warn", threads=100000), world, "warn")
    rec = Recorder()
    assert runner.run_main(_args([path], "--strict"), main=rec) == 2 and rec.calls == []
    assert runner.run_main(_args([path]), main=rec) == 0 and len(rec.calls) == 1


def test_run_turns_a_systemexit_from_main_into_a_code(profiles):
    def fake(argv):
        raise SystemExit(4)
    assert runner.run_main(_args([profiles["batch"]]), main=fake) == 4


def test_run_defaults_to_the_real_cli_main(profiles, monkeypatch):
    rec = Recorder()
    monkeypatch.setattr(cli, "main", rec)
    assert runner.run_main(_args([profiles["metagenome"]])) == 0
    assert rec.calls and rec.calls[0][0] == "metagenome"


def test_prepare_profile_cannot_run_in_process(world, capsys):
    from fillet.wizard.state import WizardState
    state = WizardState(workflow="prepare-databases", name="prep")
    state.launch = {"python": "/opt/fillet/bin/python"}
    state.set_option("prepare.outdir", str(world.root / "db" / "nt"))
    path = _save(state, world, "prep")
    rec = Recorder()
    code = runner.run_main(_args([path]), main=rec)
    assert code == 2 and rec.calls == []
    assert "--emit" in capsys.readouterr().err
    assert call(["run", "--profile", path, "--emit"], capsys)[0] == 0


# ------------------------------------------------------------------------------ wizard command

def test_wizard_without_text_says_the_gui_is_not_in_this_build(monkeypatch, capsys):
    def fake_import(name):
        raise ModuleNotFoundError("No module named %r" % name, name=name)
    monkeypatch.setattr(runner.importlib, "import_module", fake_import)
    code, out, err = call(["wizard"], capsys)
    assert code == 2 and err.strip() == "GUI not available in this build" and out == ""


def test_wizard_suggests_text_mode_when_qt_is_missing(monkeypatch, capsys):
    def fake_import(name):
        raise ModuleNotFoundError("No module named 'PyQt6'", name="PyQt6")
    monkeypatch.setattr(runner.importlib, "import_module", fake_import)
    code, _out, err = call(["wizard"], capsys)
    assert code == 2 and "fillet wizard --text" in err and err.count("\n") == 1


_NO_QT_SCRIPT = (
    "import sys\n"
    "for name in ('qtpy', 'PyQt5', 'PyQt6', 'PySide2', 'PySide6'):\n"
    "    sys.modules[name] = None\n"
    "from fillet import cli\n"
    "sys.exit(cli.main(sys.argv[1:]))\n"
)


@pytest.mark.parametrize("extra", [[], ["some.fillet_run.toml"]])
def test_wizard_without_qt_prints_a_clear_message_and_names_text_mode(extra):
    """A real interpreter where no Qt binding can be imported: exit 2, one clear message on stderr, nothing on stdout."""
    import subprocess
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    src = str(Path(__file__).resolve().parents[1] / "src")
    env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
    done = subprocess.run([sys.executable, "-c", _NO_QT_SCRIPT, "wizard"] + extra, capture_output=True, text=True, env=env, timeout=120)
    assert done.returncode == 2, done.stderr
    assert done.stdout == ""
    assert "optional GUI packages" in done.stderr and "pip install fillet[gui]" in done.stderr
    assert "fillet wizard --text" in done.stderr and done.stderr.count("\n") == 1


def test_wizard_text_mode_needs_no_qt():
    import subprocess
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    src = str(Path(__file__).resolve().parents[1] / "src")
    env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
    done = subprocess.run([sys.executable, "-c", _NO_QT_SCRIPT, "wizard", "--text"], capture_output=True, text=True, env=env,
                          input="", timeout=120)
    assert "optional GUI packages" not in done.stderr and "Traceback" not in done.stderr, done.stderr
    assert done.stdout.strip() != ""


def test_wizard_opens_the_gui_module_when_it_exists(monkeypatch, capsys):
    seen = {}
    module = types.SimpleNamespace(main=lambda profile: seen.setdefault("profile", profile) and 0)
    monkeypatch.setattr(runner.importlib, "import_module", lambda name: module)
    assert call(["wizard", "some.fillet_run.toml"], capsys)[0] == 0
    assert seen["profile"] == "some.fillet_run.toml"


def test_wizard_monitor_opens_the_monitor_window_module_with_the_path(monkeypatch, capsys, tmp_path):
    monkeypatch.setenv("FILLET_LAUNCHED_RUNS", str(tmp_path / "none.json"))
    seen = []
    module = types.SimpleNamespace(main=lambda profile: 0, monitor_main=lambda path: seen.append(path) or 0)
    monkeypatch.setattr(runner.importlib, "import_module", lambda name: module)
    assert call(["wizard", "--monitor", "/runs/x.launch_state"], capsys)[0] == 0
    assert call(["wizard", "--monitor"], capsys)[0] == 0
    assert call(["wizard", "--monitor", "--text"], capsys)[0] == 0         # text report: no window
    assert seen == ["/runs/x.launch_state", None]


def test_wizard_monitor_text_prints_one_report_without_qt(monkeypatch, capsys, tmp_path):
    monkeypatch.setenv("FILLET_LAUNCHED_RUNS", str(tmp_path / "none.json"))
    code, out, _err = call(["wizard", "--monitor", "--text"], capsys)
    assert code == 0 and "No run started from the launch wizard" in out
    code, _out, err = call(["wizard", "--monitor", "--text", str(tmp_path / "missing")], capsys)
    assert code == 2 and "does not exist" in err


def test_parser_lists_the_two_new_commands():
    parser = cli.build_parser()
    choices = next(a.choices for a in parser._actions if a.__class__.__name__ == "_SubParsersAction")
    assert "run" in choices and "wizard" in choices
    ns = parser.parse_args(["wizard", "p.toml", "--text"])
    assert ns.cmd == "wizard" and ns.profile == "p.toml" and ns.text is True


def test_wizard_text_flag_reaches_the_terminal_twin(world, monkeypatch, capsys, tmp_path):
    monkeypatch.chdir(tmp_path)
    answers = iter([])

    def eof(prompt=""):
        raise EOFError
    monkeypatch.setattr("builtins.input", eof)
    code, out, _err = call(["wizard", "--text"], capsys)
    assert code in (0, 1) and "Fillet launch wizard (text version)" in out
