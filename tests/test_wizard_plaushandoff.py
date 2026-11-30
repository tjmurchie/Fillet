"""A plausibility build handed to the terminal: the script, the completion marker, the reopen prompt, --resume parsing.

Nothing here starts a real build or a Fillet run: the script is executed in the foreground with a command that only prints,
and the wizard opener is replaced by a recorder."""
from __future__ import annotations

import io
import json
import os
import subprocess
import sys
from types import SimpleNamespace

import pytest

from fillet.wizard import cli_args, completion, plaushandoff as ph, resume as rs, runner
from fillet.wizard.buildprogress import BuildSpec


def _spec(tmp_path, argv=None, kind="regional"):
    folder = tmp_path / "sites"
    folder.mkdir(exist_ok=True)
    table = folder / "lake.plausibility.tsv"
    return BuildSpec(kind=kind, site_name="lake", argv=tuple(argv or [sys.executable, "-c", "print('building')"]),
                     log_path=str(folder / "plausibility_build_lake.log"), state_dir=str(folder / "lake.build_state"),
                     folder=str(folder), table=str(table), registry_id="lake-plaus", registry_note="note")


def _args(tmp_path, **kw):
    spec = _spec(tmp_path)
    base = dict(state_dir=spec.state_dir, exit_code=0, name="lake", build_kind="regional", folder=spec.folder, table=spec.table,
                registry_id="lake-plaus", registry_note="note", profile="/p/run.fillet_run.toml", resume_draft="/d/wizard",
                resume_page="plausibility", offer_reopen=False)
    base.update(kw)
    return SimpleNamespace(**base)


class TTY(io.StringIO):
    def __init__(self, text="", tty=True):
        super().__init__(text)
        self._tty = tty

    def isatty(self):
        return self._tty


def _finish(tmp_path, *, environ, stdin, offer, wait=lambda s, t: True, built=True, code=0):
    args = _args(tmp_path, offer_reopen=offer, exit_code=code)
    if built:
        os.makedirs(os.path.dirname(args.table), exist_ok=True)
        with open(args.table, "w") as fh:
            fh.write("taxon\tscore\nA\t1\n")
    out, err, opened, registered = io.StringIO(), io.StringIO(), [], []

    def register(path, rid, note):
        registered.append((path, rid, note))
        return 1, "lake-plaus", ""

    rc = ph.finish(args, environ=environ, stdin=stdin, out=out, err=err, register=register,
                   opener=lambda marker: opened.append(marker), wait=wait)
    return rc, out.getvalue(), err.getvalue(), opened, registered, args


# ------------------------------------------------------------------------------------------------ marker

def test_a_finished_build_writes_a_plausibility_marker_with_a_resume_record_and_registers_the_table(tmp_path):
    rc, out, err, opened, registered, args = _finish(tmp_path, environ={}, stdin=TTY(tty=False), offer=False)
    marker = completion.read_marker(args.state_dir)
    assert rc == 0 and marker["kind"] == "plausibility" and marker["status"] == "ok"
    assert marker["output"] == args.table and marker["registered"] == "lake-plaus" and marker["build_kind"] == "regional"
    assert marker["resume"] == {"profile": "/p/run.fillet_run.toml", "draft": "/d/wizard", "page": "plausibility"}
    assert marker["site"]["name"] == "lake" and marker["site"]["taxa"] == 1
    assert marker["built"] == [{"part": "site", "kind": "site_table", "path": args.table}]
    assert registered == [(args.table, "lake-plaus", "note")]
    assert "Plausibility table build 'lake' finished" in completion.marker_text(marker)


def test_the_terminal_line_names_the_resume_command(tmp_path):
    rc, out, err, opened, registered, args = _finish(tmp_path, environ={}, stdin=TTY(tty=False), offer=False)
    marker_file = str(completion.marker_path(args.state_dir))
    assert "Plausibility build complete. Reopen the Fillet setup wizard with: fillet wizard --resume " in out
    assert marker_file in out


def test_a_failed_or_interrupted_build_is_recorded_and_not_registered(tmp_path):
    rc, out, err, opened, registered, args = _finish(tmp_path, environ={"DISPLAY": ":0"}, stdin=TTY("y\n"), offer=True, code=1)
    marker = completion.read_marker(args.state_dir)
    assert marker["status"] == "failed" and registered == [] and opened == []
    assert "did not finish" in out and "Reopen" not in out
    rc, *_rest = _finish(tmp_path, environ={}, stdin=TTY(tty=False), offer=False, code=130)
    assert completion.read_marker(args.state_dir)["status"] == "interrupted"


def test_a_registration_problem_is_only_a_note(tmp_path):
    args = _args(tmp_path)
    os.makedirs(os.path.dirname(args.table), exist_ok=True)
    open(args.table, "w").write("x\n")
    err = io.StringIO()
    rc = ph.finish(args, environ={}, stdin=TTY(tty=False), out=io.StringIO(), err=err,
                   register=lambda *a: (0, None, "the table has no taxa"))
    assert rc == 0 and "was not registered (the table has no taxa)" in err.getvalue()
    assert completion.read_marker(args.state_dir)["site"]["registration_problem"] == "the table has no taxa"


# ------------------------------------------------------------------------------------------------ the reopen prompt

def test_prompt_only_with_the_offer_a_display_and_a_tty():
    on = {"DISPLAY": ":0"}
    assert ph.should_prompt(on, True, True)
    assert ph.should_prompt({"WAYLAND_DISPLAY": "wayland-0"}, True, True)
    assert not ph.should_prompt(on, True, False)          # offer not ticked
    assert not ph.should_prompt({}, True, True)            # no display
    assert not ph.should_prompt({"DISPLAY": "  "}, True, True)
    assert not ph.should_prompt(on, False, True)           # no tty


def test_yes_reopens_and_everything_else_does_not(tmp_path):
    env = {"DISPLAY": ":0"}
    _rc, out, err, opened, *_ = _finish(tmp_path, environ=env, stdin=TTY("y\n"), offer=True)
    assert len(opened) == 1 and opened[0].endswith("completion.json") and "reopen the Fillet setup wizard? [y/N]" in err
    for answer in ("\n", "n\n", "no\n", "maybe\n", ""):
        _rc, _out, _err, opened, *_ = _finish(tmp_path, environ=env, stdin=TTY(answer), offer=True)
        assert opened == [], answer


def test_no_answer_within_the_time_limit_is_no(tmp_path):
    _rc, out, err, opened, *_ = _finish(tmp_path, environ={"DISPLAY": ":0"}, stdin=TTY("y\n"), offer=True,
                                        wait=lambda stream, seconds: False)
    assert opened == [] and "no answer" in err
    seen = []
    ph.ask_reopen(TTY("y\n"), io.StringIO(), wait=lambda s, t: seen.append(t) or True)
    assert seen == [ph.PROMPT_TIMEOUT_S] == [60]


def test_without_a_display_or_a_tty_only_the_command_is_printed_and_nothing_is_asked(tmp_path):
    for env, stdin in (({}, TTY("y\n")), ({"DISPLAY": ":0"}, TTY("y\n", tty=False))):
        waited = []
        _rc, out, err, opened, *_ = _finish(tmp_path, environ=env, stdin=stdin, offer=True,
                                            wait=lambda s, t: waited.append(1) or True)
        assert "fillet wizard --resume" in out and opened == [] and waited == [] and "[y/N]" not in err


def test_the_opener_starts_only_the_wizard_in_resume_mode_never_a_run(monkeypatch):
    calls = []
    monkeypatch.setattr(subprocess, "Popen", lambda argv, **kw: calls.append(list(argv)))
    ph.open_wizard("/x/completion.json")
    assert calls == [[sys.executable, "-m", "fillet.cli", "wizard", "--resume", "/x/completion.json"]]
    source = open(ph.__file__, encoding="utf-8").read()
    assert 'fillet.cli", "run"' not in source and '"batch"' not in source and "launch_%s" not in source


# ------------------------------------------------------------------------------------------------ the script

def test_the_script_is_valid_bash_and_print_mode_starts_nothing(tmp_path):
    spec = _spec(tmp_path)
    script = ph.write_script(spec, python=sys.executable, resume=ph.resume_record("/p.toml", "/d"), offer_reopen=True)
    assert os.access(script, os.X_OK)
    assert subprocess.run(["bash", "-n", script], capture_output=True).returncode == 0
    out = subprocess.run(["bash", script, "--print"], capture_output=True, text=True)
    assert out.returncode == 0 and "building" in out.stdout and not os.path.exists(spec.state_dir)
    text = open(script).read()
    assert "--offer-reopen" in text and "--resume-draft /d" in text and "--profile /p.toml" in text
    assert ph.launch_command(script, "screen").endswith("--screen") and ph.launch_command(script, "terminal").endswith("--foreground")


def test_running_the_script_in_the_foreground_builds_logs_and_writes_the_marker(tmp_path, monkeypatch):
    for var in ("DISPLAY", "WAYLAND_DISPLAY"):
        monkeypatch.delenv(var, raising=False)
    spec = _spec(tmp_path, argv=[sys.executable, "-c",
                                 "import pathlib,sys; pathlib.Path(sys.argv[1]).write_text('taxon\\tscore\\nA\\t1\\n'); print('built')",
                                 str(tmp_path / "sites" / "lake.plausibility.tsv")])
    spec.registry_id = ""                                 # no registry write in this test
    script = ph.write_script(spec, python=sys.executable, resume=ph.resume_record("/p.toml", ""), offer_reopen=False)
    done = subprocess.run(["bash", script, "--foreground"], capture_output=True, text=True, stdin=subprocess.DEVNULL,
                          env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)))
    assert done.returncode == 0, done.stderr
    assert "built" in done.stdout and "Plausibility build complete. Reopen the Fillet setup wizard with: fillet wizard --resume" in done.stdout
    assert "built" in open(spec.log_path).read()
    marker = completion.read_marker(spec.state_dir)
    assert marker["status"] == "ok" and marker["resume"]["profile"] == "/p.toml"
    assert open(os.path.join(spec.state_dir, "exit_code")).read().strip() == "0"
    assert os.path.exists(os.path.join(spec.state_dir, "finished"))


HOSTILE = "Bad ${HOME}$(echo PWNED) `echo X` 'q' \"d\" \nFILLET_COMMAND_END\nmore $x"


def test_hostile_names_are_quoted_everywhere_nothing_is_expanded_or_executed(tmp_path, monkeypatch):
    for var in ("DISPLAY", "WAYLAND_DISPLAY"):
        monkeypatch.delenv(var, raising=False)
    folder = tmp_path / "sites ${HOME}"
    folder.mkdir()
    spec = BuildSpec(kind="regional", site_name=HOSTILE, argv=(sys.executable, "-c", "import sys; print('ARG=' + repr(sys.argv[1]))", HOSTILE),
                     log_path=str(folder / "b.log"), state_dir=str(folder / "s.build_state"), folder=str(folder),
                     table=str(folder / "t ${HOME}.tsv"), registry_id="", registry_note="n $(echo N)")
    profile = str(tmp_path / "x ${y} $(echo P).toml")
    script = ph.write_script(spec, python=sys.executable, resume=ph.resume_record(profile, str(tmp_path / "d ${z}")))
    assert subprocess.run(["bash", "-n", script], capture_output=True).returncode == 0
    printed = subprocess.run(["bash", script, "--print"], capture_output=True, text=True)
    assert printed.returncode == 0 and "FILLET_COMMAND_END\nmore" in printed.stdout and "PWNED" not in printed.stdout.replace("echo PWNED", "")
    done = subprocess.run(["bash", script, "--foreground"], capture_output=True, text=True, stdin=subprocess.DEVNULL,
                          env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)))
    assert done.returncode == 0, done.stderr
    assert repr(HOSTILE) in done.stdout
    assert "PWNED" not in done.stdout.replace("echo PWNED", "") and "PWNED" not in done.stderr.replace("echo PWNED", "")
    marker = completion.read_marker(spec.state_dir)
    assert marker["name"] == HOSTILE and marker["profile"] == profile
    assert marker["site"]["note"] == "n $(echo N)" and marker["folder"] == str(folder)


# ------------------------------------------------------------------------------------------------ --resume

def _marker(tmp_path, **extra):
    sdir = tmp_path / "state"
    marker = {"kind": "plausibility", "status": "ok", "output": "/t/lake.tsv", "build_kind": "regional", "name": "lake",
              "registered": "lake-plaus", "resume": {"profile": "/p.toml", "draft": "/d", "page": "plausibility"}}
    marker.update(extra)
    completion.write_marker(str(sdir), kind="plausibility", status=marker.pop("status"), name="lake", remember=False, extra=marker)
    return sdir


def test_resume_accepts_a_marker_file_a_state_folder_a_draft_folder_and_a_profile(tmp_path):
    sdir = _marker(tmp_path)
    for path in (sdir, sdir / "completion.json"):
        t = rs.parse(str(path))
        assert t.kind == "marker" and t.profile == "/p.toml" and t.draft == "/d" and t.page == "plausibility"
        assert t.table == "/t/lake.tsv" and t.registered_id == "lake-plaus"
        assert t.banner() == "Your plausibility table was built: /t/lake.tsv"
    draft = tmp_path / "draft"
    draft.mkdir()
    (draft / "manifest.json").write_text("{}")
    (draft / "draft.toml").write_text("")
    assert rs.parse(str(draft)).kind == "draft"
    prof = tmp_path / "x.fillet_run.toml"
    prof.write_text("")
    t = rs.parse(str(prof))
    assert t.kind == "profile" and t.profile == str(prof) and t.banner() == ""


def test_resume_reports_bad_paths_and_unfinished_builds(tmp_path):
    for bad in (tmp_path / "nope", tmp_path):
        with pytest.raises(rs.ResumeError):
            rs.parse(str(bad))
    other = tmp_path / "x.txt"
    other.write_text("hello")
    with pytest.raises(rs.ResumeError):
        rs.parse(str(other))
    failed = rs.parse(str(_marker(tmp_path / "f" if (tmp_path / "f").mkdir() is None else tmp_path, status="failed")))
    assert not failed.built_ok and "did not finish" in failed.banner()
    samples = rs.ResumeTarget(kind="marker", path="m", build_kind="samples", status="ok", cache_folder="/c")
    assert "per-sample plausibility tables were built" in samples.banner()


def test_resume_refuses_non_regular_files_and_oversized_markers(tmp_path):
    if os.path.exists("/dev/zero"):
        with pytest.raises(rs.ResumeError):
            rs.parse("/dev/zero")
    fifo = tmp_path / "pipe.json"
    os.mkfifo(str(fifo))
    with pytest.raises(rs.ResumeError):
        rs.parse(str(fifo))
    big = tmp_path / "big.json"
    big.write_text(json.dumps({"kind": "plausibility", "status": "ok", "pad": "x" * (rs.MAX_MARKER_BYTES + 10)}))
    with pytest.raises(rs.ResumeError):
        rs.parse(str(big))
    bigdir = tmp_path / "bigdir"
    bigdir.mkdir()
    (bigdir / completion.MARKER_NAME).write_text(big.read_text())
    with pytest.raises(rs.ResumeError):
        rs.parse(str(bigdir))
    with pytest.raises(rs.ResumeError):
        rs.parse(str(tmp_path / "pipe.toml" if os.mkfifo(str(tmp_path / "pipe.toml")) is None else tmp_path))


def test_the_wizard_parser_has_resume_and_the_runner_refuses_bad_use(tmp_path):
    import argparse
    parser = argparse.ArgumentParser()
    cli_args.add_parsers(parser.add_subparsers(dest="cmd"))
    ns = parser.parse_args(["wizard", "--resume", "/a/b"])
    assert ns.resume == "/a/b" and ns.monitor is None
    err = io.StringIO()
    assert runner.wizard_main(parser.parse_args(["wizard", "--resume", str(tmp_path / "missing")]), err=err) == 2
    assert "--resume" in err.getvalue()
    sdir = _marker(tmp_path)
    err = io.StringIO()
    assert runner.wizard_main(parser.parse_args(["wizard", "--text", "--resume", str(sdir)]), err=err) == 2
    assert "--text" in err.getvalue()


def test_the_finish_cli_writes_the_marker(tmp_path, capsys):
    spec = _spec(tmp_path)
    rc = ph.main(["finish", "--state-dir", spec.state_dir, "--exit-code", "1", "--name", "lake", "--build-kind", "samples",
                  "--folder", spec.folder])
    assert rc == 0 and completion.read_marker(spec.state_dir)["status"] == "failed"
    assert "did not finish" in capsys.readouterr().out
