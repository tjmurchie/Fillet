"""Tests of the run console: streaming, stage parsing, Stop and the pid-file verification.

Safety: no screen, nohup, terminal or pipeline process is started. The only child processes are stubs started here with
``sys.executable -c ...`` (each lives at most a few seconds), and the only signals sent go to those stubs: the console
itself signals only the child it started or a process whose command line matches the expected script.
"""
from __future__ import annotations

import os
import signal
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.widgets.run_console import RunConsole  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.wizard import runctl  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

REAL_POPEN = subprocess.Popen


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _only_stub_processes(monkeypatch):
    """The console may start nothing but a ``sys.executable -c`` stub."""
    calls = []

    def guarded(argv, **kw):
        assert argv[0] == sys.executable and argv[1] == "-c", "only a stub process may be started: %r" % (argv,)
        calls.append(list(argv))
        return REAL_POPEN(argv, **kw)
    monkeypatch.setattr(runctl, "popen", guarded)
    monkeypatch.setattr(runctl, "run", lambda *a, **k: pytest.fail("no helper command may run here"))
    return calls


def stub_cmd(code):
    return [sys.executable, "-c", code]


def wait_until(cond, timeout=15.0):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if cond():
            return True
        QTest.qWait(25)
    return cond()


@pytest.fixture
def console():
    c = RunConsole()
    c.confirm = lambda *a: True
    c.show()
    yield c
    if c.is_running():
        c.shutdown(stop_inwindow=True)
        wait_until(lambda: not c.is_running(), 10)
    c.shutdown()
    c.close()


STAGES = (
    "import sys,time\n"
    "print('  STAGE 1/2  ──  Preprocessing', flush=True)\n"
    "print('  ✓  [00:00:01]  STAGE 1/2  ──  Preprocessing', flush=True)\n"
    "print('  STAGE 2/2  ──  Taxonomic screening', flush=True)\n"
    "print('  [██████████████████░░░░░░░░░░░░░░░░░░]   50.0%', flush=True)\n"
    "time.sleep(0.3)\n"
    "print('  ✓  [00:00:02]  STAGE 2/2  ──  Taxonomic screening', flush=True)\n"
    "print('  Pipeline complete  [00:00:03]', flush=True)\n"
)


def test_stub_output_streams_into_the_log_and_the_stage_label_and_bar(console, _only_stub_processes):
    seen = []
    console.progress_changed.connect(lambda label, frac: seen.append((label, round(frac, 3))))
    done = []
    console.finished.connect(done.append)
    assert console.start_inwindow(stub_cmd(STAGES), log_path="/tmp/x/fillet_launch_console.log", outdir="")
    assert console.is_running() and console.mode() == "inwindow" and console.stop_button.isEnabled()
    assert wait_until(lambda: done)
    assert done == [0] and console.exit_code == 0 and not console.is_running() and not console.stop_button.isEnabled()
    text = console.log_text()
    assert "STAGE 1/2  ──  Preprocessing" in text and "Pipeline complete  [00:00:03]" in text
    assert any(label.startswith("Stage 1/2 Preprocessing") for label, _ in seen)
    assert any(abs(frac - 0.75) < 0.01 for _, frac in seen)            # stage 2 of 2 at 50 percent
    assert console.bar.value() == 1000 and console.stage_label.text().startswith("Finished (exit code 0).")
    assert len(_only_stub_processes) == 1


def test_carriage_return_updates_replace_one_line_instead_of_flooding_the_log(console):
    code = ("import sys,time\n"
            "for p in (10, 40, 90):\n"
            "    sys.stdout.write('\\r  [███░░░░░░░]   %d.0%%' % p); sys.stdout.flush(); time.sleep(0.05)\n"
            "sys.stdout.write('\\nfinal line\\n'); sys.stdout.flush()\n")
    assert console.start_inwindow(stub_cmd(code))
    assert wait_until(lambda: console.exit_code is not None)
    lines = [l for l in console.log_text().splitlines() if l]
    assert lines[-1] == "final line" and sum("%" in l for l in lines) <= 1
    assert console.progress.fraction is not None


def test_non_zero_exit_is_reported(console):
    assert console.start_inwindow(stub_cmd("import sys; print('boom'); sys.exit(3)"))
    assert wait_until(lambda: console.exit_code is not None)
    assert console.exit_code == 3 and "exit code 3" in console.stage_label.text() and console.bar.value() != 1000


def test_re_entrancy_guard_refuses_a_second_start_while_running(console, _only_stub_processes):
    assert console.start_inwindow(stub_cmd("import time; time.sleep(1.5)"))
    assert console.start_inwindow(stub_cmd("print('second')")) is False
    assert len(_only_stub_processes) == 1
    assert wait_until(lambda: not console.is_running())
    assert console.start_inwindow(stub_cmd("print('again')")) is True          # allowed once the first run ended
    assert wait_until(lambda: console.exit_code is not None)


def test_stop_sends_sigint_to_the_stub_group_after_confirmation(console):
    assert console.start_inwindow(stub_cmd("import time; print('up', flush=True); time.sleep(8)"))
    assert wait_until(lambda: "up" in console.log_text())
    asked = []
    console.confirm = lambda parent, title, text: (asked.append(title), False)[1]
    assert console.stop() is False and console.is_running() and console.signals_sent == []        # declined: nothing sent
    console.confirm = lambda parent, title, text: (asked.append(title), True)[1]
    assert console.stop() is True and console.signals_sent == [int(signal.SIGINT)]
    assert asked == ["Stop the run?", "Stop the run?"]
    assert wait_until(lambda: console.exit_code is not None, 10)
    assert console.exit_code != 0 and not console.is_running()


def test_the_stop_question_can_be_worded_for_a_database_or_site_chain(console):
    assert console.start_inwindow(stub_cmd("import time; print('up', flush=True); time.sleep(8)"))
    assert wait_until(lambda: "up" in console.log_text())
    texts = []
    console.set_stop_text("The download or build stops now. Finished steps are kept.")
    console.confirm = lambda parent, title, text: (texts.append(text), False)[1]
    assert console.stop() is False
    console.set_stop_text("")
    assert console.stop() is False
    assert texts[0].startswith("The download or build") and "alignment chunks" in texts[1]
    console.confirm = lambda *a: True
    console.stop()
    assert wait_until(lambda: console.exit_code is not None, 10)


def test_stop_when_nothing_runs_does_nothing(console):
    assert console.stop() is False and console.signals_sent == []


def test_second_confirmation_escalates_to_sigterm_only_after_the_wait(console):
    code = ("import signal, time\n"
            "signal.signal(signal.SIGINT, signal.SIG_IGN)\n"
            "print('ready', flush=True)\n"
            "time.sleep(8)\n")
    console.escalate_after_s = 0.4
    assert console.start_inwindow(stub_cmd(code))
    assert wait_until(lambda: "ready" in console.log_text())
    assert console.stop() is True and console.signals_sent == [int(signal.SIGINT)]
    QTest.qWait(100)
    assert console.is_running() and console.stop() is False                      # too early for the firmer stop
    assert "has not ended yet" in console.note.text() and console.signals_sent == [int(signal.SIGINT)]
    assert wait_until(lambda: console.stop_button.text() == "Stop harder", 5)
    assert console.stop() is True and console.signals_sent == [int(signal.SIGINT), int(signal.SIGTERM)]
    assert wait_until(lambda: console.exit_code is not None, 10) and console.exit_code != 0


def test_shutdown_can_stop_the_in_window_child(console):
    assert console.start_inwindow(stub_cmd("import time; time.sleep(8)"))
    console.shutdown(stop_inwindow=True)
    assert console.signals_sent == [int(signal.SIGINT)]
    assert wait_until(lambda: console.exit_code is not None, 10)


# ------------------------------------------------------------------------------------------ background runs (pid file)

@pytest.fixture
def background(tmp_path):
    """A stub standing in for the launch script's process, plus the state folder the script would write."""
    procs = []
    script = str(tmp_path / "launch_run.sh")
    sdir = runctl.state_dir(str(tmp_path), "run")
    os.makedirs(sdir)

    def start(flag="--run", script_arg=None):
        p = REAL_POPEN([sys.executable, "-c", "import time; time.sleep(8)", script_arg or os.path.realpath(script), flag],
                       start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        procs.append(p)
        wait_until(lambda: runctl.read_cmdline(p.pid), 5)
        Path(sdir, "pid").write_text("%d\n" % p.pid)
        Path(sdir, "starttime").write_text("%s\n" % runctl.read_starttime(p.pid))
        Path(sdir, "started").write_text("2026-01-01T00:00:00\n")
        Path(sdir, "exit_code").write_text("running\n")
        return p
    yield script, sdir, start
    for p in procs:
        if p.poll() is None:
            p.kill()
        p.wait()


def _attach(console, tmp_path, script, sdir, mode="screen", outdir=""):
    log = tmp_path / "fillet_launch_console.log"
    log.write_text("old content from an earlier run\n")
    console.attach_run(state_dir=sdir, script=script, mode=mode, log_path=str(log), outdir=outdir)
    return log


def test_attached_run_follows_the_log_from_where_it_was_at_attach_time(console, tmp_path, background):
    script, sdir, start = background
    start()
    log = _attach(console, tmp_path, script, sdir)
    with open(log, "a") as fh:
        fh.write("  STAGE 3/5  ──  LAST alignment (MAF, multi-threaded)\n")
    assert wait_until(lambda: "LAST alignment" in console.log_text(), 5)
    assert "old content" not in console.log_text() and console.stage_label.text().startswith("Stage 3/5")


def test_stop_of_an_attached_run_verifies_the_command_line_then_signals_the_stub(console, tmp_path, background):
    script, sdir, start = background
    p = start()
    _attach(console, tmp_path, script, sdir)
    assert console.is_running()
    assert console.stop() is True and console.signals_sent == [int(signal.SIGINT)]
    assert p.wait(timeout=10) != 0


def test_pid_file_pointing_at_a_different_command_is_refused_and_nothing_is_signalled(console, tmp_path, background):
    script, sdir, start = background
    p = start(script_arg=str(tmp_path / "some_other_script.sh"))       # same pid file, but not this launch script
    _attach(console, tmp_path, script, sdir)
    assert console.stop() is False and console.signals_sent == []
    assert "not this run" in console.note.text()
    assert p.poll() is None                                              # the stub is untouched


def test_wrong_mode_argument_is_refused(console, tmp_path, background):
    script, sdir, start = background
    p = start(flag="--print")
    _attach(console, tmp_path, script, sdir)
    assert console.stop() is False and p.poll() is None


def test_missing_pid_file_is_refused(console, tmp_path, background):
    script, sdir, start = background
    _attach(console, tmp_path, script, sdir)
    assert console.stop() is False and "has not written its process id" in console.note.text()


def test_a_run_that_this_console_did_not_start_cannot_be_stopped(console, tmp_path, background):
    script, sdir, start = background
    p = start()
    assert console.mode() == "idle" and console.stop() is False and console.signals_sent == [] and p.poll() is None


def test_attached_run_ends_when_the_script_writes_the_exit_code_and_offers_the_results(console, tmp_path, background):
    script, sdir, start = background
    outdir = tmp_path / "out"
    (outdir / "Libraries").mkdir(parents=True)
    (outdir / "Libraries" / "libA.fillet").write_text("x")
    start()
    _attach(console, tmp_path, script, sdir, outdir=str(outdir))
    opened = []
    console.results_handler = opened.append
    done = []
    console.finished.connect(done.append)
    Path(sdir, "exit_code").write_text("0\n")
    assert wait_until(lambda: done, 5)
    assert done == [0] and console.mode() == "finished" and console.bar.value() == 1000
    assert console.results_button.isVisibleTo(console) and console.results()[0].endswith("libA.fillet")
    assert console.open_results() is True and opened == [console.results()[0]]


def test_a_stale_exit_code_from_an_earlier_run_does_not_end_the_new_one(console, tmp_path, background):
    script, sdir, start = background
    start()
    stale = Path(sdir, "exit_code")
    stale.write_text("1\n")
    old = time.time() - 3600
    os.utime(stale, (old, old))
    _attach(console, tmp_path, script, sdir)
    QTest.qWait(1300)
    assert console.is_running()


def test_failed_attached_run_shows_the_exit_code_and_no_results(console, tmp_path, background):
    script, sdir, start = background
    start()
    _attach(console, tmp_path, script, sdir, outdir=str(tmp_path / "empty"))
    Path(sdir, "exit_code").write_text("2\n")
    assert wait_until(lambda: console.mode() == "finished", 5)
    assert "exit code 2" in console.stage_label.text() and not console.results_button.isVisibleTo(console)


def test_open_log_folder_is_enabled_only_with_a_log(console, tmp_path):
    assert not console.log_button.isEnabled() and console.open_log_folder() is False
    assert console.start_inwindow(stub_cmd("print('x')"), log_path=str(tmp_path / "c.log"))
    assert console.log_button.isEnabled()
    wait_until(lambda: console.exit_code is not None)


# ------------------------------------------------------------------------------------------ in a window

def test_forced_close_of_the_window_stops_its_own_stub_child(tmp_path):
    win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.restart()
    page = win.pages[KEY_TO_ID["launch"]]
    assert page.console.start_inwindow(stub_cmd("import time; time.sleep(8)"))
    proc = page.console._proc
    assert win.run_in_progress()
    win.close_forced()
    assert wait_until(lambda: proc.poll() is not None, 10) and proc.returncode != 0
