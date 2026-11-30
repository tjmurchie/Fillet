"""Qt-free tests of the run-control helpers: console stage patterns, screen session check, pid-file verification and Stop,
the review facts and the artifact previews.

Safety: no screen, nohup, terminal or pipeline process is ever started. The only child processes are stubs this file
starts itself (``sys.executable -c ...``), and the only signals sent are to those stubs.
"""
from __future__ import annotations

import io
import os
import signal
import subprocess
import sys
import time
from contextlib import redirect_stdout
from pathlib import Path

import pytest

import wizard_golden_support as gold
from fillet.wizard import launch, reviewmodel as rm, runctl
from fillet.wizard.state import WizardState


# ------------------------------------------------------------------------------------------ stage patterns

def _capture(fn) -> str:
    buf = io.StringIO()
    with redirect_stdout(buf):
        fn()
    return buf.getvalue()


def test_patterns_match_the_real_progress_display_output():
    from fillet.progress import PipelineDisplay
    disp = PipelineDisplay(n_stages=5, animate=False)
    started = _capture(lambda: disp.stage_start(3, "LAST alignment (MAF, multi-threaded)"))
    event = runctl.parse_line(started.splitlines()[0])
    assert event.kind == "stage_start" and (event.stage, event.n_stages) == (3, 5) and event.name.startswith("LAST alignment")
    done = _capture(lambda: disp.stage_done(3, "LAST alignment (MAF, multi-threaded)", ["x"]))
    event = runctl.parse_line(done.splitlines()[0])
    assert event.kind == "stage_done" and event.stage == 3 and event.n_stages == 5 and event.elapsed.count(":") == 2
    complete = _capture(lambda: disp.pipeline_done(["1 read"]))
    kinds = [runctl.parse_line(line) for line in complete.splitlines()]
    assert any(e is not None and e.kind == "pipeline_complete" for e in kinds)


def test_progress_bar_line_from_the_real_function_is_parsed():
    from fillet.progress import progress_bar
    event = runctl.parse_line("  " + progress_bar(25, 100) + "  ETA 00:01:00")
    assert event.kind == "bar_percent" and event.percent == pytest.approx(25.0)


def test_batch_lines_are_parsed():
    assert runctl.parse_line("  ┌─ [2/10]  libB").kind == "library_start"
    start = runctl.parse_line("  ┌─ [2/10]  libB")
    assert (start.index, start.total, start.name) == (2, 10, "libB")
    assert runctl.parse_line("  └─ ✓  libB  1234 reads assigned").kind == "library_done"
    assert runctl.parse_line("  └─ ✗  libB  FAILED: boom").kind == "library_failed"
    assert runctl.parse_line("  ✓  [ 1/10]  libA  — already complete").kind == "library_skipped"
    assert runctl.parse_line("\n  [3/10]  libC  — screening ...").kind == "library_screening"
    stage = runctl.parse_line("  [libA] Stage 1: Kraken2 screening ...")
    assert stage.kind == "sample_stage" and stage.stage == 1 and "Kraken2 screening" in stage.name
    footer = runctl.parse_line("  [██████░░░░░░]  4/10  ETA 00:10:00  12.0 samples/hr")
    assert footer.kind == "bar_count" and (footer.index, footer.total) == (4, 10)


def test_unknown_lines_just_stream():
    for line in ("", "loading taxonomy ...", "Traceback (most recent call last):", "  STAGE two  --  nothing"):
        assert runctl.parse_line(line) is None


def test_run_progress_folds_stage_and_percent_into_one_fraction():
    p = runctl.RunProgress()
    p.feed("  STAGE 1/4  ──  Preprocessing")
    assert p.label == "Stage 1/4 Preprocessing" and p.fraction == pytest.approx(0.0)
    p.feed("  ✓  [00:00:10]  STAGE 1/4  ──  Preprocessing")
    assert p.fraction == pytest.approx(0.25)
    p.feed("  STAGE 2/4  ──  Taxonomic screening")
    p.feed("  [██████████████████░░░░░░░░░░░░░░░░░░]   50.0%")
    assert p.fraction == pytest.approx(0.375)
    p.feed("  Pipeline complete  [00:10:00]")
    assert p.finished is False and "complete" in p.label and p.fraction == pytest.approx(0.25 + 0.25 * 1.0)


def test_run_progress_tracks_libraries_and_failures():
    p = runctl.RunProgress()
    p.feed("  ┌─ [1/4]  a")
    assert p.fraction == pytest.approx(0.0)
    p.feed("  └─ ✓  a  done")
    assert p.fraction == pytest.approx(0.25)
    p.feed("  ┌─ [2/4]  b")
    p.feed("  └─ ✗  b  FAILED: x")
    assert p.failed_libraries == ["b"] and p.fraction == pytest.approx(0.5)
    p.feed("  ┌─ [3/4]  c")
    p.feed("  └─ ✓  c  done")
    p.feed("  ┌─ [4/4]  d")
    p.feed("  └─ ✓  d  done")
    assert p.fraction == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------ screen -ls (mocked)

def test_screen_sessions_are_parsed_and_collisions_detected(monkeypatch):
    out = ("There are screens on:\n\t12345.fillet_a\t(11/12/2026 10:00:00 AM)\t(Detached)\n"
           "\t999.other_run\t(Attached)\n2 Sockets in /run/screen/S-x.\n")
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, stdout=out, stderr="")
    monkeypatch.setattr(runctl, "run", fake)
    assert runctl.screen_sessions() == ["fillet_a", "other_run"]
    assert runctl.session_in_use("fillet_a") is True and runctl.session_in_use("fillet_b") is False
    assert calls and all(c == ["screen", "-ls"] for c in calls)


def test_screen_not_installed_is_none(monkeypatch):
    def boom(*a, **k):
        raise FileNotFoundError("screen")
    monkeypatch.setattr(runctl, "run", boom)
    assert runctl.screen_sessions() is None and runctl.session_in_use("x") is None


def test_no_sockets_means_no_sessions(monkeypatch):
    monkeypatch.setattr(runctl, "run", lambda cmd, **k: subprocess.CompletedProcess(cmd, 1, stdout="No Sockets found in /run/screen/S-x.\n", stderr=""))
    assert runctl.screen_sessions() == [] and runctl.session_in_use("x") is False


# ------------------------------------------------------------------------------------------ pid files and Stop (stub children only)

STUB_CODE = "import time; time.sleep(8)"


@pytest.fixture
def stub(tmp_path):
    """A child process the test started itself, standing in for a launch script's process."""
    procs = []

    def start(script="/stub/launch_stub.sh", mode="--run", new_session=True):
        p = subprocess.Popen([sys.executable, "-c", STUB_CODE, script, mode], start_new_session=new_session,
                             stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        procs.append(p)
        for _ in range(100):                    # wait until /proc shows the command line
            if runctl.read_cmdline(p.pid):
                break
            time.sleep(0.01)
        return p
    yield start
    for p in procs:
        if p.poll() is None:
            p.kill()                            # the stub this test started, nothing else
        p.wait()


def test_verify_pid_requires_every_expected_argument(stub):
    p = stub()
    assert runctl.verify_pid(p.pid, ["/stub/launch_stub.sh", "--run"]) == (True, "")
    ok, why = runctl.verify_pid(p.pid, ["/stub/other.sh", "--run"])
    assert not ok and "lacks /stub/other.sh" in why
    ok, why = runctl.verify_pid(p.pid, ["/stub/launch_stub.sh", "--foreground"])
    assert not ok


def test_verify_pid_of_a_missing_process():
    ok, why = runctl.verify_pid(2 ** 22 + 12345, ["x"])
    assert not ok and "does not exist" in why


def test_stop_run_refuses_a_mismatched_command_line_and_sends_nothing(stub):
    p = stub()
    sent = []
    result = runctl.stop_run(p.pid, ["/stub/not_this_script.sh", "--run"], sender=lambda *a: sent.append(a),
                             group_sender=lambda *a: sent.append(a))
    assert not result.ok and "not this run" in result.message and sent == []
    assert p.poll() is None                     # still alive


def test_stop_run_signals_the_verified_stub_group(stub):
    p = stub()
    result = runctl.stop_run(p.pid, ["/stub/launch_stub.sh", "--run"], signal.SIGINT)
    assert result.ok and "process group" in result.message
    assert p.wait(timeout=10) != 0              # KeyboardInterrupt in the stub


def test_stop_run_without_its_own_group_signals_the_process_and_children_only(stub):
    p = stub(new_session=False)                 # shares the group of this test process: a group signal would be wrong
    sent = []
    result = runctl.stop_run(p.pid, ["/stub/launch_stub.sh", "--run"], signal.SIGTERM, sender=lambda pid, sig: sent.append((pid, sig)),
                             group_sender=lambda *a: pytest.fail("a group signal must not be sent"))
    assert result.ok and sent[0] == (p.pid, int(signal.SIGTERM))
    assert all(pid == p.pid or pid != os.getpid() for pid, _ in sent)


def test_state_dir_pid_file_and_expected_arguments(tmp_path):
    d = runctl.state_dir(str(tmp_path), "run1")
    assert d.endswith("run1.launch_state")
    os.makedirs(d)
    assert runctl.read_pid(d) is None
    Path(d, "pid").write_text("4242\n")
    assert runctl.read_pid(d) == 4242
    Path(d, "pid").write_text("junk")
    assert runctl.read_pid(d) is None
    script = str(tmp_path / "launch_run1.sh")
    assert runctl.expected_for_script(script, "screen") == [os.path.realpath(script), "--run"]
    assert runctl.expected_for_script(script, "foreground") == [os.path.abspath(script), "--foreground"]
    assert runctl.script_path_for(str(tmp_path), "run1", "batch").endswith("launch_run1.sh")
    assert runctl.script_path_for(str(tmp_path), "db", "prepare-databases").endswith("prepare_databases_db.sh")


def test_the_launch_script_writes_the_files_the_protocol_reads(tmp_path):
    state = gold.batch_minimal()
    folder = str(tmp_path / "f")
    written = launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    script = next(p for p in written if p.name.startswith("launch_")).read_text()
    assert 'echo "$$" > "${STATE_DIR}/pid"' in script and 'STATE_DIR="${FOLDER}/${NAME}.launch_state"' in script
    assert 'screen -dmS "${SESSION}" bash "${SCRIPT}" --run' in script and "--foreground) MODE=foreground" in script
    assert runctl.state_dir(folder, state.name).endswith("%s.launch_state" % state.name)


def test_monitor_commands_and_text_helpers(tmp_path):
    cmds = runctl.monitor_commands("fillet_x", "/o/fillet_launch_console.log", "/o", "batch", uses_screen=True)
    assert cmds == ["screen -r fillet_x", "tail -f /o/fillet_launch_console.log", "fillet batch-status --outdir /o"]
    assert runctl.monitor_commands("s", "/l", "/o", "metagenome", uses_screen=False) == ["tail -f /l"]
    log = tmp_path / "c.log"
    assert runctl.head_text(str(log)) == "" and runctl.tail_text(str(log)) == ""
    log.write_text("\n".join("line %d" % i for i in range(30)))
    assert runctl.head_text(str(log), lines=3) == "line 0\nline 1\nline 2"
    assert runctl.tail_text(str(log), lines=2) == "line 28\nline 29"


def test_find_results_looks_for_viewer_files(tmp_path):
    assert runctl.find_results(str(tmp_path / "none")) == []
    (tmp_path / "Libraries").mkdir()
    (tmp_path / "Libraries" / "libA.fillet").write_text("x")
    (tmp_path / "Batched-Compare").mkdir()
    (tmp_path / "Batched-Compare" / "batch.fltcomp").write_text("x")
    found = runctl.find_results(str(tmp_path))
    assert found[0].endswith("batch.fltcomp") and any(f.endswith("libA.fillet") for f in found)


# ------------------------------------------------------------------------------------------ previews equal the saved files

@pytest.mark.parametrize("scenario", ["batch_minimal", "batch_v1_patagonia", "metagenome_pe_fastq", "classify_tabular", "prepare_databases"])
def test_rendered_artifacts_equal_the_files_write_artifacts_writes(tmp_path, scenario):
    state = getattr(gold, scenario)()
    folder = str(tmp_path / "out")
    texts = launch.render_artifacts(state, folder, now=gold.FIXED_NOW)
    snapshot = repr((state.created, state.modified, state.profile_path))
    assert repr((state.created, state.modified, state.profile_path)) == snapshot       # the state was not changed
    assert not os.path.exists(folder)                                                  # nothing was written
    written = launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    assert sorted(texts) == sorted(p.name for p in written)
    for path in written:
        assert path.read_text(encoding="utf-8") == texts[path.name], path.name


def test_render_artifacts_refuses_the_output_folder_like_write_artifacts(tmp_path):
    state = gold.metagenome_pe_fastq()
    state.options["outdir"] = str(tmp_path / "res")
    with pytest.raises(launch.EmitError):
        launch.render_artifacts(state, str(tmp_path / "res" / "inside"))


# ------------------------------------------------------------------------------------------ review model

def test_summary_names_the_database_choice_with_ids_and_snapshot_dates():
    state = gold.batch_v1_patagonia()
    state.provenance["db_choice"] = {"nt_id": "nt-2026-07-20", "nt_snapshot_date": "2026-07-20", "taxonomy_id": "tax-2026-06-11",
                                     "taxonomy_date": "2026-06-11", "kraken_id": "kraken-NT2026-07-20",
                                     "kraken_nt_snapshot_date": "2026-07-20", "kraken_taxonomy_date": "2026-06-11"}
    lines = rm.summary_lines(state)
    text = "\n".join(lines)
    assert lines[0].startswith("fillet batch")
    assert "NT database nt-2026-07-20 (snapshot 2026-07-20)" in text and "Taxonomy tax-2026-06-11 (dated 2026-06-11)" in text
    assert "Kraken database kraken-NT2026-07-20 (built from NT 2026-07-20, taxonomy 2026-06-11)" in text
    assert "Threads: 48 (explicit)" in text and "Output: /work/fillet_runs/FinalV1/runs/Patagonia" in text


def test_summary_without_a_registry_choice_lists_the_paths():
    text = "\n".join(rm.summary_lines(gold.metagenome_pe_fastq()))
    assert "fillet metagenome" in text and "NT BLAST database" in text and "60% of this computer's CPUs" in text


def test_changed_rows_carry_the_catalogue_reason():
    rows = rm.changed_rows(gold.batch_v1_patagonia())
    by = {r.option_id: r for r in rows}
    assert "track-dropped-reads" in by and by["track-dropped-reads"].value in ("on", "True", "yes")
    assert all(r.reason for r in rows if not r.option_id.startswith("config."))
    assert "reason:" in rm.changed_text(by["track-dropped-reads"])
    cfg = [r for r in rm.changed_rows(gold.metagenome_pe_fastq()) if r.option_id.startswith("config.")]
    assert cfg and "settings file" in cfg[0].reason


def test_disk_and_input_facts_count_files_and_state_the_runtime_gap(tmp_path):
    r1 = tmp_path / "a_R1.fastq.gz"
    r1.write_bytes(b"x" * 2500)
    state = WizardState(workflow="metagenome", name="m")
    state.options.update({"sample-id": "m", "fastq-r1": str(r1), "fastq-r2": str(tmp_path / "gone_R2.fastq.gz"), "outdir": str(tmp_path / "out")})
    facts = rm.disk_and_input_facts(state)
    assert facts["input_files"] == 1 and facts["missing"] == 1 and facts["input_bytes"] == 2500 and facts["free_bytes"] > 0
    assert "inputs 2.5 KB in 1 file (1 not found)" in facts["text"] and facts["text"].endswith("Runtime estimate: not available yet.")


def test_batch_input_facts_read_the_sheet_columns(tmp_path):
    f = tmp_path / "x_R1.fq.gz"
    f.write_bytes(b"y" * 1000)
    sheet = tmp_path / "s.tsv"
    sheet.write_text("Library ID\tr1_path\tR2 Path\nlib\t%s\t\n" % f)
    state = WizardState(workflow="batch", name="b")
    state.options.update({"metadata": str(sheet), "outdir": str(tmp_path / "o")})
    assert rm.input_paths(state) == [str(f)]
    assert rm.sheet_library_count(state) == 1
    assert "1 library" in rm.summary_lines(state)[0]
    assert rm.disk_and_input_facts(state)["input_bytes"] == 1000


def test_human_bytes():
    assert rm.human_bytes(0) == "0 B" and rm.human_bytes(1500) == "1.5 KB" and rm.human_bytes(2.1e15) == "2.1 PB"


# ------------------------------------------------------------------------- prepare-chain progress patterns

def test_prepare_script_and_tool_lines_are_recognised():
    p = runctl.parse_line
    e = p("[run ] Step 2: download the NT BLAST database")
    assert (e.kind, e.name) == ("prepare_step", "Step 2: download the NT BLAST database")
    e = p("[skip] Step 1: download the NCBI taxonomy: already present")
    assert (e.kind, e.name) == ("prepare_skip", "Step 1: download the NCBI taxonomy")
    e = p("[FAIL] Step 3: build the NT accession index; the chain stops here. Fix the problem and run this script again: finished steps are skipped.")
    assert (e.kind, e.name) == ("prepare_fail", "Step 3: build the NT accession index")
    e = p("[1/3] Downloading NT via update_blastdb.pl -- this streams update_blastdb.pl's own progress")
    assert (e.kind, e.index, e.total, e.name) == ("prepare_substep", 1, 3, "Downloading NT via update_blastdb.pl")
    e = p("[2/3] Building NT accession index ...")
    assert (e.kind, e.index, e.total, e.name) == ("prepare_substep", 2, 3, "Building NT accession index")
    e = p("Real NT snapshot date (from BLAST DB metadata): 2026-06-11")
    assert (e.kind, e.date) == ("nt_snapshot_date", "2026-06-11")
    assert p("Next step: build the KrakenUniq screening database").kind == "prepare_next"
    for text in ("[run ]", "some [run ] text", "Real NT snapshot date: unresolved (see the NOTE above)"):
        assert p(text) is None


def test_existing_pattern_lines_still_win_over_the_numbered_substep_pattern():
    assert runctl.parse_line("  [3/10]  libA  — screening ...").kind == "library_screening"
    assert runctl.parse_line("✓  [ 2/10]  libA  — already complete").kind == "library_skipped"
    assert runctl.parse_line("┌─ [1/10]  libA").kind == "library_start"
    assert runctl.parse_line("[libA] Stage 2: LAST alignment ...").kind == "sample_stage"


def test_prepare_progress_is_determinate_when_the_step_count_is_known():
    prog = runctl.RunProgress(prepare_steps=4)
    prog.feed("[skip] Step 1: download the NCBI taxonomy: already present")
    assert prog.fraction == pytest.approx(0.25) and prog.label.startswith("Step already done")
    prog.feed("[run ] Step 2: download the NT BLAST database")
    assert prog.fraction == pytest.approx(0.25) and prog.label == "Step: Step 2: download the NT BLAST database"
    prog.feed("[2/4] Downloading ...")
    assert prog.fraction == pytest.approx(0.25 + 0.25 * 0.25)
    prog.feed("Real NT snapshot date (from BLAST DB metadata): 2026-06-11")
    assert prog.nt_snapshot_date == "2026-06-11"
    prog.feed("[run ] Step 3: build the NT accession index")
    assert prog.fraction == pytest.approx(0.5)
    prog.feed("[FAIL] Step 3: build the NT accession index; the chain stops here.")
    assert prog.label.startswith("Step failed") and prog.fraction == pytest.approx(0.5)


def test_prepare_progress_is_indeterminate_without_a_step_count():
    prog = runctl.RunProgress()
    assert not prog.indeterminate
    prog.feed("[run ] Step 2: download the NT BLAST database")
    assert prog.fraction is None and prog.indeterminate and prog.label.startswith("Step:")
    prog.feed("[3/3] Verifying BLAST DB integrity ...")
    assert prog.fraction is None


def test_pipeline_progress_is_unchanged_by_the_prepare_fields():
    prog = runctl.RunProgress(prepare_steps=3)
    prog.feed("STAGE 2/4  ──  Alignment")
    assert prog.fraction == pytest.approx(0.25) and not prog.indeterminate
