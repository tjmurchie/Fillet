"""Qt-free tests of the Compute page logic: thread intents and the argv they produce, host line, output folder facts."""
from __future__ import annotations

import pytest

from fillet.wizard import computemodel as cm
from fillet.wizard.emit import THREADS_PLACEHOLDER, build_invocation
from fillet.wizard.state import WizardState


@pytest.fixture()
def state():
    return WizardState(workflow="batch", name="t")


def argv_of(state):
    inv = build_invocation(state, folder="/tmp/p7_out")
    return [tok for group in inv.groups for tok in group]


def test_intents_for_each_choice():
    assert cm.make_intent("auto") == "auto"
    assert cm.make_intent("percent", 60) == "60%"
    assert cm.make_intent("exact", exact=48) == 48
    with pytest.raises(ValueError):
        cm.make_intent("percent", 0)
    with pytest.raises(ValueError):
        cm.make_intent("percent", 101)
    with pytest.raises(ValueError):
        cm.make_intent("exact", exact=0)
    with pytest.raises(ValueError):
        cm.make_intent("most")


def test_kind_and_numbers_round_trip():
    assert cm.kind_of("auto") == cm.KIND_AUTO and cm.kind_of("75%") == cm.KIND_PERCENT and cm.kind_of(8) == cm.KIND_EXACT
    assert cm.percent_of("75%") == 75 and cm.percent_of("auto") == cm.DEFAULT_PERCENT
    assert cm.exact_of(8, 1) == 8 and cm.exact_of("auto", 12) == 12


def test_resolution_rules():
    assert cm.auto_threads(128) == 102 and cm.auto_threads(2) == 4
    assert cm.percent_threads(60, 128) == 76 and cm.percent_threads(1, 16) == 4        # never below four
    assert cm.resolved("auto", 128) == 102 and cm.resolved("50%", 64) == 32 and cm.resolved(48, 8) == 48


def test_auto_matches_the_command_line_default():
    from fillet import cli
    import os
    assert cm.auto_threads(os.cpu_count() or 4) == cli._DEFAULT_THREADS


def test_intents_produce_the_documented_argv(state):
    assert "--threads" not in argv_of(state)                       # auto: no flag
    state.set_option("threads", cm.make_intent("percent", 60))
    argv = argv_of(state)
    assert argv[argv.index("--threads") + 1] == THREADS_PLACEHOLDER
    state.set_option("threads", cm.make_intent("exact", exact=48))
    argv = argv_of(state)
    assert argv[argv.index("--threads") + 1] == "48"
    state.set_option("threads", cm.make_intent("auto"))
    assert "--threads" not in argv_of(state) and "threads" not in state.options


def test_host_line_text():
    info = cm.HostInfo(128, 37.2, 72.4)
    assert cm.host_line(info) == "This computer: 128 CPUs, load 37 now, 72 GB RAM free; automatic = 102 threads"
    assert cm.host_line(info, "60%").endswith("60% = 76 threads")
    assert cm.host_line(info, 48).endswith("48 threads")
    assert cm.host_line(cm.HostInfo(8, None, None)) == "This computer: 8 CPUs; automatic = 6 threads"


def test_host_info_is_sane():
    info = cm.host_info()
    assert info.cpus >= 1
    assert info.load is None or info.load >= 0
    assert info.free_ram_gb is None or info.free_ram_gb > 0


def test_advice():
    info = cm.HostInfo(100, 90.0, 50.0)
    assert cm.advice("auto", info) == []
    out = cm.advice(95, info)
    assert any("80%" in t for t in out) and any("idle" in t for t in out)
    assert cm.advice(4, cm.HostInfo(100, 10.0, 50.0)) == []
    assert cm.advice("50%", cm.HostInfo(100, None, None)) == []
    busy = cm.advice(50, cm.HostInfo(100, 80.0, 50.0))
    assert busy and all("80%" not in t for t in busy)


def test_threads_summary(state):
    assert cm.threads_summary(state) == "automatic threads (80% of the CPUs of the computer that runs the job), 1 chunk at a time, 1 EM pass"
    state.set_option("threads", "60%")
    state.set_option("parallel-chunks", 3)
    state.set_option("em-iterations", 2)
    assert cm.threads_summary(state) == "60% of the CPUs, 3 chunks at a time, 2 EM passes"


def test_outdir_facts(tmp_path):
    assert cm.outdir_facts("").level == "empty"
    assert cm.outdir_facts("{name}/out").level == "info"
    new = cm.outdir_facts(str(tmp_path / "fresh" / "run"))
    assert new.level == "info" and "create" in new.text
    folder = tmp_path / "used"
    folder.mkdir()
    assert cm.outdir_facts(str(folder)).text == "The folder is empty."
    (folder / "a.txt").write_text("x")
    resumed = cm.outdir_facts(str(folder), resume=True)
    assert resumed.level == "info" and "resume where it stopped" in resumed.text and "1 item." in resumed.text
    assert cm.outdir_facts(str(folder), resume=False).level == "warning"
    (tmp_path / "afile").write_text("x")
    assert cm.outdir_facts(str(tmp_path / "afile")).level == "error"


def test_suggested_log_path_expands_against_the_output_folder(state):
    assert cm.suggested_log_path("batch") == "{outdir}/fillet_batch.log"
    state.set_option("outdir", "/data/out")
    state.set_option("log-file", cm.suggested_log_path("batch"))
    argv = argv_of(state)
    assert argv[argv.index("--log-file") + 1] == "/data/out/fillet_batch.log"
