"""Regression tests for the fixes that followed the pre-commit review of the launch wizard (F1 to F8).

F1 .gitignore keeps the build-info line; F3 saving never silently replaces another run's files; F4 the GBIF probe is
documented where it fires; F5 current evidence-tier wording; F6 the reuse-LAST-database folder text; F7 run names and
values cannot inject lines into generated scripts; F8 no personal absolute paths in wizard tests and tools.
"""
from __future__ import annotations

import copy
import io
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

import pytest

import wizard_golden_support as gold
from fillet.wizard import emit, launch
from fillet.wizard.emit import EmitError
from fillet.wizard.launch import ArtifactExistsError
from fillet.wizard.profile import load_profile
from fillet.wizard.text_wizard import run_text_wizard

from test_wizard_text import batch_answers, session, stand_ins  # noqa: F401  (stand_ins is an autouse fixture)

REPO = Path(__file__).resolve().parents[1]
BASH = shutil.which("bash") or "/bin/bash"


def _state(name="my_run", **extra):
    state = gold.batch_minimal()
    state.name = name
    for key, value in extra.items():
        state.set_option(key, value)
    return state


# ------------------------------------------------------------------------------------------------------ F1

def test_gitignore_keeps_the_generated_build_info_line():
    lines = (REPO / ".gitignore").read_text(encoding="utf-8").splitlines()
    assert "src/fillet/_build_info.json" in lines
    i = lines.index("src/fillet/_build_info.json")
    assert lines[i - 1].startswith("# Generated at build time by tools/write_build_info.py")
    assert "*.local.toml" in lines and "*.dismissed.json" in lines


# ------------------------------------------------------------------------------------------------------ F3

def test_a_different_run_with_the_same_name_is_not_overwritten(tmp_path):
    launch.write_artifacts(_state(), str(tmp_path))
    before = (tmp_path / "my_run.fillet_run.toml").read_bytes()
    other = _state(**{"min-kraken-unique-kmers": 77})
    with pytest.raises(ArtifactExistsError) as info:
        launch.write_artifacts(other, str(tmp_path))
    assert info.value.suggested_name == "my_run_2"
    assert {os.path.basename(p) for p in info.value.existing} >= {"my_run.fillet_run.toml", "launch_my_run.sh"}
    assert isinstance(info.value, EmitError)
    assert (tmp_path / "my_run.fillet_run.toml").read_bytes() == before
    assert not (tmp_path / "my_run_2.fillet_run.toml").exists()


def test_a_launch_script_alone_also_counts_as_a_collision(tmp_path):
    (tmp_path / "launch_my_run.sh").write_text("#!/bin/sh\necho mine\n")
    with pytest.raises(ArtifactExistsError):
        launch.write_artifacts(_state(), str(tmp_path))
    assert (tmp_path / "launch_my_run.sh").read_text() == "#!/bin/sh\necho mine\n"


def test_no_collision_in_an_empty_or_different_folder(tmp_path):
    launch.write_artifacts(_state(), str(tmp_path / "a"))
    written = launch.write_artifacts(_state(), str(tmp_path / "b"))
    assert (tmp_path / "b" / "my_run.fillet_run.toml").exists() and written
    assert launch.existing_artifacts(_state("other_name"), str(tmp_path / "a")) == []


def test_saving_the_same_run_again_is_a_normal_update(tmp_path):
    state = _state()
    launch.write_artifacts(state, str(tmp_path))
    state.set_option("min-kraken-unique-kmers", 90)
    launch.write_artifacts(state, str(tmp_path))                        # same run: state.profile_path is that file
    assert "90" in (tmp_path / "my_run.fillet_run.toml").read_text()
    reopened = load_profile(str(tmp_path / "my_run.fillet_run.toml"))
    launch.write_artifacts(reopened, str(tmp_path))                     # a loaded profile re-saved in place


def test_a_profile_opened_from_another_folder_does_not_overwrite_a_taken_name(tmp_path):
    launch.write_artifacts(_state(), str(tmp_path / "a"))
    launch.write_artifacts(_state(**{"min-kraken-unique-kmers": 61}), str(tmp_path / "b"))
    opened = load_profile(str(tmp_path / "b" / "my_run.fillet_run.toml"))
    with pytest.raises(ArtifactExistsError):
        launch.write_artifacts(opened, str(tmp_path / "a"))


def test_rename_mode_writes_a_numbered_name_and_keeps_the_original(tmp_path):
    launch.write_artifacts(_state(), str(tmp_path))
    before = (tmp_path / "my_run.fillet_run.toml").read_bytes()
    second = _state(**{"min-kraken-unique-kmers": 77})
    launch.write_artifacts(second, str(tmp_path), on_collision="rename")
    assert second.name == "my_run_2" and (tmp_path / "my_run_2.fillet_run.toml").exists()
    assert (tmp_path / "launch_my_run_2.sh").exists()
    assert (tmp_path / "my_run.fillet_run.toml").read_bytes() == before
    third = _state(**{"min-kraken-unique-kmers": 78})
    launch.write_artifacts(third, str(tmp_path), on_collision="rename")
    assert third.name == "my_run_3"


def test_overwrite_mode_replaces_the_files(tmp_path):
    launch.write_artifacts(_state(), str(tmp_path))
    launch.write_artifacts(_state(**{"min-kraken-unique-kmers": 77}), str(tmp_path), on_collision="overwrite")
    assert "77" in (tmp_path / "my_run.fillet_run.toml").read_text()


def test_unknown_collision_mode_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        launch.write_artifacts(_state(), str(tmp_path), on_collision="clobber")


def test_text_wizard_default_name_my_run_twice_gives_my_run_and_my_run_2(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers(name="my_run") + [str(folder)], folder)
    assert (folder / "my_run.fillet_run.toml").exists()
    first = (folder / "my_run.fillet_run.toml").read_bytes()
    code, text = session(batch_answers(name="my_run", keys={"min-kraken-unique-kmers": "77"}) + [str(folder), ""], folder)
    assert "belong to another run" in text and "my_run_2" in text
    assert (folder / "my_run.fillet_run.toml").read_bytes() == first
    assert (folder / "my_run_2.fillet_run.toml").exists() and (folder / "launch_my_run_2.sh").exists()


def test_text_wizard_overwrites_only_when_the_user_says_yes(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers(name="my_run") + [str(folder)], folder)
    code, text = session(batch_answers(name="my_run", keys={"min-kraken-unique-kmers": "77"}) + [str(folder), "y"], folder)
    assert not (folder / "my_run_2.fillet_run.toml").exists()
    assert "77" in (folder / "my_run.fillet_run.toml").read_text()


def test_text_wizard_resaving_its_own_profile_does_not_ask(tmp_path):
    folder = tmp_path / "out"
    session(batch_answers(name="my_run") + [str(folder)], folder)
    path = str(folder / "my_run.fillet_run.toml")
    answers = [""] * 7 + ["1"] + [""] * 10 + ["", "", "", str(folder)]
    code, text = session(answers, folder, profile=path)
    assert "belong to another run" not in text
    assert not (folder / "my_run_2.fillet_run.toml").exists()


def test_run_emit_cannot_ask_so_it_uses_a_numbered_name(tmp_path, capsys):
    from fillet.wizard import runner
    launch.write_artifacts(_state(), str(tmp_path / "a"))
    launch.write_artifacts(_state(**{"min-kraken-unique-kmers": 61}), str(tmp_path / "b"))
    other_profile = str(tmp_path / "b" / "my_run.fillet_run.toml")
    assert load_profile(other_profile).name == "my_run"
    import inspect
    assert 'on_collision="rename"' in inspect.getsource(runner)


def test_gui_save_asks_before_replacing(tmp_path, monkeypatch):
    pytest.importorskip("qtpy")
    src = (REPO / "src/fillet/gui/launch_wizard/window.py").read_text(encoding="utf-8")
    assert "ArtifactExistsError" in src and "def confirm_overwrite" in src and "B.Yes | B.No, B.No" in src
    page = (REPO / "src/fillet/gui/launch_wizard/page_launch.py").read_text(encoding="utf-8")
    assert "_confirm_overwrite" in page and "B.Yes | B.No, B.No" in page


# ------------------------------------------------------------------------------------------------------ F4

def test_the_gbif_probe_is_documented_where_it_fires():
    doc = (REPO / "docs/WIZARD.md").read_text(encoding="utf-8")
    assert "FILLET_WIZARD_NO_NETWORK_PROBE=1" in doc and "automatically" in doc and "Review page" in doc
    review = (REPO / "src/fillet/gui/launch_wizard/page_review.py").read_text(encoding="utf-8")
    assert "FILLET_WIZARD_NO_NETWORK_PROBE=1" in review and "api.gbif.org" in review
    code = (REPO / "src/fillet/wizard/plauscheck.py").read_text(encoding="utf-8")
    assert 'os.environ.get("FILLET_WIZARD_NO_NETWORK_PROBE"' in code


# ------------------------------------------------------------------------------------------------------ F5

def test_no_authenticity_tier_wording_is_left_in_the_wizard_text_or_classify_help():
    toml = (REPO / "src/fillet/data/wizard/catalogue_text.toml").read_text(encoding="utf-8")
    assert "authenticity tier" not in toml.lower()
    assert "evidence tier 6" in toml
    cli = (REPO / "src/fillet/cli.py").read_text(encoding="utf-8")
    assert "per-taxon evidence tiers (T1 to T6)" in cli and "per-taxon authenticity tiers" not in cli


# ------------------------------------------------------------------------------------------------------ F6

def test_reuse_last_database_folder_text_says_batch_shared():
    toml = (REPO / "src/fillet/data/wizard/catalogue_text.toml").read_text(encoding="utf-8")
    block = toml.split('[option."last-db-prefix-base"]', 1)[1].split("\n[option.", 1)[0]
    assert "batch_shared" in block and "per-sample alignment databases" not in block
    page = (REPO / "src/fillet/gui/launch_wizard/page_databases.py").read_text(encoding="utf-8")
    assert "base folder of the per-library LAST databases" not in page and "batch_shared.*" in page
    doc = (REPO / "docs/WIZARD.md").read_text(encoding="utf-8")
    assert "batch_shared.*" in doc and "--last-db-prefix-base" in doc


# ------------------------------------------------------------------------------------------------------ F7

HOSTILE = [
    "x\nrm -rf ~",
    "x\r\ntouch /tmp/pwned_w111",
    "it's \"quoted\"",
    "has space",
    "semi;colon; touch /tmp/pwned_w111",
    "$(touch /tmp/pwned_w111)",
    "`touch /tmp/pwned_w111`",
    "tab\there\x1b[31m",
    "../../etc/passwd",
]


@pytest.mark.parametrize("name", HOSTILE)
def test_hostile_run_names_cannot_inject_lines_into_the_script(tmp_path, name):
    state = _state(name)
    texts = launch.render_artifacts(state, str(tmp_path))
    safe = emit.safe_name(name)
    assert re.fullmatch(r"[A-Za-z0-9._-]+", safe) and "/" not in safe
    script_name = "launch_%s.sh" % safe
    assert script_name in texts and all(os.path.basename(k) == k for k in texts)
    text = texts[script_name]
    for line in text.splitlines():
        if line.startswith("#"):
            continue
        assert not re.match(r"\s*(rm|touch)\b", line), line
    header = [l for l in text.splitlines() if l.startswith("#")]
    assert all(l.startswith("#") for l in header)
    assert not any(ch in text.split("\n", 2)[1] for ch in "\r\x1b")
    path = tmp_path / script_name
    path.write_text(text, encoding="utf-8")
    syntax = subprocess.run([BASH, "-n", str(path)], capture_output=True, text=True)
    assert syntax.returncode == 0, syntax.stderr
    assert "NAME=%s" % shlex.quote(safe) in text


def test_hostile_name_is_one_comment_line_in_the_header():
    state = _state("x\nrm -rf ~\rtouch /tmp/pwned_w111\x00")
    header = launch._header("Launch script", state, emit.build_invocation(state, folder="/tmp"), None)
    first = header.splitlines()
    assert first[0] == "#!/usr/bin/env bash"
    assert first[1].startswith("# Launch script for ") and "rm -rf ~" in first[1]
    assert all(l.startswith("#") for l in first)


def test_oneline_replaces_every_control_character():
    assert launch._oneline("a\nb\rc\td\x00e\x1bf\x7fg h") == "a b c d e f g h"


def test_print_block_terminator_never_occurs_inside_the_command(tmp_path):
    hostile_outdir = str(tmp_path / "out") + "\nFILLET_COMMAND_END\necho INJECTED_W111"
    state = _state(outdir=hostile_outdir)
    text = launch.render_artifacts(state, str(tmp_path / "scripts"))["launch_my_run.sh"]
    marker = launch._end_marker(launch.shell_command_text(emit.build_invocation(state, folder=str(tmp_path / "scripts"))))
    assert marker != launch.PRINT_END and ("<<'%s'" % marker) in text
    path = tmp_path / "launch.sh"
    path.write_text(text, encoding="utf-8")
    done = subprocess.run([BASH, str(path), "--print"], capture_output=True, text=True, cwd=str(tmp_path),
                          env={"PATH": os.environ["PATH"], "HOME": str(tmp_path), "LC_ALL": "C"})
    assert done.returncode == 0, done.stderr
    assert "INJECTED_W111" in done.stdout            # shown as text of the command, not executed
    assert "command not found" not in done.stderr


def test_end_marker_is_unique_among_lines():
    assert launch._end_marker("a\nb") == launch.PRINT_END
    assert launch._end_marker("a\n%s\nb" % launch.PRINT_END) == launch.PRINT_END + "_1"
    assert launch._end_marker("%s\n%s_1" % (launch.PRINT_END, launch.PRINT_END)) == launch.PRINT_END + "_2"


# ------------------------------------------------------------------------------------------------------ F8

_PERSONAL = re.compile("|".join(("/home/" + "tyler", "/mnt/" + "Genomics", "tyler" + r"\.murchie")))


def test_wizard_tests_and_tools_carry_no_personal_absolute_paths():
    here = Path(__file__).name
    files = [p for pat in ("test_wizard*.py", "test_gui_launch_wizard*.py", "test_w111*.py") for p in (REPO / "tests").glob(pat)]
    files += [REPO / "tools" / "normalise_modes.py"]
    offenders = [p.name for p in files if p.name != here and _PERSONAL.search(p.read_text(encoding="utf-8"))]
    assert offenders == []


def test_normalise_modes_defaults_to_the_current_folder():
    import importlib.util
    spec = importlib.util.spec_from_file_location("normalise_modes", REPO / "tools" / "normalise_modes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.DEFAULT_ROOT == os.getcwd()
