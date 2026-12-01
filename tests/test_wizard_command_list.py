"""``prelaunch.command_list``: the commands the Save and launch page shows must be the ones the README and the reminder give."""
from __future__ import annotations

import os

import pytest

from fillet.wizard import emit, launch, prelaunch

import wizard_golden_support as gold


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_commands_appear_in_the_readme_for_the_golden_scenarios(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    folder = str(tmp_path / "files")
    rendered = launch.render_artifacts(state, folder, now=gold.FIXED_NOW)
    readme = next(text for name, text in rendered.items() if name.endswith(".README.md"))
    pairs = dict(prelaunch.command_list(state, folder, "screen"))
    assert pairs["Show the command only"].startswith("bash ") and pairs["Show the command only"].endswith(" --print")
    assert "`%s`" % pairs["Show the command only"] in readme
    assert "`%s`" % pairs["Start (background screen)"].replace(" --screen", "") in readme or "launch_" in pairs["Start (background screen)"]
    assert pairs["Reattach"] in readme.replace("`", "")
    assert pairs["Progress window"].split()[-1].endswith(".launch_state")
    if "Follow the log" in pairs:
        assert pairs["Follow the log"].split(" ", 2)[2] in readme


def test_methods_change_the_start_line_and_the_optional_lines(tmp_path):
    state = gold.SCENARIOS[sorted(gold.SCENARIOS)[0]]()
    folder = str(tmp_path / "f")
    screen = dict(prelaunch.command_list(state, folder, "screen"))
    nohup = dict(prelaunch.command_list(state, folder, "nohup"))
    assert screen["Start (background screen)"].endswith("--screen") and "Reattach" in screen
    assert nohup["Start (background nohup)"].endswith("--nohup") and "Reattach" not in nohup
    assert "Run from the profile" in screen and screen["Run from the profile"].startswith("fillet run --profile ")


def test_profile_command_ignores_a_stale_profile_path(tmp_path):
    state = gold.SCENARIOS[sorted(gold.SCENARIOS)[0]]()
    state.profile_path = str(tmp_path / "X" / "A.fillet_run.toml")      # loaded from another folder/name
    folder = str(tmp_path / "Y")
    cmds = dict(prelaunch.command_list(state, folder, "screen"))
    profile = cmds["Run from the profile"].split(" ", 3)[-1].strip("'")
    assert profile == os.path.join(os.path.abspath(folder), "%s.fillet_run.toml" % emit.safe_name(state.name))
    assert "/X/" not in cmds["Run from the profile"]


def test_commands_text_and_default_file_name():
    text = prelaunch.commands_text([("Start", "bash a.sh --screen"), ("Reattach", "screen -r x")])
    assert text == "# Start\nbash a.sh --screen\n\n# Reattach\nscreen -r x\n"
    assert prelaunch.default_commands_filename("my run") .endswith(".commands.txt")
