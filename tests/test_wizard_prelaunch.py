"""The text of the pre-launch reminder."""
from __future__ import annotations

import pytest

from fillet.wizard import prelaunch as pl


def test_a_handed_off_job_gives_the_command_the_reattach_lines_and_says_it_survives_closing():
    r = pl.reminder_for("run", "screen", command="bash /x/launch_a.sh --screen", session="fillet_a", log="/x/a.log",
                        state_dir="/x/a.launch_state", what="a")
    text = r.text()
    assert r.detached and "bash /x/launch_a.sh --screen" in text
    assert "screen -r fillet_a" in text and "tail -f /x/a.log" in text and "fillet wizard --monitor /x/a.launch_state" in text
    assert "keeps running after this window closes" in text
    assert "hours to days" in text


def test_nohup_has_no_screen_line_and_terminal_warns_that_closing_it_stops_the_run():
    nohup = pl.reminder_for("run", "nohup", command="bash s --nohup", session="s", uses_screen=False, log="/l")
    assert "screen -r" not in nohup.text() and "tail -f /l" in nohup.text()
    term = pl.reminder_for("database", "terminal", command="bash s --foreground")
    assert "Closing that terminal window stops it" in term.text() and "a day or more" in term.text()


@pytest.mark.parametrize("task,needle", [("plausibility", "few minutes to an hour or more"), ("database", "a day or more"),
                                         ("run", "hours to days")])
def test_in_window_jobs_warn_about_duration_per_task(task, needle):
    r = pl.reminder_for(task, "foreground")
    assert not r.detached and needle in r.text() and "runs inside this window" in r.text()
    assert "closing this window" in r.text().lower()


def test_in_window_text_differs_by_what_closing_does():
    run = pl.reminder_for("run", "foreground").text()
    plaus = pl.reminder_for("plausibility", "window").text()
    assert "Closing this window stops the run" in run
    assert "does not stop it" in plaus and "not registered" in plaus


def test_setting_key_checkbox_text_and_warnings():
    r = pl.reminder_for("plausibility", "screen", warnings=["FlyGuide not found"])
    assert r.setting_key == "launchWizard/remind/plausibility"
    assert r.checkbox_text == "Don't show this again for plausibility table builds"
    assert "Warning: FlyGuide not found" in r.text()
    with pytest.raises(ValueError):
        pl.reminder_for("nothing", "screen")
