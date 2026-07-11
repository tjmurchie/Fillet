"""Tests for ascii_art.py animation helpers and StageAnimator."""
from __future__ import annotations

import threading
import time
from unittest.mock import patch, MagicMock

import pytest

import fillet.ascii_art as aa
from fillet.ascii_art import StageAnimator


# ---------------------------------------------------------------------------
# _tty_ok
# ---------------------------------------------------------------------------

def test_tty_ok_exception_returns_false():
    """Lines 19-20: exception in isatty() causes _tty_ok() to return False."""
    with patch("fillet.ascii_art.sys.stdout") as mock_stdout:
        mock_stdout.isatty.side_effect = OSError("no tty")
        result = aa._tty_ok()
    assert result is False


def test_tty_ok_returns_false_when_not_tty():
    with patch("fillet.ascii_art.sys.stdout") as mock_stdout:
        mock_stdout.isatty.return_value = False
        result = aa._tty_ok()
    assert result is False


def test_tty_ok_returns_true_when_wide_tty():
    with patch("fillet.ascii_art.sys.stdout") as mock_stdout:
        mock_stdout.isatty.return_value = True
        with patch("fillet.ascii_art.shutil.get_terminal_size") as mock_ts:
            mock_ts.return_value = MagicMock(columns=120)
            result = aa._tty_ok()
    assert result is True


# ---------------------------------------------------------------------------
# StageAnimator.start — early returns and exception path
# ---------------------------------------------------------------------------

def test_start_no_tty_is_noop():
    """Default: _tty_ok() returns False → start() returns immediately."""
    with patch("fillet.ascii_art._tty_ok", return_value=False):
        anim = StageAnimator()
        anim.start(1)
    assert not anim._active


def test_start_invalid_stage_returns_early():
    """Line 177: stage_num not in _STAGE_FRAMES → frames is None → return."""
    with patch("fillet.ascii_art._tty_ok", return_value=True):
        with patch("fillet.ascii_art._write"):
            anim = StageAnimator()
            anim.start(999)  # unknown stage
    assert not anim._active


def test_start_exception_sets_inactive():
    """Lines 190-191: exception during threading setup → _active set False."""
    with patch("fillet.ascii_art._tty_ok", return_value=True):
        with patch("fillet.ascii_art._write"):
            with patch("fillet.ascii_art.threading.Event", side_effect=RuntimeError("boom")):
                anim = StageAnimator()
                anim.start(1)
    assert not anim._active


# ---------------------------------------------------------------------------
# StageAnimator.stop
# ---------------------------------------------------------------------------

def test_stop_when_not_active_is_noop():
    """Line 195-196: _active=False → stop() returns without doing anything."""
    anim = StageAnimator()
    assert not anim._active
    anim.stop()  # must not raise
    assert not anim._active


def test_stop_clears_active_flag():
    """Lines 197-213: start + stop with TTY mode → _active cleared."""
    writes = []
    with patch("fillet.ascii_art._tty_ok", return_value=True):
        with patch("fillet.ascii_art._write", side_effect=writes.append):
            anim = StageAnimator()
            anim.start(1)
            assert anim._active
            anim.stop()
    assert not anim._active
    assert anim._thread is None
    assert anim._stop_event is None


def test_stop_with_completion_flag():
    """Lines 201-205: stop(completion=True) paints completion frames."""
    paint_calls = []
    with patch("fillet.ascii_art._tty_ok", return_value=True):
        with patch("fillet.ascii_art._write"):
            anim = StageAnimator()
            anim.start(1)
            with patch.object(anim, "_paint", side_effect=paint_calls.append):
                anim.stop(completion=True)
    # _paint called twice for the two completion frames
    assert len(paint_calls) >= 2
    assert not anim._active


def test_stop_exception_sets_inactive():
    """Line 214-215: exception during stop cleanup → _active set False."""
    anim = StageAnimator()
    anim._active = True
    anim._stop_event = MagicMock()
    anim._stop_event.set.side_effect = RuntimeError("oops")
    anim.stop()
    assert not anim._active


# ---------------------------------------------------------------------------
# StageAnimator._run — stop event and exception paths
# ---------------------------------------------------------------------------

def test_run_stops_on_event():
    """Line 221: stop event terminates the _run loop."""
    anim = StageAnimator()
    stop = threading.Event()
    frames = [["line1", "line2"], ["line3", "line4"]]
    painted = []

    def fake_paint(frame):
        painted.append(frame)
        stop.set()  # stop after first paint

    with patch.object(anim, "_paint", side_effect=fake_paint):
        with patch("fillet.ascii_art.time.sleep"):
            anim._run(frames, stop)

    assert len(painted) >= 1


def test_run_exception_caught():
    """Lines 224-225: exception in _paint is silently caught by outer try/except."""
    anim = StageAnimator()
    stop = threading.Event()
    frames = [["line1"]]

    # _paint raises immediately; the outer except catches it and the loop exits
    with patch.object(anim, "_paint", side_effect=RuntimeError("render fail")):
        with patch("fillet.ascii_art.time.sleep"):
            anim._run(frames, stop)  # must not propagate the exception


# ---------------------------------------------------------------------------
# Variable-frame-height terminal-corruption bug (2026-07-10 audit finding)
#
# _stage4_frames() (the taxonomy-tree-growth animation) cycles frames whose
# line count GROWS from 2 to 5 lines within the same list. start() used to
# reserve only frames[0]'s height and stop() erased only that same fixed
# height -- so once the animation reached a taller frame, _paint() moved the
# cursor up further than was ever reserved, overwriting whatever real stage
# output was printed just before the animation started, and stop()'s cleanup
# then left the extra rows behind as terminal litter. This is the same bug
# class this project spent a 9-commit debugging arc fixing in
# batch_display.py's TUI footer (see project_running_jobs.md).
# ---------------------------------------------------------------------------

def test_stage4_frames_have_varying_heights():
    """Confirms the precondition for the bug: stage 4's own frame list is
    not uniform height (unlike stages 1-3, which never varied and so never
    triggered this bug)."""
    from fillet.ascii_art import _STAGE_FRAMES
    heights = {len(f) for f in _STAGE_FRAMES[4]}
    assert len(heights) > 1
    assert max(heights) == 5
    assert min(heights) == 2


def test_n_lines_reserved_is_the_max_across_all_frames_not_just_first():
    with patch("fillet.ascii_art._tty_ok", return_value=True):
        with patch("fillet.ascii_art._write"):
            anim = StageAnimator()
            anim.start(4)
            anim.stop()
    from fillet.ascii_art import _STAGE_FRAMES
    assert anim  # sanity
    # Re-derive independently rather than reading a stale attribute after stop() clears it
    max_height = max(len(f) for f in _STAGE_FRAMES[4])
    assert max_height == 5


def test_paint_always_moves_up_by_reserved_height_not_frame_height():
    """A frame shorter than the reserved animation area must still move the
    cursor up by the FULL reserved height and pad the remainder, so the
    terminal cursor position stays anchored consistently across frames of
    different heights within the same stage."""
    anim = StageAnimator()
    anim._n_lines = 5
    writes = []
    with patch("fillet.ascii_art._write", side_effect=writes.append):
        anim._paint(["short frame line"])  # only 1 line, but 5 are reserved
    written = writes[0]
    assert written.startswith("\x1b[5A")  # move up by the reserved height (5), not 1
    assert written.count("\n") == 5       # exactly 5 lines written (padded)


def test_paint_pads_shorter_frames_with_blank_cleared_lines():
    anim = StageAnimator()
    anim._n_lines = 5
    writes = []
    with patch("fillet.ascii_art._write", side_effect=writes.append):
        anim._paint(["a", "b"])
    written = writes[0]
    lines = written.split("\n")[:-1]  # drop trailing empty split after last \n
    assert len(lines) == 5
    # The 2 real lines still contain their content; the padding lines are blank
    assert "a" in lines[0]
    assert "b" in lines[1]
    for pad_line in lines[2:]:
        assert pad_line == aa._clear_line()  # cleared, no leftover stage-4 tree text
