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
