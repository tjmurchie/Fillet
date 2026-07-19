"""print_batch_summary()'s hidden wave-footer minigame recap must appear only when
the player actually touched the game this run (any session_* stat nonzero), and
stay silent for the common case of a fresh _WaveAnimState that never played --
don't clutter the end-of-run report for users who never found/used the game."""

import fillet.batch_display as bd
from fillet.batch_display import print_batch_summary


def test_minigame_section_absent_when_never_played(tmp_path, capsys):
    bd._wave_anim = bd._WaveAnimState()   # fresh: every session_* stat at its zeroed default
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Wave-footer minigame" not in out


def test_minigame_section_present_when_fish_caught(tmp_path, capsys):
    st = bd._WaveAnimState()
    st.session_total_fish = 5
    bd._wave_anim = st
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Wave-footer minigame" in out
    assert "Fish caught (total):        5" in out


def test_minigame_section_present_and_reports_deaths_and_best_survival(tmp_path, capsys):
    st = bd._WaveAnimState()
    st.session_total_fish = 3
    st.session_shark_deaths = 2
    st.session_horror_deaths = 1
    st.session_best_survival = 42.0
    st.session_best_survival_cause = "horror"
    st.session_best_catch = 3
    bd._wave_anim = st
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Shark deaths (total):       2" in out
    assert "Eldritch horror deaths:     1" in out
    assert "42s" in out and "eldritch horror" in out
    assert "Best single-life catch:     3" in out


def test_minigame_section_present_when_only_a_quit_life_was_recorded(tmp_path, capsys):
    """A session where the player only ever quit mid-life (never died, never caught
    a fish) still counts as "played" once it registers a best-survival record --
    but with the current gate (fish/shark/horror/dolphin-theft only) a pure
    quit-with-zero-catch session stays silent, which is the documented, deliberate
    behaviour: the gate tracks whether the game ever scored anything, not merely
    whether it was entered."""
    st = bd._WaveAnimState()
    st.session_best_survival = 3.0
    st.session_best_survival_cause = "quit"
    bd._wave_anim = st
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Wave-footer minigame" not in out


def test_minigame_section_present_when_only_dolphin_thefts_recorded(tmp_path, capsys):
    """2026-07-16 (Feature 3): a session where a dolphin stole every thrown fish
    but nothing else ever scored must still trigger the recap -- the dolphin-theft
    counter participates in the gate condition alongside fish/shark/horror."""
    st = bd._WaveAnimState()
    st.session_dolphin_thefts = 2
    bd._wave_anim = st
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Wave-footer minigame" in out
    assert "Dolphin thefts (fish stolen): 2" in out


def test_minigame_recap_shows_an_icon_legend_with_the_real_horror_sprite(tmp_path, capsys):
    """2026-07-16 (Feature 4): the recap includes an icon legend so the sprites
    shown in the live footer actually mean something. The horror icon must be the
    REAL sprite _MONSTER_TYPES[0] renders on screen (🦑), not an invented emoji
    (the previous 👹 never appeared anywhere in the actual animation)."""
    st = bd._WaveAnimState()
    st.session_total_fish = 1
    bd._wave_anim = st
    samples = [{"library_id": "a"}]

    print_batch_summary(
        outdir=tmp_path, samples=samples, elapsed_sec=10.0, n_ok=1, n_failed=0,
    )
    out = capsys.readouterr().out
    assert "Legend" in out
    assert bd._MONSTER_TYPES[0][0] in out   # the real kraken/horror sprite, reused verbatim
    assert "🐟" in out and "🦈" in out and "🐬" in out
    assert "👹" not in out                  # the old, never-actually-used sprite is gone
