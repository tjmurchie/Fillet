"""Tests for the DB-build ocean-wave footer animation — the rare sky birds and
their food-web interactions (bird snatches surface fish; breaching shark/dolphin
snatches the low bird).  Birds fly in the top sky row and never touch the water."""

import os
import pty
import re
import select

import pytest

import fillet.batch_display as bd

_ANSI_RE = re.compile(r"\033\[[0-9;]*m")


def _strip_ansi(s: str) -> str:
    return _ANSI_RE.sub("", s)


def _reset_anim():
    bd._wave_anim = bd._WaveAnimState()
    return bd._wave_anim


def _frozen_state(elapsed=10.0):
    """A no-spawn, dt=0 animation state so injected positions don't move — for
    deterministic collision tests."""
    st = _reset_anim()
    st.initialized = True
    st.last_tick = elapsed          # dt = 0 on the next _wave_grid(elapsed) call
    st.last_spawn = 1e9             # suppress sea-creature spawns
    st.last_bird_spawn = 1e9        # suppress bird spawns
    st.last_cloud_spawn = 1e9       # suppress cloud spawns
    return st


def _bird(x=30.0):
    return bd._WaveCreature("🐦", 2, 250, x, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)


def _creature(char, x=30.0, y=0.6, color=39):
    return bd._WaveCreature(char, 2, color, x, y, y, 0.0, 0.0, 0.0, 0.0)


class TestSkyBirds:
    def test_bird_renders_in_sky_row_only(self):
        st = _frozen_state(0.1)
        st.birds.append(_bird(30.0))
        lines = bd._wave_grid(width=70, elapsed=0.1, n_rows=5)
        assert "🐦" in lines[0]                                    # in the sky lane
        assert all("🐦" not in lines[r] for r in range(1, len(lines)))  # never in the water

    def test_birds_never_appear_below_sky_row_over_many_frames(self):
        rng_state = bd._random.getstate()
        _orig_interval = bd._BIRD_SPAWN_INTERVAL
        try:
            bd._random.seed(1234)
            bd._BIRD_SPAWN_INTERVAL = 20.0   # force frequent spawns so a bird reliably appears
            _reset_anim()
            bird_chars = {t[0] for t in bd._BIRD_TYPES}
            saw_bird = False
            t = 0.0
            for _ in range(3000):          # 1500 s simulated
                t += 0.5
                lines = bd._wave_grid(100, t)   # default n_rows = _WAVE_ROWS (5)
                for ch in bird_chars:
                    if any(ch in ln for ln in lines):
                        saw_bird = True
                        assert ch in lines[0], f"{ch} should be in the sky row"
                        assert all(ch not in lines[r] for r in range(1, len(lines))), \
                            f"{ch} must never appear in a water row"
            assert saw_bird, "expected at least one bird over 1500 s of animation"
        finally:
            bd._random.setstate(rng_state)
            bd._BIRD_SPAWN_INTERVAL = _orig_interval

    def test_at_most_one_bird_aloft(self):
        rng_state = bd._random.getstate()
        try:
            bd._random.seed(7)
            _reset_anim()
            t = 0.0
            for _ in range(3000):
                t += 0.5
                bd._wave_grid(100, t)
                assert len(bd._wave_anim.birds) <= bd._MAX_BIRDS
        finally:
            bd._random.setstate(rng_state)

    def test_bird_glides_off_and_is_culled(self):
        st = _frozen_state(0.0)
        st.birds.append(bd._WaveCreature("🐦", 2, 250, 95.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0))
        t = 0.0
        for _ in range(60):     # advances well past width 100 at 6 cols/s
            t += 0.5
            bd._wave_grid(100, t)
        assert len(bd._wave_anim.birds) == 0


class TestBirdInteractions:
    def test_bird_catches_surfaced_fish(self):
        st = _frozen_state()
        st.birds.append(_bird(30.0))
        fish = _creature("🐟", x=30.0, y=0.6)
        fish.jumping = True                     # above the surface → exposed to the bird
        st.creatures.append(fish)
        bd._wave_grid(80, 10.0)
        assert len(st.creatures) == 0           # fish snatched
        assert len(st.birds) == 1               # bird unharmed

    def test_breaching_shark_catches_bird(self):
        st = _frozen_state()
        st.birds.append(_bird(30.0))
        shark = _creature("🦈", x=30.0, y=0.8, color=250)
        shark.jumping = True                    # breaching → can reach the low bird
        st.creatures.append(shark)
        bd._wave_grid(80, 10.0)
        assert len(st.birds) == 0               # bird caught
        assert any(c.char == "🦈" for c in st.creatures)   # shark remains

    def test_breaching_dolphin_catches_bird(self):
        st = _frozen_state()
        st.birds.append(_bird(30.0))
        dolphin = _creature("🐬", x=30.0, y=0.8, color=111)
        dolphin.jumping = True
        st.creatures.append(dolphin)
        bd._wave_grid(80, 10.0)
        assert len(st.birds) == 0

    def test_non_breaching_shark_does_not_catch_bird(self):
        st = _frozen_state()
        st.birds.append(_bird(30.0))
        # Deep enough (well below the one-row-under-surface line) that it never enters
        # the breach branch — so it cannot leap, and the bird is safe.
        shark = _creature("🦈", x=30.0, y=3.9, color=250)
        shark.jumping = False
        st.creatures.append(shark)
        bd._wave_grid(80, 10.0)
        assert len(st.birds) == 1               # safe unless the predator actually breaches
        assert not st.creatures[0].jumping      # and it did not breach this frame

    def test_bird_ignores_deep_fish(self):
        st = _frozen_state()
        st.birds.append(_bird(30.0))
        deep = _creature("🐟", x=30.0, y=3.5)   # deep, not near the surface
        deep.jumping = False
        st.creatures.append(deep)
        bd._wave_grid(80, 10.0)
        assert len(st.creatures) == 1           # only surface fish get snatched

    def test_bird_flies_above_boat_unharmed(self):
        # No leaping predators present → the bird (which passes over the boat at the
        # surface) is never removed; the boat only ever catches fish, not birds.
        st = _frozen_state()
        st.birds.append(_bird(80.0 // 3))       # near the boat's base column
        bd._wave_grid(80, 10.0)
        assert len(st.birds) == 1


class TestSkyClouds:
    def test_cloud_renders_in_sky_only(self):
        st = _frozen_state(0.1)
        st.clouds.append(bd._WaveCreature("⛅", 2, 254, 30.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        lines = bd._wave_grid(width=70, elapsed=0.1, n_rows=5)
        assert "⛅" in lines[0]
        assert all("⛅" not in lines[r] for r in range(1, len(lines)))

    def test_clouds_are_decorative_do_not_eat_fish(self):
        st = _frozen_state()
        st.clouds.append(bd._WaveCreature("⛅", 2, 254, 30.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        fish = _creature("🐟", x=30.0, y=0.6)
        fish.jumping = True                     # surfaced, directly under the cloud
        st.creatures.append(fish)
        bd._wave_grid(80, 10.0)
        assert len(st.creatures) == 1           # a cloud never snatches fish (only birds do)
        assert len(st.clouds) == 1

    def test_clouds_not_caught_by_breaching_predator(self):
        st = _frozen_state()
        st.clouds.append(bd._WaveCreature("⛅", 2, 254, 30.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
        shark = _creature("🦈", x=30.0, y=0.8, color=250)
        shark.jumping = True
        st.creatures.append(shark)
        bd._wave_grid(80, 10.0)
        assert len(st.clouds) == 1              # only birds get caught, not clouds

    def test_cloud_glides_off_and_is_culled(self):
        st = _frozen_state(0.0)
        st.clouds.append(bd._WaveCreature("⛅", 2, 254, 95.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0))
        t = 0.0
        for _ in range(120):
            t += 0.5
            bd._wave_grid(100, t)
        assert len(bd._wave_anim.clouds) == 0


class TestWaveHeight:
    def test_waves_never_reach_the_sky_row(self):
        # Crests must stay out of the top _SKY_ROWS row(s) so birds/clouds are never
        # overwritten by water.  Check that no water glyph appears in the sky rows
        # across a long stretch of animation.
        import re
        strip = re.compile(r"\033\[[0-9;]*m")
        water = set("≋~▒▓█")
        _reset_anim()
        t = 0.0
        for _ in range(4000):
            t += 0.3
            lines = bd._wave_grid(90, t, bd._WAVE_ROWS)
            for r in range(bd._SKY_ROWS):
                plain = strip.sub("", lines[r])
                assert not (water & set(plain)), f"water reached sky row {r}: {plain!r}"


def _boat_col(width, elapsed):
    """Reproduce _wave_grid's boat column so a creature can be placed on the boat."""
    import math
    base  = max(4, width // 3)
    drift = int(bd._BOAT_DRIFT_AMP * math.sin(bd._BOAT_DRIFT_OMEGA * elapsed))
    return max(2, min(width - 4, base + drift))


class TestBoatCatchCounter:
    def test_boat_catch_increments_on_fish(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        assert st.boat_catch == 0
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 1              # the boat landed the fish
        assert len(st.creatures) == 0          # removed from the sea

    def test_boat_lets_dolphin_pass_under(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐬", x=float(bc), y=1.5, color=111))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 0              # not tallied as a fish
        assert any(c.char == "🐬" for c in st.creatures)   # dolphin swims on, unharmed

    def test_boat_lets_octopus_pass_under(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐙", x=float(bc), y=1.5, color=135))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 0
        assert any(c.char == "🐙" for c in st.creatures)   # octopus swims on, unharmed

    def test_boat_catch_increments_one_per_frame(self):
        # Two fish overlapping the boat at once → tally rises by ONE this frame, and the
        # second is landed next frame (so the counter never jumps 1→3).
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 1              # only one landed this frame
        assert len(st.creatures) == 1          # the other still waiting
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 2              # landed one at a time → sequential

    def test_fish_clear_of_boat_is_not_caught(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        far = 6.0 if bc > 40 else 74.0         # well away from the boat's 2-col span
        st.creatures.append(_creature("🐟", x=far, y=1.5))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 0


def _surf_at(col, elapsed, width=80, n_rows=5):
    """Reproduce _wave_grid's wave-surface row at a column (for depth assertions)."""
    import math
    water_rows = max(2, n_rows - bd._SKY_ROWS)
    amp = (water_rows - 1) * 0.44
    mid = float(bd._SKY_ROWS) + amp
    v = (math.sin(bd._WAVE_OMEGA_A * col - bd._WAVE_SPEED_A * elapsed)
         + 0.45 * math.sin(bd._WAVE_OMEGA_B * col - bd._WAVE_SPEED_B * elapsed + 1.2)) / 1.45
    return max(float(bd._SKY_ROWS), min(float(n_rows - 1), mid + amp * v))


class TestCreatureDepth:
    def _lone_state(self, char="🐟", y=3.0, color=39, seed=5):
        bd._random.seed(seed)
        st = _reset_anim()
        st.initialized = True
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)                    # keep everything else out of the sea
        st.last_tick = 0.0
        st.creatures.append(_creature(char, x=40.0, y=y, color=color))
        return st

    def test_swimming_creatures_mostly_stay_below_the_surface(self):
        st = self._lone_state()
        at_surface = below = 0
        t = 0.0
        for _ in range(1200):
            t += 0.2
            bd._wave_grid(80, t, n_rows=5)
            if not st.creatures:                   # dived off-screen — respawn to keep sampling
                st.creatures.append(_creature("🐟", x=40.0, y=3.0))
                continue
            c = st.creatures[0]
            if c.jumping or c.diving:
                continue
            s = _surf_at(max(0, min(79, int(c.x))), t)
            if c.y <= s + 0.5:
                at_surface += 1
            else:
                below += 1
        assert below > 50                          # a solid sample of swimming frames
        assert at_surface <= below * 0.2           # riding the surface line is the exception

    def test_dolphins_have_higher_jump_chance_than_fish(self):
        assert bd._JUMP_CHANCE["🐬"] > bd._JUMP_CHANCE.get("🐟", bd._JUMP_CHANCE_DEFAULT)

    def test_a_surface_dolphin_eventually_jumps(self):
        st = self._lone_state(char="🐬", y=1.6, color=111, seed=1)
        jumped = False
        t = 0.0
        for _ in range(500):
            t += 0.2
            if not st.creatures:
                st.creatures.append(_creature("🐬", x=40.0, y=1.6, color=111))
            bd._wave_grid(80, t, n_rows=5)
            if any(c.jumping for c in st.creatures):
                jumped = True
                break
        assert jumped


class TestCreatureLifecycle:
    def _force_spawn(self, seed, width=80, n_rows=5):
        bd._random.seed(seed)
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        st.last_spawn = -1e9                           # force the spawn gate open
        for a in ("last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        bd._wave_grid(width, 5.0, n_rows=n_rows)
        return st

    def test_spawned_creatures_enter_from_off_screen(self):
        for seed in range(8):
            st = self._force_spawn(seed)
            assert st.creatures, f"seed {seed}: expected a spawn"
            c = st.creatures[0]
            # off-screen entry only: a left/right edge (x) OR rising through the bottom (y≥n_rows)
            off_screen = c.x <= 0 or c.x >= 80 - c.cols or c.y >= 5
            assert off_screen, f"seed {seed}: spawned mid-scene at x={c.x}, y={c.y}"

    def test_creatures_can_rise_from_the_deep(self):
        # Some spawns rise from below the bottom row (off-screen) heading upward, then
        # settle to swim depth — they never pop in at a mid-water position.
        rose = False
        for seed in range(30):
            st = self._force_spawn(seed)
            c = st.creatures[0] if st.creatures else None
            if c and c.y >= 5 and c.vy < 0:            # started below screen, moving up
                rose = True
                t = 5.0
                for _ in range(80):
                    t += 0.2
                    bd._wave_grid(80, t, n_rows=5)
                    if not st.creatures:
                        break
                # it climbed from below the bottom row into the visible water
                assert not st.creatures or st.creatures[0].y < 5
                break
        assert rose, "expected at least one rise-from-the-deep spawn across seeds"

    def test_creatures_do_not_vanish_mid_screen(self):
        bd._random.seed(4)
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        # a fish right of the boat moving further right → never overlaps the boat, so it can
        # only leave by swimming off the right edge (no random dive-to-vanish anymore).
        st.creatures.append(bd._WaveCreature("🐟", 2, 39, 55.0, 3.0, 3.0, 3.0, 0.0, 0.3, 0.6))
        on_screen = 0
        exited = False
        t = 0.0
        for _ in range(400):
            t += 0.2
            bd._wave_grid(120, t, n_rows=5)
            if not st.creatures:
                exited = True
                break
            assert st.creatures[0].x <= 120 + 6         # never culled while still on-screen
            if 0 <= st.creatures[0].x <= 118:
                on_screen += 1
        assert on_screen > 5                            # it did travel across the scene
        assert exited                                   # and left via the edge, not mid-screen


class TestCatchFlash:
    def test_skull_flashes_where_a_fish_was_caught(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        lines = bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 1
        assert len(st.catch_marks) == 1                 # a marker was recorded
        assert any(bd._CATCH_MARK_CHAR in ln for ln in lines)   # 💀 flashes this frame

    def test_boat_not_overwritten_by_skull(self):
        # A fish caught right at the boat must not replace the hull — the skull flashes
        # in the water a row below, and the ship still renders.
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        fish = _creature("🐟", x=float(bc), y=0.5)
        fish.jumping = True                              # up at the surface, on the boat's line
        st.creatures.append(fish)
        lines = bd._wave_grid(80, 10.0, n_rows=5)
        assert st.boat_catch == 1
        assert any(bd._BOAT_CHAR in ln for ln in lines)         # ship still shown
        assert any(bd._CATCH_MARK_CHAR in ln for ln in lines)   # skull shown too
        boat_line = next(ln for ln in lines if bd._BOAT_CHAR in ln)
        assert bd._CATCH_MARK_CHAR not in boat_line             # never on the boat's own row

    def test_skull_flash_expires(self):
        st = _frozen_state()
        bc = _boat_col(80, 10.0)
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert st.catch_marks
        lines = bd._wave_grid(80, 10.0 + bd._CATCH_FLASH_S + 0.2, n_rows=5)   # past the window
        assert not st.catch_marks
        assert all(bd._CATCH_MARK_CHAR not in ln for ln in lines)


class TestMinigame:
    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)                    # suppress ambient spawns; we place creatures
        return st

    def _enter_game(self, st):
        st.game_key("right")
        bd._wave_grid(80, 0.0, n_rows=5)
        return int(st.boat_manual)

    def test_arrow_enters_game_and_steers_boat(self):
        st = self._quiet()
        bd._wave_grid(80, 0.0, n_rows=5)
        assert not st.game_on
        bc = self._enter_game(st)
        assert st.game_on and st.boat_manual is not None
        st.game_key("left"); st.game_key("left")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.boat_manual < bc                 # steered left

    def test_quit_returns_to_ambient(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_key("quit")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert not st.game_on and st.boat_manual is None

    def test_shark_wrecks_boat_and_counts(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0 and st.game_shark_hits == 1

    def test_horror_wrecks_boat_and_counts(self):
        st = self._quiet()
        bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc), 4.0, 4.0,
                                            0.0, 0.0, 0.0, 0.0))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0 and st.game_horror_hits == 1

    def test_wreck_shows_big_skull_banner_then_respawns(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        lines = bd._wave_grid(80, 0.1, n_rows=5)
        assert all(bd._BOAT_CHAR not in ln for ln in lines)      # hull replaced by a wreck
        assert any(bd._DEATH_MARK_CHAR in ln for ln in lines)    # big 💀 skull shown
        assert st.death_cause == "shark"
        hud = st.game_hud()
        assert "SHARK ATTACK!" in hud and "respawning in" in hud  # banner + countdown
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        assert not st.game_on and st.boat_manual is None         # respawned to ambient

    def test_horror_death_banner(self):
        st = self._quiet()
        bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc), 4.0, 4.0,
                                            0.0, 0.0, 0.0, 0.0))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.death_cause == "horror"
        assert "ELDRITCH HORROR" in st.game_hud()

    def test_hud_color_none_when_not_playing(self):
        """2026-07-15: the HUD row used to be plain, uncoloured text regardless
        of state -- easy to miss the footer had switched into game mode at all,
        and the death banner ("SHARK ATTACK!" etc) had no visual alarm despite
        sitting below the wave panel where the action just happened."""
        st = self._quiet()
        bd._wave_grid(80, 0.0, n_rows=5)
        assert not st.game_on
        assert st.game_hud_color() is None

    def test_hud_color_is_light_blue_while_playing(self):
        st = self._quiet()
        self._enter_game(st)
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_on and not st.crashed_until
        assert st.game_hud_color() == bd._GAME_HUD_COLOR

    def test_hud_color_flashes_between_two_colours_while_crashed(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0
        # int(elapsed * hz) % 2 toggles every 1/hz seconds -- two full toggle
        # intervals later (2/hz) lands back on the same parity/colour; one
        # toggle interval later (1/hz) lands on the other one.
        st.last_elapsed = 0.0
        color_a = st.game_hud_color()
        st.last_elapsed = 1.0 / bd._DEATH_FLASH_HZ + 0.01
        color_b = st.game_hud_color()
        st.last_elapsed = 2.0 / bd._DEATH_FLASH_HZ + 0.01
        color_c = st.game_hud_color()
        assert color_a in bd._DEATH_FLASH_COLORS
        assert color_b != color_a
        assert color_c == color_a

    def test_throw_costs_a_fish_and_launches_bait(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_fish = 3
        st.game_key("throw")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_fish == 2 and len(st.bait) >= 1        # spent one fish, bait in flight

    def test_throw_needs_a_fish_and_respects_cooldown(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_fish = 0
        st.game_key("throw")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_fish == 0 and not st.bait              # can't throw with 0 fish
        st.game_fish = 2
        st.game_key("throw"); bd._wave_grid(80, 0.2, n_rows=5)
        st.game_key("throw"); bd._wave_grid(80, 0.25, n_rows=5)   # within cooldown
        assert st.game_fish == 1                              # only the first throw spent a fish

    def test_thrown_fish_lures_a_shark_away(self):
        """2026-07-16: lure resolution is now an animated chase-and-dive (Feature 2),
        not an instant vanish -- give it enough simulated time (a real chase + a
        straight-down dive off the bottom of the panel) to actually finish, and
        confirm it visibly entered the chase phase along the way rather than just
        teleporting from "present" to "gone" between two frames."""
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_fish = 1
        # a shark to the right; throw lures it away before it reaches the boat
        st.creatures.append(_creature("🦈", x=float(bc + 5), y=2.5, color=250))
        st.game_key("throw")
        saw_chasing = False
        for t in range(60):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
            saw_chasing = saw_chasing or any(c.char == "🦈" and c.chasing_bait for c in st.creatures)
        assert saw_chasing                                    # actually animated the chase, not instant
        assert not any(c.char == "🦈" for c in st.creatures)  # shark lured off (dove out, finished)
        assert st.game_lured == 1 and not st.crashed_until    # and the boat survived

    def test_thrown_fish_lures_a_horror_away(self):
        """2026-07-16: same animated chase-and-dive as the shark case above."""
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_fish = 1
        char, cols, color = bd._MONSTER_TYPES[0]
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc + 5), 4.0, 4.0,
                                            0.0, 0.0, 0.0, 0.0))
        st.game_key("throw")
        saw_chasing = False
        for t in range(60):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
            saw_chasing = saw_chasing or any(m.chasing_bait for m in st.monsters)
        assert saw_chasing
        assert not st.monsters and st.game_lured == 1

    def test_wrecked_boat_does_not_catch(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until
        before = st.boat_catch
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        bd._wave_grid(80, 0.2, n_rows=5)
        assert st.boat_catch == before             # no fishing while wrecked

    def test_boat_passing_over_a_fish_does_not_auto_catch_in_game_mode(self):
        """2026-07 redesign: in the minigame, landing a fish requires the fishing
        line's hook to actually touch it -- the boat merely passing over a fish
        (the old ambient/decorative mechanic) must no longer count."""
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🐟", x=float(bc), y=1.5))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_fish == 0
        assert st.boat_catch == 0

    def test_game_fish_counter_increments_only_via_the_hook(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.line_len == 1
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        st.creatures.append(_creature("🐟", x=float(bc + 1), y=float(hook_row)))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_fish == 1
        assert not any(c.char == "🐟" for c in st.creatures)   # landed, removed from the sea

    def test_fish_one_row_off_the_hook_is_not_caught(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        st.creatures.append(_creature("🐟", x=float(bc + 1), y=float(hook_row + 1)))  # one row past the hook
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_fish == 0
        assert any(c.char == "🐟" for c in st.creatures)   # still swimming, untouched

    def test_hooking_a_shark_wrecks_the_boat(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        st.creatures.append(_creature("🦈", x=float(bc + 1), y=float(hook_row), color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until and st.death_cause == "shark"
        assert st.line_len == 0                            # line stows on a wreck

    def test_hooking_a_horror_wrecks_the_boat(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        char, cols, color = bd._MONSTER_TYPES[0]
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc + 1), float(hook_row),
                                            float(hook_row), 0.0, 0.0, 0.0, 0.0))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until and st.death_cause == "horror"

    def test_line_length_bounded_by_down_and_up_presses(self):
        st = self._quiet()
        self._enter_game(st)
        for _ in range(20):                                # way more than any reachable max
            st.game_key("down")
            bd._wave_grid(80, 0.1, n_rows=5)
        max_line = st.line_len
        assert max_line > 0
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.line_len == max_line                      # can't extend past the panel bottom
        for _ in range(20):
            st.game_key("up")
            bd._wave_grid(80, 0.1, n_rows=5)
        assert st.line_len == 0                              # fully retracted, never negative

    def test_line_stows_on_quit_and_on_respawn(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.line_len > 0
        st.game_key("quit")
        bd._wave_grid(80, 0.2, n_rows=5)
        assert st.line_len == 0

    def test_catch_flashes_a_green_plus_one(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        st.creatures.append(_creature("🐟", x=float(bc + 1), y=float(hook_row)))
        lines = bd._wave_grid(80, 0.1, n_rows=5)
        assert st.score_flashes and st.score_flashes[0][0] == "+1"
        assert any("+1" in ln for ln in lines)

    def test_throw_flashes_a_red_minus_one(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_fish = 1
        st.game_key("throw")
        lines = bd._wave_grid(80, 0.1, n_rows=5)
        assert st.score_flashes and st.score_flashes[0][0] == "-1"
        assert any("-1" in ln for ln in lines)

    def test_score_flash_expires(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_fish = 1
        st.game_key("throw")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.score_flashes
        bd._wave_grid(80, 0.1 + bd._SCORE_FLASH_S + 0.2, n_rows=5)
        assert not st.score_flashes

    def test_monster_colors_are_warm_not_a_pastel_that_reads_blue(self):
        """2026-07 finding: the earlier fix (183/177) had a distinct RED channel
        from the water's teal/cyan palette but shared its high green+blue
        channels (both pastel colors had green AND blue >= 175, well within the
        water's own range), and was repeatedly still reported as reading
        blue-ish in practice. Every _WATER_PALETTES entry has green AND blue
        both >= 95 (its lowest channel value) -- a monster color with either
        channel BELOW that floor can't share hue-family with any water tone."""

        def _rgb(ansi256: int):
            # 16-231 is the 6x6x6 cube; steps are 0,95,135,175,215,255.
            steps = [0, 95, 135, 175, 215, 255]
            i = ansi256 - 16
            r, g, b = i // 36, (i // 6) % 6, i % 6
            return steps[r], steps[g], steps[b]

        for palette in bd._WATER_PALETTES.values():
            for c in palette:
                _, g, b = _rgb(c)
                assert g >= 95 and b >= 95   # sanity check on the premise itself

        for _char, _cols, color in bd._MONSTER_TYPES:
            r, g, b = _rgb(color)
            assert min(g, b) < 95, (
                f"monster color {color} = RGB({r},{g},{b}) has both green and blue "
                f">= 95 -- shares hue-family with every water palette tone, which "
                f"never goes below 95 on either channel"
            )

    def test_hud_reports_counters_and_clears_in_ambient(self):
        st = self._quiet()
        self._enter_game(st)
        bd._wave_grid(80, 5.0, n_rows=5)
        st.game_fish, st.game_shark_hits, st.game_horror_hits = 4, 2, 1
        hud = st.game_hud()
        assert "fish:4" in hud and "sharks:2" in hud and "horrors:1" in hud
        st.game_key("quit")
        bd._wave_grid(80, 5.1, n_rows=5)
        assert st.game_hud() == ""                 # ambient → no HUD

    def test_decode_keys_parses_arrows_throw_and_quit(self):
        assert bd._decode_keys(b"\x1b[C") == ["right"]
        assert bd._decode_keys(b"\x1b[D") == ["left"]
        assert bd._decode_keys(b"\x1b[B") == ["down"]
        assert bd._decode_keys(b"\x1b[A") == ["up"]
        assert bd._decode_keys(b" ") == ["throw"] and bd._decode_keys(b"f") == ["throw"]
        assert bd._decode_keys(b"q") == ["quit"]
        # a burst of presses, in order; unrelated bytes ignored
        assert bd._decode_keys(b"\x1b[C\x1b[C x\x1b[Dq") == ["right", "right", "throw", "left", "quit"]
        assert bd._decode_keys(b"\x1b[A\x1b[B") == ["up", "down"]

    def test_game_mode_boosts_spawns(self):
        bd._random.seed(0)
        st = self._quiet()
        self._enter_game(st)
        mx = 0
        for i in range(40):
            st.last_spawn = -1e9                   # force the spawn gate each frame
            bd._wave_grid(80, i * 0.3, n_rows=5)
            mx = max(mx, len(st.creatures))
        assert mx > bd._MAX_CREATURES              # exceeded the ambient cap while playing

    def test_thrown_fish_lobs_up_then_sinks_away(self):
        st = self._quiet()
        self._enter_game(st)
        st.game_fish = 1
        st.game_key("throw")
        bd._wave_grid(80, 0.1, n_rows=5)
        assert len(st.bait) == 1 and st.bait[0].vy < 0    # lobbed upward (negative = up)
        for i in range(80):                                # ~4 s of flight — no threats to lure
            bd._wave_grid(80, 0.2 + i * 0.05, n_rows=5)
        assert not st.bait                                 # arced down, sank below the water, culled

    def test_early_game_spawn_is_guaranteed_fish(self):
        st = self._quiet()                                 # ambient spawns suppressed
        self._enter_game(st)
        st.game_spawn_n = 0
        st.creatures = []
        st.last_spawn = -1e9                               # force exactly one spawn this frame
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.game_spawn_n == 1                        # counted toward the guaranteed window
        assert st.creatures and all(c.char == "🐟" for c in st.creatures)  # ammo, not a threat

    # ── Collision: a shark/lurker must actually reach the boat, not strike from afar ──
    # y=2.5 -> int(y)=2, so boat_row=2 is exactly row-adjacent (distance 0) for these.
    def test_overlapping_shark_wrecks(self):
        st = self._quiet(); bc = self._enter_game(st)
        st.creatures = [_creature("🦈", x=float(bc), y=2.5, color=250)]   # on the hull
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert st.crashed_until and st.death_cause == "shark"

    def test_shark_two_cols_away_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc + 4), y=2.5, color=250); sh.vx = -6.0  # ≥2 cols off, closing
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until                        # too far — no strike even while closing

    def test_shark_one_col_away_and_closing_wrecks(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc + 3), y=2.5, color=250); sh.vx = -6.0  # 1 empty col, closing in
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert st.crashed_until and st.death_cause == "shark"

    def test_shark_one_col_away_but_moving_off_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc + 3), y=2.5, color=250); sh.vx = +6.0  # adjacent but fleeing
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until                        # not about to move in → safe

    def test_shark_column_adjacent_but_several_rows_away_does_not_wreck(self):
        """2026-07 finding: column adjacency alone previously wrecked the boat
        regardless of vertical distance -- a shark several rows away (e.g. deep
        underwater while the boat rides the surface) could sink the boat purely
        from column alignment, reading to the player as "caught from several
        spaces away." Row adjacency is now required too."""
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc), y=4.9, color=250)   # same column, far below (int(y)=4)
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=1)          # boat near the surface
        assert not st.crashed_until

    def test_shark_row_adjacent_one_row_off_still_wrecks(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc), y=2.9, color=250)    # int(y)=2, boat_row=1 -> distance 1
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=1)
        assert st.crashed_until and st.death_cause == "shark"

    # ── Horror: stalks the boat once it strays near, otherwise drifts its patch ──
    def test_horror_pursues_boat_when_close(self):
        st = self._quiet(); bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        # to the LEFT of the boat, within sense range, initially still
        m = bd._WaveCreature(char, cols, color, float(bc - 8), 4.0, 4.0, 0.0, 0.0, 0.0, 0.0)
        st.monsters = [m]
        for i in range(5):
            bd._wave_grid(80, 0.1 * (i + 1), n_rows=5)
        assert m.vx > 0.0 and abs(bc - m.x) < 8            # roused: moving toward the boat, closing in

    def test_horror_ignores_distant_boat(self):
        st = self._quiet(); bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        far = float(bc + bd._GAME_HORROR_SENSE + 6)        # beyond sense range
        m = bd._WaveCreature(char, cols, color, far, 4.0, 4.0, 0.5, 0.0, 0.0, 0.0)
        st.monsters = [m]
        bd._wave_grid(80, 0.1, n_rows=5)
        assert m.vx == 0.5                                 # out of range → drift unchanged, no pursuit

    # ── Crest glyph is smooth (no per-frame ≋/~ shimmer at the top wave level) ──
    def test_crest_glyph_index_is_temporally_stable(self):
        col = 12
        vals = [bd._crest_glyph_index(col, 0.1 * i) for i in range(20)]   # 2 s at playing refresh
        flips = sum(1 for a, b in zip(vals, vals[1:]) if a != b)
        assert flips <= 2, f"crest glyph flips {flips}x over 2s — that reads as shimmer"

    def test_crest_glyph_index_varies_across_row(self):
        row_vals = {bd._crest_glyph_index(c, 0.0) for c in range(20)}
        assert row_vals == {0, 1}                          # both glyphs used → texture preserved


class TestRespawnTimerFeature1:
    """2026-07-16: the wreck/respawn countdown was raised from 5.0s to 10.0s so
    there's actually enough time to read the flashing death banner + session
    stats before it clears."""

    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        return st

    def _enter_game(self, st):
        st.game_key("right")
        bd._wave_grid(80, 0.0, n_rows=5)
        return int(st.boat_manual)

    def test_crash_duration_is_ten_seconds(self):
        assert bd._GAME_CRASH_S == 10.0

    def test_death_banner_countdown_spans_the_full_ten_seconds(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0
        st.last_elapsed = 0.1
        assert "respawning in 10s" in st.game_hud()
        st.last_elapsed = 0.1 + bd._GAME_CRASH_S - 0.5    # near the very end of the countdown
        assert "respawning in 1s" in st.game_hud()
        # And it actually respawns once the full (longer) window elapses.
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        assert not st.game_on

    def test_death_flash_still_alternates_sensibly_over_the_longer_window(self):
        """_DEATH_FLASH_HZ toggles twice per Hz-second; over a 10s window that's
        many toggles -- still a clean, evenly-alternating flash between exactly
        the 2 configured colours, not stuck or corrupted by the longer duration."""
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0
        seen = set()
        for i in range(40):
            st.last_elapsed = 0.1 + i * (0.5 / bd._DEATH_FLASH_HZ)
            seen.add(st.game_hud_color())
        assert seen == set(bd._DEATH_FLASH_COLORS)


class TestLureChaseAndDiveSafety:
    """Feature 2 (2026-07-16): the thrown-fish lure now resolves as an animated
    chase -> catch -> dive-out (see `_bait_candidates`/`_advance_lure`) instead of
    an instant vanish. The single most safety-critical property: a shark/horror
    in the `chasing_bait` OR `diving` state must NEVER be able to wreck the boat
    or bite the hook, even if its chase/dive path geometrically crosses the
    boat's own cell -- narratively it's preoccupied with the decoy, not hunting
    the player."""

    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        return st

    def _enter_game(self, st):
        st.game_key("right")
        bd._wave_grid(80, 0.0, n_rows=5)
        return int(st.boat_manual)

    def test_chasing_shark_directly_overlapping_boat_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc), y=2.5, color=250)   # exactly on the hull
        sh.chasing_bait = True
        sh.lure_bait = bd._WaveCreature("🐟", 2, 220, float(bc), 2.5, 2.5, 0.0, 0.0, 0.0, 0.0)
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until

    def test_diving_shark_directly_overlapping_boat_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc), y=2.5, color=250)
        sh.diving = True
        sh.dive_speed = bd._LURE_DIVE_SPEED
        st.creatures = [sh]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until

    def test_chasing_horror_directly_overlapping_boat_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        m = bd._WaveCreature(char, cols, color, float(bc), 2.0, 2.0, 0.0, 0.0, 0.0, 0.0)
        m.chasing_bait = True
        st.monsters = [m]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until

    def test_diving_horror_directly_overlapping_boat_does_not_wreck(self):
        st = self._quiet(); bc = self._enter_game(st)
        char, cols, color = bd._MONSTER_TYPES[0]
        m = bd._WaveCreature(char, cols, color, float(bc), 2.0, 2.0, 0.0, 0.0, 0.0, 0.0)
        m.diving = True
        m.dive_speed = bd._LURE_DIVE_SPEED
        st.monsters = [m]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until

    def test_ordinary_shark_at_the_same_position_still_wrecks(self):
        """Sanity check on the tests above: a NORMAL (non-lured) shark at the
        exact same position DOES wreck the boat -- the immunity only applies
        while chasing_bait/diving, it isn't a blanket collision-check bug."""
        st = self._quiet(); bc = self._enter_game(st)
        st.creatures = [_creature("🦈", x=float(bc), y=2.5, color=250)]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert st.crashed_until

    def test_chasing_shark_does_not_bite_the_hook(self):
        st = self._quiet(); bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        sh = _creature("🦈", x=float(bc + 1), y=float(hook_row), color=250)
        sh.chasing_bait = True
        sh.lure_bait = bd._WaveCreature("🐟", 2, 220, float(bc + 1), float(hook_row),
                                        float(hook_row), 0.0, 0.0, 0.0, 0.0)
        st.creatures.append(sh)
        bd._wave_grid(80, 0.1, n_rows=5)
        assert not st.crashed_until

    def test_diving_horror_does_not_bite_the_hook(self):
        st = self._quiet(); bc = self._enter_game(st)
        st.game_key("down")
        bd._wave_grid(80, 0.1, n_rows=5)
        boat_row = min(int(_surf_at(bc, 0.1)), 3)
        hook_row = boat_row + st.line_len
        char, cols, color = bd._MONSTER_TYPES[0]
        m = bd._WaveCreature(char, cols, color, float(bc + 1), float(hook_row),
                             float(hook_row), 0.0, 0.0, 0.0, 0.0)
        m.diving = True
        m.dive_speed = bd._LURE_DIVE_SPEED
        st.monsters.append(m)
        bd._wave_grid(80, 0.1, n_rows=5)
        assert not st.crashed_until

    def test_finished_dive_removes_both_the_chaser_and_its_attached_bait(self):
        st = self._quiet(); bc = self._enter_game(st)
        sh = _creature("🦈", x=float(bc), y=2.5, color=250)
        bait = bd._WaveCreature("🐟", 2, 220, float(bc), 2.5, 2.5, 0.0, 0.0, 0.0, 0.0)
        sh.diving = True
        sh.dive_speed = bd._LURE_DIVE_SPEED
        sh.lure_bait = bait
        bait.chased_by = sh
        bait.bait_kind = "shark"
        st.creatures = [sh]
        st.bait = [bait]
        for t in range(60):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
        assert not st.creatures and not st.bait
        assert st.game_lured == 1


class TestDolphinMechanic:
    """Feature 3 (2026-07-16): dolphins are a distinct, NON-lethal nuisance --
    they linger near the boat while fishing, occasionally snack on nearby
    ambient fish, and can steal a thrown decoy fish (reusing the same
    chase-and-dive mechanic as Feature 2) before a real shark/horror gets to
    it -- which is itself an indirect danger to the player."""

    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        return st

    def _enter_game(self, st):
        st.game_key("right")
        bd._wave_grid(80, 0.0, n_rows=5)
        return int(st.boat_manual)

    def test_dolphin_does_not_wreck_the_boat_on_contact(self):
        st = self._quiet(); bc = self._enter_game(st)
        st.creatures = [_creature("🐬", x=float(bc), y=2.5, color=111)]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert not st.crashed_until

    def test_shark_still_wrecks_the_boat_even_with_an_unrelated_dolphin_nearby(self):
        """A dolphin's presence doesn't grant blanket immunity to a genuinely
        dangerous, unrelated shark at the same position."""
        st = self._quiet(); bc = self._enter_game(st)
        st.creatures = [
            _creature("🐬", x=float(bc + 3), y=2.5, color=111),
            _creature("🦈", x=float(bc), y=2.5, color=250),
        ]
        bd._game_collisions(st, 1.0, bc, boat_row=2)
        assert st.crashed_until and st.death_cause == "shark"

    def test_dolphin_steals_thrown_fish_before_a_more_distant_shark(self):
        """Race/priority: when both a dolphin and a shark are candidates for the
        same thrown bait, the CLOSER one claims it -- the dolphin here is right
        next to the throw while the shark is much further away, so the dolphin
        must win the race and the shark must be left undistracted."""
        st = self._quiet(); bc = self._enter_game(st)
        st.game_fish = 1
        st.creatures.append(_creature("🐬", x=float(bc + 2), y=2.5, color=111))
        st.creatures.append(_creature("🦈", x=float(bc + 8), y=2.5, color=250))
        st.game_key("throw")
        for t in range(60):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
        assert not any(c.char == "🐬" for c in st.creatures)   # dolphin dove off with the decoy
        assert st.session_dolphin_thefts == 1
        assert st.game_lured == 0                                # shark was NOT distracted
        assert any(c.char == "🦈" for c in st.creatures)         # ... and is still around

    def test_throwing_at_a_lone_dolphin_sends_it_away(self):
        """No shark/horror around -- throwing at a lingering dolphin should
        still send it away via the same lure mechanic."""
        st = self._quiet(); bc = self._enter_game(st)
        st.game_fish = 1
        st.creatures.append(_creature("🐬", x=float(bc + 2), y=2.5, color=111))
        st.game_key("throw")
        for t in range(60):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
        assert not any(c.char == "🐬" for c in st.creatures)
        assert st.session_dolphin_thefts == 1
        assert st.game_dolphin_thefts == 1

    def test_dolphin_lingers_near_the_boat_while_fishing(self):
        """While actively fishing, a dolphin drifting away from the boat should
        be nudged back toward it instead of just sailing off like an ordinary
        ambient creature would."""
        st = self._quiet(); bc = self._enter_game(st)
        dol = _creature("🐬", x=float(bc + 20), y=2.5, color=111)
        dol.vx = 3.0                       # drifting away, as an ordinary creature would
        st.creatures = [dol]
        dist0 = abs(dol.x - bc)
        for t in range(30):
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
        dist1 = abs(dol.x - bc)
        assert dist1 < dist0

    def test_dolphin_occasionally_eats_a_nearby_ambient_fish(self):
        """Cosmetic nuisance behaviour: a dolphin lingering next to ambient fish
        eventually despawns one of them (probabilistic -- seeded for a
        deterministic, non-flaky assertion)."""
        bd._random.seed(0)
        st = self._quiet(); bc = self._enter_game(st)
        st.creatures = [_creature("🐬", x=float(bc), y=2.5, color=111)]
        for i in range(3):
            st.creatures.append(_creature("🐟", x=float(bc + i), y=2.5, color=39))
        n0 = sum(1 for c in st.creatures if c.char == "🐟")
        for t in range(200):                       # generous window for a small per-frame chance
            bd._wave_grid(80, 0.1 + t * 0.1, n_rows=5)
        n1 = sum(1 for c in st.creatures if c.char == "🐟")
        assert n1 < n0


def _water_colors(phase, width=80, elapsed=3.0):
    """Water (background) ANSI-256 colours painted for a given phase, boat excluded."""
    import re
    _frozen_state(elapsed)                     # no spawns → only boat + water paint
    rows = bd._wave_grid(width, elapsed, bd._WAVE_ROWS, phase=phase)
    cols = {int(m) for r in rows for m in re.findall(r"38;5;(\d+)m", r)}
    cols.discard(231)                          # 231 = white boat hull, not water
    return cols


class TestSessionCumulativeStats:
    """Session-cumulative minigame stats (session_total_fish/session_shark_deaths/
    session_horror_deaths/session_best_survival[_cause]) must survive across every
    respawn this run -- unlike game_fish/game_shark_hits/game_horror_hits, which
    _game_begin() legitimately zeroes at the start of each new life."""

    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        return st

    def _enter_game(self, st):
        st.game_key("right")
        bd._wave_grid(80, 0.0, n_rows=5)
        return int(st.boat_manual)

    def test_fresh_state_has_zeroed_session_stats(self):
        st = _reset_anim()
        assert st.session_total_fish == 0
        assert st.session_shark_deaths == 0
        assert st.session_horror_deaths == 0
        assert st.session_best_survival == 0.0
        assert st.session_best_survival_cause == ""
        assert st.session_best_catch == 0

    def test_shark_deaths_accumulate_across_several_respawns(self):
        st = self._quiet()
        for _ in range(3):
            bc = self._enter_game(st)
            st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
            bd._wave_grid(80, 0.1, n_rows=5)
            assert st.crashed_until > 0
            # Respawn: jump past the crash timer, then arrow-key back in (this is
            # exactly the _game_begin() call the bug report says wrongly wiped the
            # per-life counters on every respawn -- session totals must not follow).
            bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
            assert not st.game_on
        assert st.session_shark_deaths == 3
        assert st.session_horror_deaths == 0
        # The per-life counter, by contrast, IS reset by the next _game_begin() and
        # reflects only the most recent (post-respawn) life, not the running total.
        assert st.game_shark_hits <= 1

    def test_horror_deaths_accumulate_across_several_respawns(self):
        st = self._quiet()
        char, cols, color = bd._MONSTER_TYPES[0]
        for _ in range(2):
            bc = self._enter_game(st)
            st.monsters.append(bd._WaveCreature(char, cols, color, float(bc), 4.0, 4.0,
                                                0.0, 0.0, 0.0, 0.0))
            bd._wave_grid(80, 0.1, n_rows=5)
            assert st.crashed_until > 0
            bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        assert st.session_horror_deaths == 2
        assert st.session_shark_deaths == 0

    def test_mixed_deaths_accumulate_independently(self):
        st = self._quiet()
        char, cols, color = bd._MONSTER_TYPES[0]
        # Life 1: shark.
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        st.creatures = []            # the dead shark doesn't vanish on its own -- clear it so
        st.monsters = []             # life 2 isn't ALSO wrecked by the same leftover shark
        # Life 2: horror.
        bc = self._enter_game(st)
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc), 4.0, 4.0,
                                            0.0, 0.0, 0.0, 0.0))
        bd._wave_grid(80, 0.1, n_rows=5)
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        assert st.session_shark_deaths == 1
        assert st.session_horror_deaths == 1

    def test_fish_caught_accumulate_across_respawns(self):
        st = self._quiet()
        for _ in range(2):
            bc = self._enter_game(st)
            st.game_key("down")
            bd._wave_grid(80, 0.1, n_rows=5)
            boat_row = min(int(_surf_at(bc, 0.1)), 3)
            hook_row = boat_row + st.line_len
            st.creatures.append(_creature("🐟", x=float(bc + 1), y=float(hook_row)))
            bd._wave_grid(80, 0.1, n_rows=5)
            # End this life by quitting (no death) so the next iteration can re-enter.
            st.game_key("quit")
            bd._wave_grid(80, 0.2, n_rows=5)
        assert st.session_total_fish == 2

    def test_best_survival_picks_the_max_and_records_its_cause(self):
        # NOTE: _enter_game() always arms the life at elapsed=0.0 (it hardcodes that
        # in its own _wave_grid call), so each life's timeline restarts at 0 rather
        # than accumulating real wall-clock time across respawns. To exercise a
        # "longer" life without walking the wave-phase clock forward by several real
        # seconds (which would also shift the boat/creature collision geometry
        # unpredictably), backdate game_t0 directly -- only the elapsed-vs-game_t0
        # delta at the moment of death matters for survival-duration bookkeeping.
        st = self._quiet()
        char, cols, color = bd._MONSTER_TYPES[0]

        # Life 1: shark, short life (0.1s).
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0 and st.death_cause == "shark"
        assert st.session_best_survival == 0.1
        assert st.session_best_survival_cause == "shark"
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        st.creatures = []
        st.monsters = []

        # Life 2: horror, backdated to a 5.1s life -- must become the new best.
        bc2 = self._enter_game(st)
        st.game_t0 -= 5.0
        st.monsters.append(bd._WaveCreature(char, cols, color, float(bc2), 4.0, 4.0,
                                            0.0, 0.0, 0.0, 0.0))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0 and st.death_cause == "horror"
        assert st.session_best_survival == 5.1
        assert st.session_best_survival_cause == "horror"
        bd._wave_grid(80, 0.1 + bd._GAME_CRASH_S + 0.5, n_rows=5)
        st.creatures = []
        st.monsters = []

        # Life 3: shark, but shorter (0.05s) than the recorded horror best -- must
        # NOT overwrite it.
        bc3 = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc3), y=2.5, color=250))
        bd._wave_grid(80, 0.05, n_rows=5)
        assert st.crashed_until > 0 and st.death_cause == "shark"
        assert st.session_best_survival == 5.1                 # unchanged, still the horror life
        assert st.session_best_survival_cause == "horror"

    def test_quit_while_alive_is_eligible_for_best_survival_tagged_quit(self):
        st = self._quiet()
        self._enter_game(st)
        bd._wave_grid(80, 3.0, n_rows=5)            # alive 3s, no death
        st.game_key("quit")
        bd._wave_grid(80, 3.1, n_rows=5)
        assert not st.game_on
        assert st.session_best_survival == 3.1
        assert st.session_best_survival_cause == "quit"
        assert st.session_shark_deaths == 0 and st.session_horror_deaths == 0

    def test_quit_during_respawn_countdown_does_not_double_record(self):
        """Quitting mid-death-countdown (already wrecked) must not re-record the life
        a second time under cause="quit" -- the crash itself already recorded it."""
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        assert st.crashed_until > 0
        assert st.session_best_survival_cause == "shark"
        best_before = st.session_best_survival
        st.game_key("quit")                          # quit while still in the crash countdown
        bd._wave_grid(80, 0.15, n_rows=5)
        assert not st.game_on
        assert st.session_best_survival == best_before
        assert st.session_best_survival_cause == "shark"   # not overwritten to "quit"
        assert st.session_shark_deaths == 1                # not double-counted

    def test_game_hud_surfaces_session_best_survival_while_playing(self):
        st = self._quiet()
        self._enter_game(st)
        st.session_best_survival = 42.0
        st.session_best_survival_cause = "shark"
        st.session_best_catch = 7
        hud = st.game_hud()
        assert "best:42s" in hud
        assert "best catch:7" in hud

    def test_game_hud_death_banner_surfaces_session_totals(self):
        st = self._quiet()
        bc = self._enter_game(st)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(80, 0.1, n_rows=5)
        hud = st.game_hud()
        assert "session sharks:1" in hud
        assert "horrors:0" in hud
        assert "best:" in hud
        assert "best catch:" in hud

    def test_best_catch_picks_the_max_across_lives_and_survives_respawn(self):
        """session_best_catch is the most fish landed in any SINGLE life this run --
        must track the max across lives, never get reset by a respawn (unlike the
        per-life game_fish counter), and must not shrink if a later life catches
        fewer fish than the recorded best."""
        st = self._quiet()

        def _catch_n_fish(n):
            bc = self._enter_game(st)
            st.game_key("down")
            bd._wave_grid(80, 0.1, n_rows=5)
            boat_row = min(int(_surf_at(bc, 0.1)), 3)
            hook_row = boat_row + st.line_len
            for _ in range(n):
                st.creatures.append(_creature("🐟", x=float(bc + 1), y=float(hook_row)))
                bd._wave_grid(80, 0.1, n_rows=5)
            st.game_key("quit")
            bd._wave_grid(80, 0.2, n_rows=5)

        # Life 1: catch 2 fish -> best becomes 2.
        _catch_n_fish(2)
        assert st.session_best_catch == 2

        # Life 2: catch 5 fish -> new best. The per-life counter was reset to 0 by
        # this life's _game_begin() (called inside _catch_n_fish -> _enter_game)
        # before any fish were caught, proving session_best_catch is independent
        # of the per-life counter's own reset.
        _catch_n_fish(5)
        assert st.session_best_catch == 5

        # Life 3: catch only 1 fish -> must NOT overwrite the recorded best of 5.
        _catch_n_fish(1)
        assert st.session_best_catch == 5


class TestDeepLurker:
    def _spawn_monster(self, x, width=80, n_rows=5):
        st = _frozen_state()
        char, cols, color = bd._MONSTER_TYPES[0]
        m = bd._WaveCreature(char, cols, color, float(x), float(n_rows - 1),
                             float(n_rows - 1), 0.0, 0.0, 0.28, 0.4)
        st.monsters.append(m)
        return st, char

    def test_lurker_renders_in_deep_rows_only_never_sky(self):
        st, char = self._spawn_monster(30.0)
        lines = bd._wave_grid(80, 10.0, n_rows=5)
        assert all(char not in lines[r] for r in range(bd._SKY_ROWS)), "lurker must stay out of the sky"
        assert any(char in lines[r] for r in range(bd._SKY_ROWS, 5)), "lurker should be in a deep row"

    def test_lurker_is_not_caught_by_boat_or_counted(self):
        # Place the lurker exactly on the boat's column; it lives on its own track,
        # so it must NOT be eaten and must NOT touch the fish-caught counter.
        st, char = self._spawn_monster(_boat_col(80, 10.0))
        bd._wave_grid(80, 10.0, n_rows=5)
        assert len(st.monsters) == 1        # unharmed by the boat
        assert st.boat_catch == 0           # never tallied as a fish

    def test_lurker_drifts_off_and_is_culled(self):
        st = _frozen_state(0.0)
        char, cols, color = bd._MONSTER_TYPES[0]
        st.monsters.append(bd._WaveCreature(char, cols, color, 78.0, 4.0, 4.0,
                                            0.5, 0.0, 0.28, 0.4))
        t = 0.0
        for _ in range(300):                # slow drift; give it ample time to exit
            t += 0.5
            bd._wave_grid(80, t, n_rows=5)
        assert len(bd._wave_anim.monsters) == 0

    def test_lurker_is_super_rare_and_capped(self):
        rng_state = bd._random.getstate()
        try:
            bd._random.seed(3)
            _reset_anim()
            t = 0.0
            for _ in range(4000):           # 2000 s simulated at the real interval
                t += 0.5
                bd._wave_grid(90, t)
                assert len(bd._wave_anim.monsters) <= bd._MAX_MONSTERS
        finally:
            bd._random.setstate(rng_state)


class TestWaterPalette:
    def test_each_phase_uses_only_its_own_teal_palette(self):
        for ph in (1, 2, 3):
            cols = _water_colors(ph)
            assert cols and cols.issubset(set(bd._WATER_PALETTES[ph]))

    def test_phases_are_visually_distinct(self):
        s1, s2, s3 = (_water_colors(p) for p in (1, 2, 3))
        assert s1 != s2 and s2 != s3 and s1 != s3

    def test_unknown_phase_falls_back_to_default(self):
        cols = _water_colors(None)
        assert cols and cols.issubset(set(bd._WATER_DEFAULT))


class TestPhaseTransitionRebasesSpawnTimers:
    """Regression (user-reported live during Phase 10, 2026-07-07): elapsed passed
    into _wave_grid is PHASE-relative (resets to ~0 on every phase change), but the
    spawn timers (last_spawn/last_bird_spawn/last_cloud_spawn/last_monster_spawn)
    live on the module-global _wave_anim state, which persists across phase
    transitions. Without rebasing them on a phase change, a timer left over from
    the OLD phase's large final elapsed value makes `since_spawn = elapsed -
    last_spawn` deeply negative in the new phase -- spawning silently stalls until
    the new phase has run as long as the previous phase did (observed: stuck for
    2+ hours into a DB-build phase after an hour-long screening phase)."""

    def test_spawn_timers_rebase_on_phase_change(self):
        st = _reset_anim()
        # Simulate being deep into phase 1: several spawns have happened, the last
        # one near the end of a long phase (elapsed=1000).
        bd._wave_grid(90, 1000.0, phase=1)
        st.last_spawn = 1000.0
        st.last_bird_spawn = 1000.0
        st.last_cloud_spawn = 1000.0
        st.last_monster_spawn = 1000.0

        # Phase transitions to phase 2; its own elapsed clock restarts near zero.
        bd._wave_grid(90, 5.0, phase=2)

        # The bug: without rebasing, these would still read 1000.0, making
        # since_spawn = 5.0 - 1000.0 = -995.0 (deeply negative -- no spawn for a
        # very long time). The fix: rebased to the new phase's elapsed (5.0).
        assert st.last_spawn == 5.0
        assert st.last_bird_spawn == 5.0
        assert st.last_cloud_spawn == 5.0
        assert st.last_monster_spawn == 5.0

    def test_spawn_timers_not_disturbed_within_the_same_phase(self):
        st = _reset_anim()
        bd._wave_grid(90, 10.0, phase=2)
        st.last_spawn = 50.0   # a spawn happened partway through phase 2
        bd._wave_grid(90, 60.0, phase=2)   # same phase, later frame
        # No phase change -> must NOT be rebased to 60.0; the real spawn history
        # is preserved so since_spawn is computed correctly.
        assert st.last_spawn == 50.0

    def test_since_spawn_is_never_negative_immediately_after_a_phase_change(self):
        st = _reset_anim()
        bd._wave_grid(90, 2760.0, phase=1)   # phase 1 ran a long time
        st.last_spawn = 2750.0                # last real spawn near its end
        bd._wave_grid(90, 1.0, phase=2)       # phase 2 barely started
        since_spawn = 1.0 - st.last_spawn
        assert since_spawn >= 0.0, (
            f"since_spawn={since_spawn} is negative right after a phase change -- "
            "spawning would stall until the new phase outlasts the old one"
        )


class TestPhaseTransitionRebasesFlashesAndGameTimers:
    """L5: catch_marks/score_flashes' "expire" entries and the hidden minigame's
    own game_t0/crashed_until/throw_ready_at timers use the identical
    absolute-elapsed-expiry pattern as the spawn timers above (TestPhase
    TransitionRebasesSpawnTimers), but were left out of that original rebase
    fix. Left un-rebased, a stale OLD phase's large elapsed value leaves each of
    these stuck relative to the new phase's near-zero elapsed: catch/score
    flashes would never clear (rendered for as long as the previous phase ran),
    the "alive" HUD clock would freeze at 0, and a pending post-crash respawn
    countdown would never resolve. Cosmetic-only (decorative TUI easter egg)."""

    def test_catch_marks_and_score_flashes_cleared_on_phase_change(self):
        st = _reset_anim()
        bd._wave_grid(90, 1000.0, phase=1)
        st.catch_marks = [(10.0, 2, 1000.3)]
        st.score_flashes = [("+1", 32, 1001.0)]

        bd._wave_grid(90, 5.0, phase=2)

        # Without the fix these expire values (~1000/1001) would stay far in the
        # future relative to the new phase's elapsed (5.0), so the filters
        # `m[2] > elapsed` / `f[2] > elapsed` would never drop them -- the
        # flashes would render stuck on screen for as long as the new phase
        # takes to reach elapsed=1000+.
        assert st.catch_marks == []
        assert st.score_flashes == []

    def test_game_t0_rebases_on_phase_change(self):
        st = _reset_anim()
        bd._wave_grid(90, 1000.0, phase=1)
        st.game_t0 = 990.0   # the current life began near the end of a long phase 1

        bd._wave_grid(90, 5.0, phase=2)

        # Without the fix, alive = last_elapsed(5.0) - game_t0(990.0) would be
        # deeply negative (clamped to 0 by max(0.0, ...)) -- the "alive" HUD
        # clock frozen at 0 until the new phase's elapsed reaches ~990.
        assert st.game_t0 == 5.0

    def test_throw_ready_at_rebases_on_phase_change(self):
        st = _reset_anim()
        bd._wave_grid(90, 1000.0, phase=1)
        st.throw_ready_at = 1002.0   # a throw cooldown was pending in phase 1

        bd._wave_grid(90, 5.0, phase=2)

        # Without the fix, elapsed(5.0) < throw_ready_at(1002.0) would stay True
        # for a very long time -- the HUD's "(reloading)" cooldown indicator
        # stuck on even though the real cooldown duration long since elapsed.
        assert st.throw_ready_at == 5.0

    def test_crashed_until_resolves_instead_of_staying_stuck_on_phase_change(self):
        st = _reset_anim()
        bd._wave_grid(90, 1000.0, phase=1)
        st.game_on = True
        st.boat_manual = 40.0
        st.crashed_until = 1003.0   # mid post-crash respawn countdown in phase 1

        bd._wave_grid(90, 5.0, phase=2)

        # Without the fix, crashed_until would still read 1003.0 -- far in the
        # future relative to the new phase's elapsed (5.0) -- so `elapsed >=
        # crashed_until` stays False and the wreck/death-banner view is stuck
        # showing until the new phase's elapsed reaches ~1003. With the fix,
        # crashed_until rebases to the new phase's elapsed and the pending
        # respawn resolves within this same frame.
        assert not st.crashed_until
        assert st.game_on is False

    def test_crashed_until_not_disturbed_when_inactive(self):
        st = _reset_anim()
        bd._wave_grid(90, 1000.0, phase=1)
        assert st.crashed_until == 0.0   # sanity: not crashed

        bd._wave_grid(90, 5.0, phase=2)

        # Must stay falsy -- rebasing an inactive 0.0 sentinel to a nonzero
        # elapsed value would fabricate a spurious "crashed" state out of thin air.
        assert st.crashed_until == 0.0


class TestWaveDisableSwitch:
    """FILLET_NO_WAVE (via the module-level _WAVE_DISABLED flag) must fully suppress
    the wave panel — some terminal multiplexers (GNU screen in particular) have buggy
    4-byte-UTF-8 handling for the astral-plane emoji glyphs used here, which can
    desync the footer's fixed-width column bookkeeping and garble the whole display."""

    def test_wave_panel_suppressed_when_disabled(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        monkeypatch.setattr(bd, "_WAVE_DISABLED", True)
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        lines = disp._build_footer_lines(160)
        assert not any("\033[38;5;" in ln for ln in lines), (
            "wave panel's ANSI-coloured glyphs must not appear when _WAVE_DISABLED is set"
        )

    def test_wave_panel_present_when_enabled(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        monkeypatch.setattr(bd, "_WAVE_DISABLED", False)
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        lines = disp._build_footer_lines(160)
        assert any("\033[38;5;" in ln for ln in lines), (
            "wave panel should render normally when _WAVE_DISABLED is not set (sanity check)"
        )


class TestGameHudRowColoring:
    """2026-07-15: the footer's row 5 (system resources, replaced by the game
    HUD while playing) was always plain/uncoloured text -- no visual sign the
    footer had switched modes at all, and the death banner had no alarm colour
    despite sitting below the wave panel where the actual action just happened."""

    def _quiet(self):
        st = _reset_anim()
        st.initialized = True
        st.last_tick = 0.0
        for a in ("last_spawn", "last_bird_spawn", "last_cloud_spawn", "last_monster_spawn"):
            setattr(st, a, 1e9)
        return st

    def test_hud_row_uncoloured_when_not_playing(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        monkeypatch.setattr(bd, "_WAVE_DISABLED", False)
        self._quiet()
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        lines = disp._build_footer_lines(160)
        # Row 5 is whichever line holds the RAM/CPU text (or is blank if neither
        # is available in this sandbox) -- assert the game's own light-blue HUD
        # colour never appears anywhere in the footer while ambient.
        assert not any(f"\033[38;5;{bd._GAME_HUD_COLOR}m" in ln for ln in lines)

    def test_hud_row_coloured_light_blue_while_playing(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        monkeypatch.setattr(bd, "_WAVE_DISABLED", False)
        st = self._quiet()
        st.game_key("right")
        bd._wave_grid(160, 0.1, n_rows=5)
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        lines = disp._build_footer_lines(160)
        colored = [ln for ln in lines if f"\033[38;5;{bd._GAME_HUD_COLOR}m" in ln]
        assert len(colored) == 1
        assert "MINIGAME" in _strip_ansi(colored[0])

    def test_hud_row_still_correctly_padded_when_coloured(self, monkeypatch):
        """The colour wrap must not desync the fixed-width column math that
        keeps this row's TEXT portion aligned with the wave panel graphic
        appended after it. Comparing whole-line len() to the terminal width w
        isn't reliable here -- the wave panel legitimately contains 2-column
        emoji (e.g. the boat ⛵) that count as 1 Python character but occupy 2
        terminal columns, so exact byte-length varies frame to frame depending
        on what's rendered. What must NOT vary is the fixed-width TEXT portion
        itself: exactly left_w (w - _WAVE_W) characters, identical to what the
        same plain text would produce with no colour at all -- a naive
        "colour before padding" bug would either truncate mid-escape-sequence
        or size the padding off the escaped (longer) string, corrupting this."""
        from fillet.batch_display import LiveBatchDisplay
        from fillet.batch_display import _WAVE_W

        monkeypatch.setattr(bd, "_WAVE_DISABLED", False)
        st = self._quiet()
        st.game_key("right")
        bd._wave_grid(160, 0.1, n_rows=5)
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        w = 160
        left_w = w - _WAVE_W
        lines = disp._build_footer_lines(w)
        hud_line = next(ln for ln in lines if "MINIGAME" in _strip_ansi(ln))
        text_portion = _strip_ansi(hud_line)[:left_w]
        expected = st.game_hud()[:left_w].ljust(left_w)
        assert text_portion == expected

    def test_hud_row_flashes_during_death_banner(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        monkeypatch.setattr(bd, "_WAVE_DISABLED", False)
        st = self._quiet()
        st.game_key("right")
        bd._wave_grid(160, 0.0, n_rows=5)
        bc = int(st.boat_manual)
        st.creatures.append(_creature("🦈", x=float(bc), y=2.5, color=250))
        bd._wave_grid(160, 0.1, n_rows=5)
        assert st.crashed_until > 0
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        lines = disp._build_footer_lines(160)
        hud_line = next(ln for ln in lines if "SHARK ATTACK" in _strip_ansi(ln))
        assert any(f"\033[38;5;{c}m" in hud_line for c in bd._DEATH_FLASH_COLORS)


class TestSeparatorLinesNeverExactlyTerminalWidth:
    """A plain-scrolling `print()`ed line that is EXACTLY as wide as the terminal is
    ambiguous to many terminal emulators' line-wrap tracking (did this line legitimately
    end there, or wrap?) — some drop the newline on copy/paste across that boundary,
    which is exactly what produced a live bug report: a full-width separator line got
    visually merged with the next line's text. Every scrolling banner separator must be
    at least 1 column narrower than the terminal width. (The footer's separator, drawn
    via absolute cursor positioning per row rather than sequential printing, is exempt —
    it has no such ambiguity and is deliberately not covered here.)"""

    def test_print_phase_header_separator_is_narrower_than_terminal(self, monkeypatch, capsys):
        import fillet.batch_display as bd

        monkeypatch.setattr(bd, "_tui_width", lambda: 100)
        bd.print_phase_header(1, 3, "Preprocess + Screen", 7)
        out = capsys.readouterr().out
        for line in out.splitlines():
            assert len(line) < 100, f"line is >= terminal width ({len(line)} chars): {line!r}"

    def test_print_tools_section_separator_is_narrower_than_terminal(self, monkeypatch, capsys):
        import fillet.batch_display as bd

        monkeypatch.setattr(bd, "_tui_width", lambda: 100)
        bd.print_tools_section(preprocess_tool="auto", screener="auto")
        out = capsys.readouterr().out
        for line in out.splitlines():
            assert len(line) < 100, f"line is >= terminal width ({len(line)} chars): {line!r}"


class TestFooterResizeScrollsRatherThanErases:
    """A terminal resize (growing or shrinking) must never ERASE a row range that
    could hold genuine log content -- neither \\033[J (erase-to-end-of-screen,
    unsafe if the size read was stale/wrong) nor a per-row \\033[2K loop over
    "old/new footer territory" computed from scroll_bottom arithmetic alone (an
    earlier fix, 5b87753): both can't tell stale footer glyphs apart from wanted
    log content sitting in the same rows at the moment of the resize. Live-reported
    recurrence, 2026-07-08 (confirmed triggered by a real `screen` attach, not a bad
    read): the per-row-clear fix still swallowed the Tools section, phase header,
    and a sample's full read-fate detail. Fix: mirror _setup_scroll_region()'s
    startup technique -- drop the region, park at the real screen's bottom, and
    push FOOTER_HEIGHT plain newlines. That's a genuine scroll: whatever was on
    screen moves into scrollback intact, with no row-identification needed.

    Two exceptions, both added after follow-up live reports the same day, that DO
    explicitly \\033[2K-clear a row range -- because both ranges are provably always
    footer-only territory, never real log content:
    1. Before the scroll: the OLD footer's own rows (old_bottom+1 ..
       old_bottom+FOOTER_HEIGHT). Only footer-drawing code ever writes below
       old_bottom (ordinary log output is capped above it by the DECSTBM region),
       so there's never real content to lose -- and it stops the footer's
       last-rendered frame (progress bars, wave glyphs, RAM/CPU line) from being
       preserved into permanent scrollback by the newline-push.
    2. After the scroll: the NEW footer's own rows (scroll_bottom+1 .. rows), using
       the just-confirmed FINAL geometry. Added because (1) alone still wasn't
       enough -- `screen` can reflow/rewrap already-committed rows during certain
       resizes, before this tick ever runs, so content can land somewhere (1)'s
       OLD-position math didn't anticipate. Clearing right where the footer is
       about to be drawn, regardless of how it got there, is unconditional and
       doesn't depend on modeling what `screen` did internally."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_resize_grow_scrolls_via_newlines_not_erase(self, tmp_path, monkeypatch):
        # Isolate from the wall-clock settle requirement (_RESIZE_SETTLE_SEC) added
        # alongside the tick-count debounce -- this test's own purpose is the tick-count
        # mechanics/row-clearing/print-ordering, exercised here with no real elapsed time
        # between synchronous _draw_footer() calls; the settle-time behavior itself is
        # covered separately by TestFooterResizeSettleTime.
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import FOOTER_HEIGHT

        disp, writes = self._make_disp(tmp_path)
        # Simulate an existing session at 40 rows -> old scroll_bottom = 40 - 8 = 32.
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        writes.clear()
        # Resize taller: 60 rows -> new scroll_bottom = 60 - 8 = 52. Debounced: the
        # same new size must be read on _RESIZE_CONFIRM_TICKS consecutive ticks
        # before it's acted on.
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()
        assert disp._scroll_bottom == 32, "a resize must not take effect on its first sighting (debounce)"
        disp._draw_footer()
        assert disp._scroll_bottom == 32, "a resize must not take effect on its second sighting either (debounce)"
        writes.clear()
        disp._draw_footer()
        assert disp._scroll_bottom == 52
        assert not any("\033[J" in w for w in writes), f"must never use \\033[J: {writes!r}"

        cleared_rows = {
            int(w.split(";")[0][2:]) for w in writes if w.endswith("\033[2K") and ";1H\033[2K" in w
        }
        assert cleared_rows == set(range(33, 41)) | set(range(53, 61)), (
            f"must clear exactly the OLD footer's own rows (33-40, before the scroll) "
            f"and the NEW footer's own rows (53-60, after the scroll) -- never more "
            f"(that would risk real content) or fewer (that would leave a stale frame "
            f"behind): {sorted(cleared_rows)}"
        )
        region_idx = writes.index("\033[1;52r")
        newlines_before_region = [w for w in writes[:region_idx] if w == "\n"]
        assert len(newlines_before_region) == FOOTER_HEIGHT, (
            f"expected {FOOTER_HEIGHT} plain newlines pushed before the new region is "
            f"established (to scroll whatever was on screen into scrollback), got "
            f"{len(newlines_before_region)}: {writes!r}"
        )
        assert writes[0] == "\033[r", "must drop the region before scrolling, or the push only scrolls within the OLD region"
        park_idx = writes.index("\033[60;1H")
        assert park_idx > 0, "must park at the bottom of the REAL current screen (60 rows) before pushing newlines"
        assert all(w == "\n" for w in writes[park_idx + 1:park_idx + 1 + FOOTER_HEIGHT])

    def test_resize_shrink_scrolls_via_newlines_not_erase(self, tmp_path, monkeypatch):
        # Isolate from the wall-clock settle requirement (_RESIZE_SETTLE_SEC) added
        # alongside the tick-count debounce -- this test's own purpose is the tick-count
        # mechanics/row-clearing/print-ordering, exercised here with no real elapsed time
        # between synchronous _draw_footer() calls; the settle-time behavior itself is
        # covered separately by TestFooterResizeSettleTime.
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import FOOTER_HEIGHT

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()
        assert disp._scroll_bottom == 52

        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 52, "a resize must not take effect on its first sighting (debounce)"
        disp._draw_footer()
        assert disp._scroll_bottom == 52, "a resize must not take effect on its second sighting either (debounce)"
        writes.clear()
        disp._draw_footer()
        assert disp._scroll_bottom == 32
        assert not any("\033[J" in w for w in writes)

        cleared_rows = {
            int(w.split(";")[0][2:]) for w in writes if w.endswith("\033[2K") and ";1H\033[2K" in w
        }
        assert cleared_rows == set(range(53, 61)) | set(range(33, 41)), (
            f"must clear the OLD footer's own rows (53-60, before the scroll) and the "
            f"NEW footer's own rows (33-40, after the scroll): {sorted(cleared_rows)}"
        )
        newlines = [w for w in writes if w == "\n"]
        assert len(newlines) == FOOTER_HEIGHT
        assert "\033[40;1H" in writes, "must park at the bottom of the REAL current (shrunk) screen"

    def test_first_ever_establishment_only_clears_the_new_footer_area(self, tmp_path, monkeypatch):
        """old_bottom == 0 on the very first call -- there's no prior footer to
        clear, and old_bottom+1 (row 1) is real screen territory, not footer
        territory, so the OLD-footer-clear step (exception 1) must not fire here.
        The NEW-footer-clear step (exception 2) legitimately still fires -- clearing
        the target rows right before the footer draws into them is harmless
        (nothing has ever been written there) whether or not there was a prior
        footer at all. Bare "\\033[{row};1H\\033[2K" writes (no trailing content)
        are the clear steps' unique signature -- the normal per-line footer content
        redraw always writes text immediately after its own \\033[2K."""
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))

        disp._draw_footer()

        assert disp._scroll_bottom == 32
        bare_clears = {
            int(w.split(";")[0][2:]) for w in writes
            if w.count("\033") == 2 and w.endswith("\033[2K")
        }
        assert bare_clears == set(range(33, 41)), (
            f"only the NEW footer's rows (33-40) may be cleared on the very first-ever "
            f"establishment -- nothing in the log region (1-32), since old_bottom==0 "
            f"means there is no OLD footer to justify touching anything there: "
            f"{sorted(bare_clears)}"
        )


class TestFooterResizeDebounce:
    """Live-reported recurrence, 2026-07-08: the per-row-clear fix above still wiped
    real log content, because the clear range itself is computed from whatever
    `_terminal_size()` just returned -- if that single read is transient/wrong (e.g.
    a one-off bad read across `screen` attach/detach), the resize-handling code acts
    on a size that was never real, regardless of how carefully the clear itself is
    bounded. A genuine resize is stable across successive reads by definition; a
    transient bad read isn't -- require the SAME new size on _RESIZE_CONFIRM_TICKS
    consecutive `_draw_footer()` ticks before treating it as real (raised from 2 to
    3 the same day, after footer-litter recurrences even with a 2-tick debounce in
    place -- suspected repeated/rapid resize events, e.g. multi-attach flapping,
    that 2 ticks wasn't always enough to filter out)."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_one_off_bad_read_is_ignored(self, tmp_path, monkeypatch):
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        # One-off bad read (e.g. transient OSError fallback), then back to the real size.
        # "\033[r" (unrestrict) is the resize-handling block's unique signature -- it
        # never appears in the ordinary per-tick footer-line redraw, which only ever
        # clears/writes individual lines already inside the footer, so checking for
        # its absence (rather than blanket-checking for \033[2K, which legitimately
        # appears on every normal tick for ANSI footer lines) isolates the resize path.
        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 24))
        disp._draw_footer()
        assert disp._scroll_bottom == 32, "a single bad read must never move scroll_bottom"
        assert not any(w == "\033[r" for w in writes), (
            f"a single bad read must not trigger the resize-clear path at all: {writes!r}"
        )

        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32
        assert not any(w == "\033[r" for w in writes), (
            "reverting to the stable size must not itself trigger the resize-clear path"
        )

    def test_sustained_resize_confirms_on_third_tick(self, tmp_path, monkeypatch):
        # Isolate from the wall-clock settle requirement (_RESIZE_SETTLE_SEC) added
        # alongside the tick-count debounce -- this test's own purpose is the tick-count
        # mechanics/row-clearing/print-ordering, exercised here with no real elapsed time
        # between synchronous _draw_footer() calls; the settle-time behavior itself is
        # covered separately by TestFooterResizeSettleTime.
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()
        assert disp._scroll_bottom == 32, "first sighting of a new size must not act on it yet"

        disp._draw_footer()
        assert disp._scroll_bottom == 32, "second sighting of a new size must not act on it yet either"

        disp._draw_footer()
        assert disp._scroll_bottom == 52, "the same new size seen three times in a row must be treated as real"

    def test_intermittent_size_never_confirms(self, tmp_path, monkeypatch):
        """A size that keeps changing (never repeating identically) must never be
        acted on, no matter how many ticks pass -- this is the scenario suspected
        behind the litter recurrences that motivated raising the debounce from 2
        to 3 ticks: rapid, non-identical size flapping (e.g. multi-attach) that a
        short debounce window wasn't reliably filtering out."""
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        sizes = [(100, 60), (95, 58), (100, 60), (98, 55), (100, 60)]
        for w, h in sizes:
            monkeypatch.setattr(disp, "_terminal_size", lambda w=w, h=h: (w, h))
            disp._draw_footer()
            assert disp._scroll_bottom == 32, (
                f"non-repeating sizes must never confirm, even after {len(sizes)} ticks"
            )


class TestFooterResizeSettleTime:
    """Live-reported recurrence (solo resize test, 2026-07-17): the project lead
    resized his terminal twice in one session -- the FIRST resize was clean, but
    the SECOND left footer glyphs stuck in the plain scrolling region even though
    the tick-count debounce (_RESIZE_CONFIRM_TICKS) had "confirmed" it. Tick count
    alone bounds how many _draw_footer() *calls* agree, not how much real
    wall-clock time has passed -- and _draw_footer() also fires directly from
    event-driven call sites (sample_starting/sample_done/...), which can occur in
    a rapid burst milliseconds apart. A resize can be "confirmed" by tick count
    before the terminal/multiplexer (`screen` does its own internal reflow) has
    actually finished repainting itself to match the new size, so writes issued
    against the just-read geometry land against a moving target. Fix: require
    _RESIZE_SETTLE_SEC of real elapsed time since the candidate size was first
    sighted, IN ADDITION to _RESIZE_CONFIRM_TICKS, before acting on it."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_tick_count_alone_does_not_confirm_before_settle_time_elapses(self, tmp_path, monkeypatch):
        import fillet.batch_display as bd

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 5.0)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        fake_now = [1000.0]
        monkeypatch.setattr(bd.time, "monotonic", lambda: fake_now[0])
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        # 3 ticks (>= _RESIZE_CONFIRM_TICKS), but with NO elapsed wall-clock time
        # between them -- must not confirm despite satisfying the tick count.
        for _ in range(5):
            disp._draw_footer()
            assert disp._scroll_bottom == 32, (
                "must not confirm a resize on tick count alone before "
                "_RESIZE_SETTLE_SEC of real time has passed"
            )

    def test_confirms_once_both_tick_count_and_settle_time_are_satisfied(self, tmp_path, monkeypatch):
        import fillet.batch_display as bd

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 1.0)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        fake_now = [2000.0]
        monkeypatch.setattr(bd.time, "monotonic", lambda: fake_now[0])
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()   # 1st sighting
        assert disp._scroll_bottom == 32
        fake_now[0] += 0.1
        disp._draw_footer()   # 2nd sighting, tick count satisfied but not settle time
        assert disp._scroll_bottom == 32, (
            "tick count reaching _RESIZE_CONFIRM_TICKS must not be enough on its own"
        )
        fake_now[0] += 2.0     # now past _RESIZE_SETTLE_SEC as well
        disp._draw_footer()
        assert disp._scroll_bottom == 52, (
            "once BOTH the tick count and the settle time are satisfied, the "
            "resize must be confirmed"
        )

    def test_a_new_candidate_size_resets_the_settle_clock(self, tmp_path, monkeypatch):
        """Flapping between two different candidate sizes must not let an old
        candidate's elapsed time carry over to a different new size."""
        import fillet.batch_display as bd

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 1.0)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        fake_now = [3000.0]
        monkeypatch.setattr(bd.time, "monotonic", lambda: fake_now[0])
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()
        fake_now[0] += 2.0  # plenty of settle time for THIS candidate, had it stuck around

        # A different candidate size appears -- must restart both the tick count
        # and the settle clock, not inherit the 2.0s already elapsed above (which
        # was for a DIFFERENT candidate, (100, 60), not this one).
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 70))
        disp._draw_footer()   # 1st sighting of (100, 70) -- resets the clock
        disp._draw_footer()   # 2nd sighting, still no elapsed time added
        assert disp._scroll_bottom == 32, (
            "must not confirm a brand-new candidate size just because a "
            "DIFFERENT candidate's settle clock had already expired earlier"
        )

    def test_confirmed_resize_forces_a_full_row_clear_not_an_incremental_patch(self, tmp_path, monkeypatch):
        """Per the project lead's explicit request: don't incrementally patch/
        reflow the existing footer in place on a confirmed resize -- make it
        fully disappear and redraw fresh. Every row of the NEW footer frame
        must get an unconditional bare '\\033[2K' clear immediately before its
        real content is written, not just a content-level rewrite that trusts
        ljust(w) padding to already be safe."""
        import fillet.batch_display as bd
        from fillet.batch_display import FOOTER_HEIGHT

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (40, 40))  # narrow: no wave panel
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        monkeypatch.setattr(disp, "_terminal_size", lambda: (40, 60))
        disp._draw_footer()
        disp._draw_footer()
        writes.clear()
        disp._draw_footer()  # confirmed on this tick
        assert disp._scroll_bottom == 52

        bare_clears = {
            int(w.split(";")[0][2:]) for w in writes
            if w.count("\033") == 2 and w.endswith("\033[2K")
        }
        new_footer_rows = set(range(53, 53 + FOOTER_HEIGHT))
        assert new_footer_rows.issubset(bare_clears), (
            f"every row of the freshly-confirmed footer frame must get an "
            f"explicit bare clear before its content is (re)written, not an "
            f"incremental patch: expected {sorted(new_footer_rows)} subset of "
            f"{sorted(bare_clears)}"
        )


class TestFooterResizeColumnHardBlank:
    """Live-reported (Phase 11 / Patagonia run, 2026-07-22): a resize that only
    changes WIDTH (206x58 -> 174x58, height unchanged -- "[tui] terminal resized:
    206x58 -> 174x58") left stale wave-panel glyphs from the wider pre-resize
    frame visible past the new, narrower width, on the same footer rows (Phase,
    Stage bar, Total bar, RAM/CPU line). This happened on a process running code
    that already includes the row-based ghosting fix (commit b2baa77) and the
    full-row-clear-on-confirm behavior covered above
    (test_confirmed_resize_forces_a_full_row_clear_not_an_incremental_patch) --
    a DIFFERENT, column-scoped gap: every erase in the just_resized block is a
    bare `\033[2K`, which only erases "the entire line" as WIDE as the terminal
    itself currently believes a line to be. `_WAVE_DISABLED`'s docstring already
    documents that GNU screen, across many still-common versions, can misjudge
    these exact astral-plane fish/bird/boat emoji as 1 column wide instead of
    the 2 Fillet's own layout math assumes (`col += obj_w` in _wave_grid) --
    which can desync the terminal's own notion of a line's width after enough
    ticks of drift, so a bare `\033[2K` is not a reliable guarantee of reaching
    the real right edge. (Checked whether pyte reproduces this directly: it does
    not -- pyte's Screen.draw() is itself wcwidth-aware and advances the cursor
    by 2 columns for these glyphs exactly as Fillet assumes, so it doesn't have
    the specific incomplete-UTF-8-handling bug `_WAVE_DISABLED` documents for
    GNU screen; that bug is a property of the external multiplexer, not
    reproducible in a standards-compliant single-buffer emulator.)

    Fix: physically overwrite every footer row with literal space characters
    spanning the wider of the old/new committed width, with autowrap disabled
    (so an over-wide run can't spill onto the next row if the terminal is
    already the narrower size) -- the same "don't trust modeling what `screen`
    did internally" guarantee the row-clearing already relies on, extended
    from rows to columns."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_width_only_shrink_hard_blanks_every_footer_row_to_the_old_width(self, tmp_path, monkeypatch):
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import FOOTER_HEIGHT

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (206, 58))
        disp._draw_footer()
        assert disp._scroll_bottom == 50   # 58 - FOOTER_HEIGHT(8)
        assert disp._last_w == 206

        monkeypatch.setattr(disp, "_terminal_size", lambda: (174, 58))
        disp._draw_footer()   # 1st sighting -- debounced, no paint
        disp._draw_footer()   # 2nd sighting -- debounced, no paint
        writes.clear()
        disp._draw_footer()   # 3rd sighting -- confirmed this tick
        assert disp._scroll_bottom == 50, "height is unchanged by a width-only resize"
        assert disp._last_w == 174

        hard_blank = " " * 206   # max(old_w=206, new_w=174)
        hard_blanks = [w for w in writes if w == hard_blank]
        # The old-footer-rows loop and the new-footer-rows loop cover the SAME
        # physical rows on a width-only resize (height unchanged, so
        # old_bottom == scroll_bottom) -- both loops fire once per footer row.
        assert len(hard_blanks) == FOOTER_HEIGHT * 2, (
            f"expected {FOOTER_HEIGHT * 2} literal 206-column hard-blank writes "
            f"(one per footer row, per loop): got {len(hard_blanks)} -- stale "
            f"content past the new width has no guaranteed physical overwrite: "
            f"{writes!r}"
        )
        assert "\033[?7l" in writes, "autowrap must be disabled before the over-wide hard-blank writes"
        assert "\033[?7h" in writes, "autowrap must be restored after the hard-blank writes"
        blank_indices = [i for i, w in enumerate(writes) if w == hard_blank]
        lo = writes.index("\033[?7l")
        hi = writes.index("\033[?7h")
        assert lo < min(blank_indices), "autowrap must be disabled before the first hard-blank write"
        assert max(blank_indices) < hi, "autowrap must still be disabled for the last hard-blank write"

    def test_grow_resize_also_hard_blanks_using_the_new_wider_width(self, tmp_path, monkeypatch):
        """A grow (old_w < w) has no OLD wider content to hide, but the hard-blank
        must still size itself to the (now-larger) new width rather than skip
        itself or use a stale width -- covers the max(old_w, w) branch where
        w, not old_w, is the wider side."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import FOOTER_HEIGHT

        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()

        monkeypatch.setattr(disp, "_terminal_size", lambda: (150, 40))
        disp._draw_footer()
        disp._draw_footer()
        writes.clear()
        disp._draw_footer()
        assert disp._last_w == 150

        hard_blank = " " * 150   # max(old_w=100, new_w=150) == 150
        hard_blanks = [w for w in writes if w == hard_blank]
        assert len(hard_blanks) == FOOTER_HEIGHT * 2

    def test_no_resize_never_emits_hard_blank_or_touches_autowrap(self, tmp_path, monkeypatch):
        """Steady-state ticks (no resize at all) must not pay the hard-blank
        cost or touch autowrap -- both are scoped to the just_resized branch."""
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()

        writes.clear()
        disp._draw_footer()   # identical size again -- steady state, not a resize
        assert not any(w == "\033[?7l" for w in writes)
        assert not any(w == "\033[?7h" for w in writes)


class TestFooterResizeWriteAtomicity:
    """Live-reported (2026-07-22, throwaway `tui_resize_test` run, quick monitor
    reattaches -- width AND height changing together (174x58 -> 206x57), then
    height alone shortly after (206x57 -> 206x58)): an orphaned progress-bar
    fragment, disconnected from its own footer label, ended up baked into the
    scrolled-back log region with gaps around it, on code that already includes
    the column hard-blank fix above -- a distinct, more serious gap (real
    footer CONTENT leaking, not just decoration).

    Root cause: Python opens a TTY path in text mode with line_buffering=True
    by default (confirmed via a real pty: a plain `open(path, "w")` flushes on
    every embedded "\\n", independent of any explicit .flush() call) -- and
    `__init__` opened `/dev/tty` with no `buffering=` override at all. A
    confirmed resize's just_resized handling in _draw_footer() writes a burst
    of escape sequences including `for _ in range(FOOTER_HEIGHT): write("\\n")`
    -- under line buffering, each of those newlines is its own flush, i.e. its
    own write() syscall to the SAME physical terminal that ordinary log output
    (this process's stdout, and any subprocess's inherited stdout) is ALSO
    concurrently writing to via a different fd, with no OS-level ordering
    guarantee between the two. Every extra flush point is an extra window for
    a concurrent log line to land physically interleaved mid-burst. Fix: open
    with an explicit block buffer (buffering=1<<16) so the whole burst
    accumulates in userspace and reaches the kernel only at this method's own
    explicit .flush() calls (already present at every point content must
    actually become visible), not on every embedded newline.

    These tests drive a REAL pty pair, not the FakeTTY list-capture the other
    resize tests in this file use -- a plain list of captured strings has no
    concept of buffered-vs-flushed at all and can't distinguish this bug from
    its fix."""

    def _drain(self, master_fd):
        chunks = []
        while True:
            r, _, _ = select.select([master_fd], [], [], 0.0)
            if not r:
                break
            try:
                chunks.append(os.read(master_fd, 65536))
            except OSError:
                break
        return b"".join(chunks)

    def test_constructor_does_not_open_dev_tty_line_buffered(self, tmp_path, monkeypatch):
        """Exercises the REAL, unmodified __init__ (redirects only the "/dev/tty"
        path to a real pty slave) rather than reimplementing the open() call --
        a true regression test of the shipped constructor, not a restatement of
        the fix's own chosen buffer size."""
        from fillet.batch_display import LiveBatchDisplay

        master_fd, slave_fd = pty.openpty()
        slave_path = os.ttyname(slave_fd)
        os.close(slave_fd)   # LiveBatchDisplay's own __init__ re-opens this path

        real_open = open

        def _fake_open(path, mode="r", *a, **kw):
            if path == "/dev/tty":
                return real_open(slave_path, mode, *a, **kw)
            return real_open(path, mode, *a, **kw)

        monkeypatch.setattr(bd, "open", _fake_open, raising=False)

        disp = LiveBatchDisplay(n_samples=1, global_total=1, verbose=True)
        try:
            assert disp._owns_tty, "must have opened the redirected /dev/tty, not fallen back to stdout"
            assert disp._tty_out.line_buffering is False, (
                "must NOT be line-buffered -- a confirmed resize's own newline "
                "push would otherwise leak bytes to the real terminal one "
                "newline at a time, opening a window for concurrent log output "
                "(this process's stdout, or a subprocess's inherited stdout) "
                "to interleave mid-burst"
            )
        finally:
            disp._tty_out.close()
            os.close(master_fd)

    def test_confirmed_resize_burst_does_not_leak_bytes_before_its_own_flush(self, tmp_path, monkeypatch):
        """The concrete downstream property the buffering fix exists for: with
        the code's own explicit .flush() calls suppressed (so any bytes that
        DO reach the real terminal must have done so purely via the
        underlying stream auto-flushing, not because of a controlled flush
        point), a confirmed resize's write burst must not leak anything until
        the suppressed flush is finally allowed to run."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import LiveBatchDisplay

        master_fd, slave_fd = pty.openpty()
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        disp._tty_out = os.fdopen(slave_fd, "w", buffering=1 << 16)   # the fix's own buffering
        try:
            monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
            disp._draw_footer()
            self._drain(master_fd)

            # Suppress flush from BEFORE the pending debounce ticks start, not just
            # before the confirming tick -- _assert_protective_region() legitimately
            # calls .flush() of its own accord once _RESIZE_PROTECT_TICKS is reached
            # (a real, separate, correct code path, unrelated to this fix), and that
            # would otherwise flush the small amount buffered up to that point,
            # making the "nothing leaks before flush" assertion pass trivially/by
            # accident rather than actually exercising the confirmed-resize burst.
            real_flush = disp._tty_out.flush
            monkeypatch.setattr(disp._tty_out, "flush", lambda: None)

            monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
            disp._draw_footer()   # 1st sighting -- debounced, no paint
            disp._draw_footer()   # 2nd sighting -- debounced, no paint (protective-region flush suppressed)
            disp._draw_footer()   # 3rd sighting -- confirmed resize, full write burst
            leaked = self._drain(master_fd)
            assert leaked == b"", (
                f"a block-buffered /dev/tty must not leak any bytes to the real "
                f"terminal before an explicit flush -- got {leaked!r}"
            )

            real_flush()
            settled = self._drain(master_fd)
            assert settled != b"", "the buffered burst must still reach the terminal once flushed"
        finally:
            os.close(master_fd)

    def test_default_line_buffered_tty_leaks_bytes_despite_suppressed_flush(self, tmp_path, monkeypatch):
        """Characterizes the PRE-FIX behavior directly (Python's own default for
        a tty path, not this codebase's logic) so it keeps failing -- i.e. this
        test keeps DEMONSTRATING the leak -- if that default ever silently
        changes upstream, which would mean the fix's buffering= override is no
        longer doing anything."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import LiveBatchDisplay

        master_fd, slave_fd = pty.openpty()
        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        disp._tty_out = os.fdopen(slave_fd, "w")   # pre-fix default: line-buffered for a tty
        try:
            monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
            disp._draw_footer()
            self._drain(master_fd)

            monkeypatch.setattr(disp._tty_out, "flush", lambda: None)
            monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
            disp._draw_footer()
            disp._draw_footer()
            disp._draw_footer()   # confirmed resize, full write burst
            leaked = self._drain(master_fd)
            assert leaked != b"", (
                "expected the default line-buffered tty to leak bytes via its "
                "own auto-flush-on-newline behavior, independent of the "
                "(suppressed) explicit flush -- if this stops leaking, Python's "
                "own tty-open default has changed and the fix's buffering= "
                "override may no longer be necessary (but should stay, as a "
                "harmless, explicit guarantee rather than an implicit default)"
            )
        finally:
            os.close(master_fd)


class TestFooterMultiResizeSequenceRowMath:
    """Directly replays the literal reported sequence (2026-07-22, `tui_resize_test`
    throwaway run): 174x58 -> 206x57 (width AND height changing together) -> 206x58
    (height alone, in quick succession) -- through a DECSTBM-margin-aware terminal
    emulator (`pyte`), to check the confirmed-resize block's ROW/COLUMN targeting
    arithmetic itself (as opposed to the write-atomicity/buffering mechanism covered
    above) for a genuine bug specific to this back-to-back width+height-then-height
    pattern.

    `pyte.Screen` models DECSTBM scroll margins (`set_margins`/`self.margins`), used
    here to check that ordinary "log" writes and the footer's own writes land in
    non-overlapping row ranges throughout the sequence -- something the FakeTTY
    list-capture the other tests in this file use cannot check at all (it never
    renders anything, just records the literal strings written). `pyte.Screen.resize()`
    does NOT itself reset scroll margins on a dimension change (checked directly:
    unlike a real terminal/`screen`, pyte leaves `self.margins` untouched across
    `resize()`) -- so each simulated physical resize below explicitly also resets
    pyte's margins, standing in for the real terminal/multiplexer's own well-
    documented behavior of dropping DECSTBM on resize (see _RESIZE_PROTECT_TICKS'
    and _RESIZE_SETTLE_SEC's docstrings elsewhere in this file)."""

    def _resize_pyte(self, screen, w, h):
        screen.resize(h, w)
        screen.set_margins()  # model the real terminal's own margin-drop-on-resize

    def test_width_and_height_together_then_height_alone_keeps_log_and_footer_separated(self, monkeypatch):
        pyte = pytest.importorskip("pyte")
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        from fillet.batch_display import LiveBatchDisplay, FOOTER_HEIGHT

        screen = pyte.Screen(174, 58)
        stream = pyte.Stream(screen)

        class ForwardingTTY:
            def write(self, s):
                stream.feed(s)

            def flush(self):
                pass

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        disp._tty_out = ForwardingTTY()

        # Initial establishment at 174x58.
        self._resize_pyte(screen, 174, 58)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (174, 58))
        disp._draw_footer()
        assert disp._scroll_bottom == 50

        stream.feed("Extracting tier-sorted references (this is the slow step) ...\r\n")

        # Confirmed resize #1: width UP + height DOWN together (174x58 -> 206x57).
        self._resize_pyte(screen, 206, 57)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (206, 57))
        disp._draw_footer()   # 1st sighting
        disp._draw_footer()   # 2nd sighting
        disp._draw_footer()   # 3rd sighting -- confirmed
        assert disp._scroll_bottom == 49
        assert disp._last_w == 206

        stream.feed("Building shared LAST database ...\r\n")

        # Confirmed resize #2, in quick succession: height alone (206x57 -> 206x58).
        self._resize_pyte(screen, 206, 58)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (206, 58))
        disp._draw_footer()
        disp._draw_footer()
        disp._draw_footer()
        assert disp._scroll_bottom == 50
        assert disp._last_w == 206

        log_region = range(1, disp._scroll_bottom + 1)              # rows 1-50
        footer_region = range(disp._scroll_bottom + 1, 58 + 1)      # rows 51-58

        display = screen.display
        log_rows_with_footer_glyphs = []
        for row_1indexed in footer_region:
            text = display[row_1indexed - 1]
            if "Extracting tier-sorted" in text or "Building shared LAST" in text:
                log_rows_with_footer_glyphs.append(row_1indexed)
        assert not log_rows_with_footer_glyphs, (
            f"log lines must never end up inside the final footer's own rows: "
            f"{log_rows_with_footer_glyphs}"
        )

        footer_glyphs_in_log = []
        for row_1indexed in log_region:
            text = display[row_1indexed - 1]
            if "Stage" in text or "DB Build" in text or "Completed:" in text or "─" * 20 in text:
                footer_glyphs_in_log.append(row_1indexed)
        assert not footer_glyphs_in_log, (
            f"footer content (labels or the separator bars) must never end up "
            f"inside the final committed log region: {footer_glyphs_in_log}"
        )

        # The footer's own separator/label rows must actually be present exactly
        # once each, in the footer's own final rows -- not missing, not duplicated
        # elsewhere on screen.
        footer_text = "\n".join(display[r - 1] for r in footer_region)
        assert footer_text.count("Completed:") == 1
        assert "Initializing" in footer_text or "Stage" in footer_text
    """Live-reported (2026-07): after switching monitors back-to-back a few times in
    quick succession, footer fragments ended up baked into `screen`'s scrollback
    history. Root cause: every resize resets the terminal's DECSTBM scroll region,
    and the ONLY place the code re-established it was the debounced confirm path --
    which never runs during a rapid oscillation, because no single size is held long
    enough to confirm (_RESIZE_CONFIRM_TICKS + _RESIZE_SETTLE_SEC). With no region in
    force, ordinary log output scrolls the FULL physical screen and drags footer
    content into scrollback.

    Fix: a passive, geometry-preserving scroll-region defense keyed on
    _RESIZE_PROTECT_TICKS (consecutive ticks the physical size disagrees with the
    committed geometry, regardless of whether the disagreeing size is identical). It
    re-asserts a scroll region clamped to the smallest height seen during the flap,
    without ever moving the committed geometry, repainting the footer, or emitting
    the bare "\\033[r" unrestrict of the full resize-clear path -- so it must still
    IGNORE a single flaky/transient read (which reverts after one tick) exactly as
    before, while defending scrollback against a genuine sustained oscillation."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_sustained_oscillation_asserts_protective_scroll_region(self, tmp_path, monkeypatch):
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 45))
        disp._draw_footer()
        assert disp._scroll_bottom == 37  # 45 - FOOTER_HEIGHT(8)

        writes.clear()
        # A rapid monitor flap: sizes that never repeat identically (so the debounce
        # can never confirm any of them) but deviate from the committed 45 on every
        # tick -- a genuine sustained oscillation, not a one-off read.
        for h in [30, 40, 28, 44, 33, 41, 26, 43]:
            monkeypatch.setattr(disp, "_terminal_size", lambda h=h: (100, h))
            disp._draw_footer()

        # Committed geometry must be untouched -- nothing was ever confirmed.
        assert disp._scroll_bottom == 37, "an unconfirmed oscillation must never move committed geometry"

        region_sets = [w for w in writes if w.startswith("\033[1;") and w.endswith("r")]
        assert region_sets, f"expected a defensive scroll region during the oscillation: {writes!r}"
        bottoms = sorted({int(w[len("\033[1;"):-1]) for w in region_sets})
        # Every defensive boundary must fit inside the smallest screen it could be
        # facing and never exceed the committed footer top; the tightest one clamps
        # to the smallest height seen (26 rows -> 26 - 8 = 18).
        assert all(10 <= b <= 37 for b in bottoms), f"defensive region out of bounds: {bottoms}"
        assert min(bottoms) == 18, (
            f"defensive region must clamp down to the smallest height seen (26-8=18): {bottoms}"
        )
        # Must never fall through to the full resize-clear path's bare unrestrict.
        assert not any(w == "\033[r" for w in writes), (
            f"the passive defense must never emit the bare resize-clear unrestrict: {writes!r}"
        )

    def test_protective_region_shrink_blanks_the_newly_excluded_band(self, tmp_path, monkeypatch):
        """Live-reproduced via the pyte harness (scenario_D_log_order.py, random-
        fuzz stress run): during a sustained oscillation, _min_unstable_rows only
        shrinks (by design -- the terminal could revisit a small size at any tick),
        so the protective bottom can shrink from one assert to the next even while
        the terminal has since grown back tall. Whatever was last physically
        written to the rows that fall out of the new, smaller region (an earlier
        log line still mid-scroll-away) then sits there stale, ABOVE nothing and
        below the new margin -- and a raster top-to-bottom read sees fresh content
        from the smaller region before that stale leftover, which looks exactly
        like log lines rendering out of chronological order. Fix: when a
        protective assert shrinks the bottom margin further than the last one
        asserted, blank exactly the newly-excluded band."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 45))
        disp._draw_footer()
        assert disp._scroll_bottom == 37

        # First deviating tick: protective bottom clamps to 40-8=32.
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._last_protect_bottom == 32

        # A further dip: protective bottom must shrink again (28-8=20), and the
        # newly-excluded band (21..32, what the previous assert had protected)
        # must get an explicit bare clear so no stale content lingers there.
        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 28))
        disp._draw_footer()
        assert disp._last_protect_bottom == 20
        cleared_rows = {
            int(w.split(";")[0][2:]) for w in writes
            if w.count("\033") == 2 and w.endswith("\033[2K")
        }
        assert set(range(21, 33)).issubset(cleared_rows), (
            f"the band newly excluded by the shrink (21-32) must be blanked: {sorted(cleared_rows)}"
        )

        # Growing back tall (still not the committed size, so still oscillating)
        # must NOT touch anything -- the region only needs to shrink to stay
        # safe, and re-widening asserts no new bottom worth clearing.
        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 55))
        disp._draw_footer()
        assert disp._last_protect_bottom == 20, "min_unstable_rows must stay clamped to the smallest dip seen"
        assert not any(
            w.count("\033") == 2 and w.endswith("\033[2K") for w in writes
        ), f"re-widening while still oscillating must not blank anything new: {writes!r}"

    def test_single_deviating_read_asserts_protective_region_immediately(self, tmp_path, monkeypatch):
        """Revised 2026-07-22 (_RESIZE_PROTECT_TICKS lowered from 2 to 1): a single
        deviating tick is NOT a "flaky read" the way an unconfirmed COMMITTED-
        geometry candidate is (that debounce is separate -- see
        test_one_off_bad_read_is_ignored / _RESIZE_CONFIRM_TICKS). By the time
        _draw_footer() ever observes size_changed True, _terminal_size() has
        already filtered out actual read failures via _had_real_size -- what's
        left is always a size the terminal really just reported, and a real
        terminal drops its DECSTBM region THE INSTANT it physically resizes,
        whether or not that size holds for a second tick. Waiting for a second
        deviating tick before defending scrollback left every single resize's
        first tick undefended -- live-reproduced via a pyte-driven harness
        (scenario_D_log_order.py under /tmp/fillet_tui_repro/) as LOG lines
        landing physically out of order whenever ordinary log output was
        emitted during exactly that gap. The protective assert is passive/
        idempotent regardless, so firing it a tick earlier costs nothing."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 45))
        disp._draw_footer()
        assert disp._scroll_bottom == 37

        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 30))
        disp._draw_footer()  # exactly ONE deviating read
        assert disp._scroll_bottom == 37, "committed geometry must still be untouched"
        assert "\033[1;22r" in writes, (
            f"a single deviating tick must immediately assert a protective region "
            f"(clamped to this tick's 30-row screen: 30-8=22): {writes!r}"
        )
        assert not any(w == "\033[r" for w in writes), (
            "the passive defense must never emit the bare full resize-clear unrestrict"
        )

    def test_revert_to_committed_reasserts_the_committed_region(self, tmp_path, monkeypatch):
        """When the physical size bounces back to exactly the committed geometry, the
        resize back to it still reset the terminal's region on the way. The ordinary
        redraw never re-establishes it, so the committed region must be re-asserted
        (idempotent, and never the bare resize-clear unrestrict)."""
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 45))
        disp._draw_footer()
        assert disp._scroll_bottom == 37

        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 30))
        disp._draw_footer()  # a resize the terminal made (and is about to undo)

        writes.clear()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 45))
        disp._draw_footer()  # physical size bounces back to committed
        assert disp._scroll_bottom == 37
        assert "\033[1;37r" in writes, (
            f"reverting to committed still dropped the terminal region; the committed "
            f"region must be re-asserted: {writes!r}"
        )
        assert not any(w == "\033[r" for w in writes)


class TestResizeNoticePrintOrdering:
    """Live-reported recurrence (screenshot, 2026-07-16): the "[tui] terminal
    resized: ..." note appeared with a malformed size string (a stray
    fragment -- e.g. a fraction like "0/2" -- spliced into what should have
    been a plain integer row count). Root cause: `self._tty_out` is always a
    dedicated `open("/dev/tty", ...)` fd (see __init__), a DIFFERENT file
    descriptor from `sys.stdout`/`print()` regardless of whether --log-file
    is active. The OS gives no ordering guarantee between writes on two
    independent fds to the same terminal, so printing the notice via
    `print()` FIRST and then immediately following it with a whole burst of
    raw ANSI geometry writes on the OTHER channel (self._tty_out) let the two
    visually interleave on screen.

    Fix: flush self._tty_out (pushing every geometry byte out) and only THEN
    print the notice, once the new region is fully settled rather than
    mid-transition. This narrows (it can't fully eliminate, since the two
    channels are still independent) the splice window. Verified here by
    routing both channels through one shared, order-preserving event list."""

    def _make_disp(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay
        import fillet.batch_display as bd

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        events: list = []

        class FakeTTY:
            def write(self, s):
                events.append(("tty_write", s))

            def flush(self):
                events.append(("tty_flush", None))

        disp._tty_out = FakeTTY()

        def fake_print(msg, **kwargs):
            events.append(("print", msg))

        monkeypatch.setattr(bd, "print", fake_print, raising=False)
        return disp, events

    def test_notice_fires_after_tty_flush_not_before_the_geometry_writes(self, monkeypatch):
        # Isolate from the wall-clock settle requirement (_RESIZE_SETTLE_SEC) added
        # alongside the tick-count debounce -- this test's own purpose is the tick-count
        # mechanics/row-clearing/print-ordering, exercised here with no real elapsed time
        # between synchronous _draw_footer() calls; the settle-time behavior itself is
        # covered separately by TestFooterResizeSettleTime.
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, events = self._make_disp(monkeypatch)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()  # establish initial geometry: scroll_bottom = 32

        # Confirm a resize (debounced across _RESIZE_CONFIRM_TICKS identical ticks).
        monkeypatch.setattr(disp, "_terminal_size", lambda: (206, 57))
        disp._draw_footer()
        disp._draw_footer()
        events.clear()
        disp._draw_footer()
        assert disp._scroll_bottom == 57 - 8  # confirmed

        print_events = [i for i, e in enumerate(events) if e[0] == "print"]
        assert len(print_events) == 1, f"expected exactly one resize notice, got {events!r}"
        print_idx = print_events[0]

        # The notice must be the LAST thing to fire in this tick's resize
        # handling -- i.e. every tty_out write (the geometry reset burst) and
        # its flush must already have happened by the time the notice prints,
        # not interleaved before/among them.
        assert events[print_idx - 1][0] == "tty_flush", (
            f"notice must be printed immediately after an explicit tty_out flush, "
            f"not raced against still-buffered geometry writes: {events!r}"
        )
        tty_writes_after = [e for e in events[print_idx + 1:] if e[0] == "tty_write"]
        # Only the (unrelated) normal per-tick footer-line redraw may follow.
        assert not any(w == "\033[r" for _, w in tty_writes_after), (
            "no further resize-geometry writes should follow the notice"
        )

    def test_notice_text_has_correct_plain_integer_geometry(self, monkeypatch):
        # Isolate from the wall-clock settle requirement (_RESIZE_SETTLE_SEC) added
        # alongside the tick-count debounce -- this test's own purpose is the tick-count
        # mechanics/row-clearing/print-ordering, exercised here with no real elapsed time
        # between synchronous _draw_footer() calls; the settle-time behavior itself is
        # covered separately by TestFooterResizeSettleTime.
        monkeypatch.setattr(bd, "_RESIZE_SETTLE_SEC", 0.0)
        disp, events = self._make_disp(monkeypatch)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()

        monkeypatch.setattr(disp, "_terminal_size", lambda: (206, 57))
        disp._draw_footer()
        disp._draw_footer()
        events.clear()
        disp._draw_footer()

        notice = next(msg for kind, msg in events if kind == "print")
        assert notice == "  [tui] terminal resized: 100x40 -> 206x57"


class TestSetupScrollRegionParksCursorAtBottom:
    """_setup_scroll_region() runs once, AFTER the (unrestricted, full-screen-height)
    startup banner has already scrolled the terminal -- the visible rows at that point
    hold the banner's TAIL, not its start. Positioning the cursor at row 1 and letting
    subsequent print()s begin there overwrites that visible tail via direct cursor
    addressing instead of a real scroll, so the overwritten lines never reach
    scrollback -- they're just gone, mixed with whatever new content follows. Verified
    by direct reproduction in a live screen session, 2026-07-08: banner content from
    partway through the Samples list onward was replaced by blank rows once regular
    per-sample logging started. Cursor must park at the BOTTOM of the scroll region so
    the next newline triggers a genuine scroll instead."""

    def test_cursor_parked_at_scroll_bottom_not_row_one(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))

        disp._setup_scroll_region()

        assert disp._scroll_bottom == 32
        last_cursor_move = writes[-1]
        assert last_cursor_move == "\033[32;1H", (
            f"must park the cursor at the scroll region's LAST row (32;1H) so the next "
            f"newline scrolls naturally; got {last_cursor_move!r} instead"
        )


class TestSetupScrollRegionScrollsBannerTailBeforeClearing:
    """Parking the cursor at the scroll region's bottom (previous fix) wasn't enough:
    the "clear footer area" step runs BEFORE that parking and uses \\033[J, which
    erases whatever is currently sitting in those rows in place -- not via a scroll,
    so nothing erased this way reaches scrollback. Since the startup banner just
    printed at full (unrestricted) terminal height, its tail is exactly what's sitting
    in the soon-to-be-footer rows when this runs. Live-reported recurrence, 2026-07-08:
    Samples list cut off after a few entries, ~30 blank rows, then the footer -- with
    the log FILE (unaffected by any of this) showing everything correctly. Fix: emit
    FOOTER_HEIGHT plain newlines FIRST, while still unrestricted, so normal scroll
    semantics push the banner tail into scrollback before anything gets cleared."""

    def test_blank_lines_written_before_region_and_clear_escapes(self, monkeypatch):
        from fillet.batch_display import LiveBatchDisplay, FOOTER_HEIGHT

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))

        disp._setup_scroll_region()

        region_idx = writes.index("\033[1;32r")
        clear_idx = writes.index("\033[33;1H\033[J")
        assert region_idx < clear_idx

        newlines_before_region = writes[:region_idx]
        assert newlines_before_region.count("\n") == FOOTER_HEIGHT, (
            f"expected {FOOTER_HEIGHT} plain newlines written before the scroll "
            f"region is established (to scroll the banner tail into scrollback while "
            f"still unrestricted), got {newlines_before_region.count(chr(10))}"
        )
        assert all(w == "\n" for w in newlines_before_region), (
            "only plain newlines should precede the region/clear escapes -- no other "
            f"writes expected there, got {newlines_before_region!r}"
        )


class TestSamplesListUsesRealMetadataKeys:
    """print_batch_header()'s Samples list read `site_country`/`age_years_bp` off
    each sample dict, but batchmeta.load_batch_metadata() populates those fields as
    `country`/`age_BP` (confirmed via batchmeta.py:256-260) -- so the country and age
    were silently ALWAYS blank in the startup banner's Samples list, for every batch
    run ever, regardless of what the metadata sheet actually contained. Found during
    the 2026-07-08 audit while investigating why Yukon's 20kya samples never showed
    an age in the list. `age_BP` is stored as a raw string (batchmeta.py never casts
    it), so the fix must cast before applying the `:,` format spec or a real value
    raises ValueError instead of just being silently blank."""

    def test_samples_list_shows_country_and_age_from_real_keys(self, capsys):
        from fillet.batch_display import print_batch_header

        samples = [{
            "library_id": "garg_up",
            "site_name": "Bison Cave",
            "country": "Canada",
            "age_BP": "20000",
            "sample_type": "coprolite",
        }]
        print_batch_header(
            samples=samples, metadata_path="meta.tsv", outdir="/tmp/out",
            nodes_path="/tmp/nodes.dmp", blast_db_dir=None, kraken_db=None,
            regional_taxa=None, fossil_table=None, config=None,
            uniqueness_index=None, no_uniweight=True, threads=4, resume=True,
            use_shared_db=True, n_complete=0, n_screened=0,
        )
        out = capsys.readouterr().out
        assert "Bison Cave" in out
        assert "Canada" in out
        assert "20,000 BP" in out, f"age must render as '20,000 BP', got:\n{out}"


class TestScrollRegionDefersUntilRealTerminalSize:
    """A `screen` window that no client has ever attached to yet has no real size
    to report: /dev/tty opens but its ioctl query raises EBADF (confirmed live),
    so _terminal_size() falls through to its hardcoded (100, 24) last resort.
    Trusting that as real geometry on the very first setup call anchors the scroll
    region/footer at a tiny position -- once a real client finally attaches (e.g.
    Tyler or a second viewer on a different monitor), that shows up as the
    footer/animation transiently sitting in the middle of their much taller
    terminal before the next resize-detection tick corrects it. Live-reported,
    2026-07-08 ("when I first pop in, the animation is center screen, and then it
    reconfigures and goes to the bottom"). Fix: never establish or trust geometry
    from the (100, 24) fallback -- defer until a genuine reading arrives, so the
    very first frame anyone ever sees is already correct."""

    def _make_disp(self, tmp_path):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        writes: list = []
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: writes.append(s),
            "flush": lambda self: None,
        })()
        return disp, writes

    def test_setup_scroll_region_defers_when_no_client_attached(self, tmp_path, monkeypatch):
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_had_real_size", False)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 24))

        disp._setup_scroll_region()

        assert disp._scroll_bottom == 0, "must not establish geometry from the (100, 24) fallback"
        assert writes == [], "must write nothing to the terminal while no real size is available"

    def test_draw_footer_defers_when_no_client_attached(self, tmp_path, monkeypatch):
        disp, writes = self._make_disp(tmp_path)
        monkeypatch.setattr(disp, "_had_real_size", False)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 24))

        disp._draw_footer()

        assert disp._scroll_bottom == 0
        assert writes == []

    def test_first_real_reading_establishes_correct_geometry_immediately(self, tmp_path, monkeypatch):
        disp, writes = self._make_disp(tmp_path)

        # No client attached yet -- deferred, nothing written.
        monkeypatch.setattr(disp, "_had_real_size", False)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 24))
        disp._draw_footer()
        assert disp._scroll_bottom == 0
        assert writes == []

        # A real client attaches, reporting a genuine 57-row terminal.
        monkeypatch.setattr(disp, "_had_real_size", True)
        monkeypatch.setattr(disp, "_terminal_size", lambda: (196, 57))
        disp._draw_footer()
        assert disp._scroll_bottom == 49, (
            "the first genuine reading must establish correct geometry immediately -- "
            "no debounce delay, since nothing was ever established from a bad reading "
            "to begin with"
        )


class TestTerminalSizeRejectsTinyReadings:
    """A `screen` window that no client has attached to yet can report a real,
    successfully-read size that's just `screen`'s own small pre-attach default
    (observed live: 80x24, the classic VT100 default) rather than anything a human
    is actually looking at. The (100, 24)-on-query-failure case is already handled
    (_had_real_size False) -- but a SUCCESSFUL query returning something equally
    tiny wasn't being caught, so geometry got established at a ~16-row region for
    the whole run until a real client attached. Going from that to a much taller
    real terminal in one resize was live-confirmed to lose entire lines of real
    log content outright (not just misplace them) -- a `screen`-internal reflow
    limitation on a large single jump. Fix: treat any successfully-read row count
    below _MIN_SANE_ROWS as just as untrustworthy as a failed query."""

    def _make_disp(self):
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=2, global_total=2, verbose=False)
        disp._is_tty = True
        disp._owns_tty = True
        disp._tty_out = type("FakeTTY", (), {
            "write": lambda self, s: None,
            "flush": lambda self: None,
            "fileno": lambda self: 99,
        })()
        return disp

    def test_successful_but_tiny_reading_is_untrusted(self, monkeypatch):
        import fillet.batch_display as bd

        disp = self._make_disp()
        monkeypatch.setattr(bd.os, "get_terminal_size", lambda *a, **k: (80, 24))

        size = disp._terminal_size()

        assert size == (80, 24), "must still return the real reading -- only trust is affected, not the value"
        assert disp._had_real_size is False

    def test_successful_and_reasonably_sized_reading_is_trusted(self, monkeypatch):
        import fillet.batch_display as bd
        from fillet.batch_display import _MIN_SANE_ROWS

        disp = self._make_disp()
        monkeypatch.setattr(bd.os, "get_terminal_size", lambda *a, **k: (196, _MIN_SANE_ROWS))

        size = disp._terminal_size()

        assert size == (196, _MIN_SANE_ROWS)
        assert disp._had_real_size is True

    def test_just_below_threshold_is_untrusted(self, monkeypatch):
        import fillet.batch_display as bd
        from fillet.batch_display import _MIN_SANE_ROWS

        disp = self._make_disp()
        monkeypatch.setattr(bd.os, "get_terminal_size", lambda *a, **k: (196, _MIN_SANE_ROWS - 1))

        disp._terminal_size()

        assert disp._had_real_size is False


class TestStopTeardownLeavesNoStaleFooterContent:
    """Live-reported recurrence (screenshot, 2026-07-16/17): several lines in a
    completed batch's terminal output showed TWO unrelated fragments glued
    together mid-word with no space/newline, e.g.
    "Stats:    .../batch_stats.tsvcomplete  [00:08:52]" -- a static print()
    from print_batch_summary()/run_batch_pipeline() (which never erases-to-EOL)
    landing on a terminal row that still held trailing characters from the
    LIVE footer's last-rendered frame, because that row's OLD content was
    WIDER/TALLER than what stop()'s teardown re-wrote there.

    Root cause: stop() used to (a) trust self._scroll_bottom -- the last
    CONFIRMED geometry from _draw_footer()'s own resize debounce, which can
    lag the terminal's actual current size by several redraw ticks -- to
    compute where to park the cursor for its single scroll-triggering "\\n",
    and (b) rely entirely on that "\\n" happening to trigger a real scroll,
    with no explicit per-row erase of its own (unlike _draw_footer()'s
    confirmed-resize path, which already needs exactly this kind of
    belt-and-suspenders clearing -- see TestFooterResizeScrollsRatherThanErases
    above). Fix: force a full (non-differential) redraw + explicit erase-to-
    EOL on every row for the final draw, then re-measure the terminal FRESH
    (bypassing the debounce) and explicitly \\033[2K every row the footer
    could have touched -- covering both a larger stale OLD frame and a
    geometry read that drifted since the last confirmed tick."""

    def _make_disp(self, n_samples=2):
        disp = bd.LiveBatchDisplay(n_samples=n_samples, global_total=n_samples, verbose=True)
        disp._is_tty = True
        writes: list = []

        class FakeTTY:
            def write(self, s):
                writes.append(s)

            def flush(self):
                pass

        disp._tty_out = FakeTTY()
        disp._owns_tty = False  # don't try to .close() the fake
        disp._thread = None      # no real bg thread in these unit tests
        return disp, writes

    def _bare_clears(self, writes):
        """Row numbers that got an unconditional '\\033[{row};1H\\033[2K' write
        with nothing else appended (the force-full/defensive-clear signature,
        as opposed to a clear immediately followed by real row content)."""
        return {
            int(w.split(";")[0][2:]) for w in writes
            if w.count("\033") == 2 and w.endswith("\033[2K")
        }

    def test_force_full_clears_every_row_even_when_content_is_unchanged(self, monkeypatch):
        disp, writes = self._make_disp()
        # Narrower than _WAVE_W + 20 so the animated (time-varying) wave panel
        # is excluded from the footer content -- otherwise every row would
        # legitimately differ tick-to-tick regardless of this fix, making the
        # "unchanged content" premise below untestable.
        monkeypatch.setattr(disp, "_terminal_size", lambda: (40, 40))

        # Establish geometry + an initial full frame.
        disp._draw_footer()
        assert disp._scroll_bottom == 32
        assert disp._last_lines  # a frame was cached

        # The final, force_full draw must explicitly clear every one of the
        # FOOTER_HEIGHT rows, regardless of whether the differential cache
        # would otherwise consider that row's content unchanged.
        writes.clear()
        disp.stop()
        bare = self._bare_clears(writes)
        expected_rows = set(range(33, 33 + bd.FOOTER_HEIGHT))
        assert expected_rows.issubset(bare), (
            f"stop() must unconditionally erase every footer row it could have "
            f"touched, even when the differential cache thinks content is "
            f"unchanged: expected at least {sorted(expected_rows)}, got {sorted(bare)}"
        )

    def test_stop_clears_down_to_the_actual_current_bottom_after_an_unconfirmed_grow(self, monkeypatch):
        """A resize that happened but was never confirmed live (only ever
        sighted once or twice -- fewer than _RESIZE_CONFIRM_TICKS) leaves
        self._scroll_bottom stale. stop() must still reach every row down to
        the terminal's ACTUAL current size, not just the stale tracked one."""
        disp, writes = self._make_disp()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()
        assert disp._scroll_bottom == 32

        # Terminal grew to 60 rows, but this is the FIRST time stop() (or any
        # further _draw_footer tick) sees it -- far short of confirming a live
        # resize. self._scroll_bottom is still 32 at this point.
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        writes.clear()
        disp.stop()

        bare = self._bare_clears(writes)
        assert max(bare) >= 60, (
            f"stop() must clear all the way down to the terminal's real current "
            f"last row (60), not stop at the stale scroll_bottom+FOOTER_HEIGHT "
            f"(40): cleared rows went up to {max(bare) if bare else None}"
        )

    def test_stop_clears_the_old_larger_footprint_after_an_unconfirmed_shrink(self, monkeypatch):
        """Symmetric case: terminal shrank but the shrink was never confirmed
        live either. The stale (larger) footer footprint from before the
        shrink is exactly where old, wider content could still be sitting --
        stop() must clear at least that far even though the terminal is now
        smaller."""
        disp, writes = self._make_disp()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 60))
        disp._draw_footer()
        assert disp._scroll_bottom == 52

        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        writes.clear()
        disp.stop()

        bare = self._bare_clears(writes)
        assert max(bare) >= 60, (
            f"stop() must still clear the OLD (larger, pre-shrink) footer "
            f"footprint up to row 60 -- that's exactly where stale wider "
            f"content from before the shrink could be sitting: cleared rows "
            f"went up to {max(bare) if bare else None}"
        )

    def test_stop_erases_to_end_of_screen_after_parking_the_cursor(self, monkeypatch):
        disp, writes = self._make_disp()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))
        disp._draw_footer()

        writes.clear()
        disp.stop()

        assert "\033[r" in writes, "must reset the scroll region to full-screen"
        park_and_erase = "\033[40;1H\033[J\n"
        assert park_and_erase in writes, (
            f"must park at the real last row and erase-to-end-of-screen from "
            f"there as a final, geometry-independent safety net before the "
            f"trailing newline scroll: {writes!r}"
        )
        assert "\033[?25h" in writes, "must restore the cursor"

    def test_stop_join_uses_a_generous_timeout(self, monkeypatch):
        disp, _writes = self._make_disp()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))

        class FakeThread:
            def __init__(self):
                self.joined_with = None

            def join(self, timeout=None):
                self.joined_with = timeout

            def is_alive(self):
                return False

        disp._thread = FakeThread()
        disp.stop()

        assert disp._thread.joined_with is not None and disp._thread.joined_with >= 5, (
            f"join timeout must be a generous margin (>= 5s) above the redraw "
            f"loop's own ~0.5s tick interval, not the original 3s: "
            f"{disp._thread.joined_with!r}"
        )

    def test_stop_warns_if_the_redraw_thread_never_actually_stopped(self, monkeypatch):
        disp, _writes = self._make_disp()
        monkeypatch.setattr(disp, "_terminal_size", lambda: (100, 40))

        class StuckThread:
            def join(self, timeout=None):
                pass  # simulates a join() that timed out without the thread exiting

            def is_alive(self):
                return True

        disp._thread = StuckThread()

        warnings: list = []
        monkeypatch.setattr(
            bd.sys, "stderr",
            type("FakeStderr", (), {"write": lambda self, s: warnings.append(s), "flush": lambda self: None})(),
        )

        disp.stop()

        joined_text = "".join(warnings)
        assert "did not stop" in joined_text, (
            "stop() must surface a visible warning when the redraw thread is "
            "still alive after the join timeout, since that's exactly the "
            "precondition for a stale-footer/static-print race -- silently "
            f"proceeding would hide it: {warnings!r}"
        )


class TestAtomicPrintPreventsFooterRedrawInterleaving:
    """2026-07-21 finding: _draw_footer()'s resize-recovery path (a confirmed
    resize scrolls FOOTER_HEIGHT blank lines into scrollback, deliberately
    never erasing by row number -- see its own docstring) writes via
    self._tty_out, a SEPARATE file descriptor from the plain print()/
    sys.stdout calls scattered through batch.py's main loop, with no OS-level
    ordering guarantee between the two. If that scroll-push fires on the
    background redraw thread in between two sequential print() calls for one
    logical block (e.g. batch.py's per-sample "Output:/Site:/..." header),
    the pushed blank lines land physically between them -- looking like
    content went missing even though nothing was actually erased. `_bg_thread`
    already holds `self._lock` before calling `_draw_footer()`; `atomic_print`
    reuses that SAME lock so a caller's print block can never be interleaved
    by it."""

    def test_atomic_print_blocks_until_released(self):
        import threading
        import time as _time
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=1, global_total=1, verbose=False)
        acquired_order = []

        with disp.atomic_print():
            acquired_order.append("caller-holds-lock")

            def try_acquire():
                # Simulates _bg_thread's `with self._lock: ... _draw_footer()`
                # -- must block until the caller's atomic_print() block exits.
                with disp._lock:
                    acquired_order.append("background-thread-acquired")

            t = threading.Thread(target=try_acquire)
            t.start()
            _time.sleep(0.05)  # give the thread a chance to try (and be blocked)
            assert acquired_order == ["caller-holds-lock"], (
                "the background thread must NOT acquire the lock while "
                "atomic_print()'s block is still executing"
            )
        t.join(timeout=2)
        assert acquired_order == ["caller-holds-lock", "background-thread-acquired"]

    def test_atomic_print_reentrant_use_does_not_deadlock(self):
        """Sanity: using atomic_print() sequentially (not nested) works fine --
        this is how batch.py actually uses it, once per per-sample header."""
        from fillet.batch_display import LiveBatchDisplay

        disp = LiveBatchDisplay(n_samples=1, global_total=1, verbose=False)
        with disp.atomic_print():
            pass
        with disp.atomic_print():
            pass  # must not hang or raise
