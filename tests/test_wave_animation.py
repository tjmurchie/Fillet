"""Tests for the DB-build ocean-wave footer animation — the rare sky birds and
their food-web interactions (bird snatches surface fish; breaching shark/dolphin
snatches the low bird).  Birds fly in the top sky row and never touch the water."""

import fillet.batch_display as bd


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


def _water_colors(phase, width=80, elapsed=3.0):
    """Water (background) ANSI-256 colours painted for a given phase, boat excluded."""
    import re
    _frozen_state(elapsed)                     # no spawns → only boat + water paint
    rows = bd._wave_grid(width, elapsed, bd._WAVE_ROWS, phase=phase)
    cols = {int(m) for r in rows for m in re.findall(r"38;5;(\d+)m", r)}
    cols.discard(231)                          # 231 = white boat hull, not water
    return cols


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
