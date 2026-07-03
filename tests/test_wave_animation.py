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
        shark = _creature("🦈", x=30.0, y=2.5, color=250)   # swimming below, NOT jumping
        shark.jumping = False
        st.creatures.append(shark)
        bd._wave_grid(80, 10.0)
        assert len(st.birds) == 1               # safe unless the predator breaches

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
