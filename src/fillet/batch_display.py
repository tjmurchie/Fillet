"""
Live batch TUI — scroll-region sticky footer with scrolling sample output.

Architecture
------------
- A terminal scroll region (\033[1;{N}r) reserves the bottom FOOTER_HEIGHT
  rows for a persistent footer.  Normal output (Python prints + subprocess
  stdout) scrolls in the top region and never overwrites the footer — exactly
  like a tmux status bar.
- A background thread redraws the footer every 2 seconds unconditionally (no
  pausing during subprocess execution).
- Non-TTY fallback (piped / tee / nohup): periodic one-line status prints.
- Scales to 200+ samples: footer is fixed height, shows recent-5 only.

Footer layout (8 lines):
  ─────────────────────────────────────────────────────
  ● Phase 1/2: Preprocess + screen   (2 samples)
  Global  [████░░░░░░░░░░░░░░░░]  0/2  elapsed: 0s  ETA: warming up...
  Phase 1 [░░░░░░░░░░░░░░░░░░░░]  0/2  RAM: 45.2/2163 GB (2%)  CPU: 8%
  Active: ▶ garg_up   Stage 0: preprocessing   [0m 12s]
  Recent: (none yet)
  ─────────────────────────────────────────────────────
"""
from __future__ import annotations

import contextlib
import math
import os
import random as _random
import sys
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

_RECENT_MAX = 5
_BURNIN = 1
_REFRESH_SEC = 0.5
_FALLBACK_SEC = 30.0
FOOTER_HEIGHT = 8  # lines: top sep + 5 wave-augmented rows (label/bars/res/checklist) + bottom sep + blank
# Ticks a NEW terminal size must be read identically, in a row, before it's acted
# on as a real resize (see _draw_footer()'s debounce). A 2-tick debounce is not
# enough to filter out rapid, repeated resize events from something other than a
# clean one-shot size change (e.g. multi-attach flapping) -- footer content can
# leak into the scrolling log even with a defensive double-clear in place unless
# 3 consecutive identical ticks are required.
_RESIZE_CONFIRM_TICKS = 3
# Minimum WALL-CLOCK time (seconds) a candidate new size must have been pending
# before it's acted on, IN ADDITION TO _RESIZE_CONFIRM_TICKS -- a tick count
# alone doesn't bound real elapsed time, since _draw_footer() also fires
# directly from event-driven call sites (sample_starting/sample_done/...) that
# can occur in a rapid burst, not just from the ~2s-interval bg thread. Gives
# the terminal/multiplexer (`screen` reflows its own internal buffer on
# resize, which can measurably lag the SIGWINCH/ioctl-visible size change)
# a moment to actually finish repainting itself before this code starts
# issuing absolute-cursor writes against the new geometry -- a second resize
# arriving before that repaint finishes can leave footer glyphs stuck in the
# plain scrolling region even though the tick-count debounce alone had
# "confirmed" it.
_RESIZE_SETTLE_SEC = 1.0
# Consecutive ticks the raw physical terminal size may disagree with our committed
# geometry before we defensively re-assert a scroll region to keep ordinary log
# output confined.
#
# A single deviating tick "flanked by the committed size" could be treated as a
# transient/flaky ioctl read to ignore (see test_one_off_bad_read_is_ignored,
# which governs the COMMITTED-geometry debounce, not this one) -- but that
# reasoning does not hold for the scroll-region defense: by the time
# _draw_footer() ever sees size_changed True, _terminal_size() has already
# filtered out actual read failures via _had_real_size (see its docstring) --
# what remains is always a REAL size the terminal itself just reported, and real
# terminals drop their DECSTBM scroll region THE INSTANT they physically resize,
# whether or not that new size ends up holding for a second tick. A one-tick blip
# that reverts immediately still genuinely dropped the region for that one tick --
# there is nothing "flaky" about it to wait out. Leaving 1 full tick of every
# single resize undefended lets rapid resize bursts (e.g. monitor-switch events)
# cause LOG lines to land physically out of order in scrollback: a log line
# emitted during that undefended first tick scrolls the full, unconfined
# physical screen instead of the confined log region. This constant closes
# that gap.
# _assert_protective_region() is passive and idempotent -- it never touches
# committed geometry, never repaints the footer, and clamps to whatever size(s)
# have actually been seen -- so firing it on tick 1 as well costs nothing even in
# the case where the deviation really was a one-off blip that reverts next tick.
# This remains deliberately DECOUPLED from _RESIZE_CONFIRM_TICKS: confirming a new
# committed geometry (and repainting the footer there) still requires the full
# tick-count + settle-time debounce; this threshold only governs the passive
# scroll-region defense.
_RESIZE_PROTECT_TICKS = 1
# Below this row count, a terminal-size reading is treated as untrustworthy for
# establishing footer geometry, even when the OS query itself succeeds -- see
# _terminal_size()'s docstring. Covers `screen`'s own small pre-attach default
# (observed live: 80x24, the classic VT100 default) which a naive "did the query
# succeed" check can't tell apart from a real, human-sized terminal.
_MIN_SANE_ROWS = 30
_WAVE_W = 32       # visual columns the right-side wave panel occupies on rows 3-6
# The wave panel's creature/bird/monster/cloud glyphs are all non-BMP (astral-plane,
# >U+FFFF) emoji. Some terminal multiplexers — GNU screen in particular, across many
# still-common versions — have incomplete/buggy 4-byte-UTF-8 handling for this range:
# either misjudging the glyph as 1 column wide (vs. the 2 columns Fillet's own layout
# math assumes, per the `cols` field below) or corrupting the byte sequence outright.
# Either failure desyncs the fixed-width footer's column bookkeeping and can cascade
# into the "everything overlapping" garbling this flag exists to route around.
# Set FILLET_NO_WAVE=1 to disable the animation and fall back to a plain footer.
_WAVE_DISABLED = bool(os.environ.get("FILLET_NO_WAVE"))

# ---------------------------------------------------------------------------
# Ocean wave animation — multi-row sinusoidal wave with bobbing boat + creatures
# ---------------------------------------------------------------------------
_WAVE_ROWS = 5          # rows in the wave panel (footer lines 1-5)
_SKY_ROWS  = 1          # of those, this many top rows are pure sky (birds/clouds);
                        # the water keeps its original height, just shifted down

_WAVE_OMEGA_A = 0.30    # main wave spatial frequency (rad/char)
_WAVE_OMEGA_B = 0.18    # second-harmonic spatial frequency
_WAVE_SPEED_A = 1.2     # main wave scroll speed (rad/sec)
_WAVE_SPEED_B = 0.75    # second-harmonic scroll speed

# Water palettes (ANSI-256), one per pipeline phase.  Each tuple is a deep→crest
# TEAL gradient (deep water, mid, surface, foam, crest).  The shade shifts by phase
# — airy/light in phase 1, balanced in phase 2, deep/saturated in phase 3 — so the
# water colour itself signals which stage the run is in.  Pass phase to _wave_grid().
_WATER_PALETTES: Dict[int, Tuple[int, int, int, int, int]] = {
    1: (30, 37, 44, 87, 159),   # Phase 1 — bright shallow teal
    2: (23, 30, 37, 51, 123),   # Phase 2 — balanced mid teal (default)
    3: (23, 30, 44, 51,  87),   # Phase 3 — deep saturated teal
}
_WATER_DEFAULT = _WATER_PALETTES[2]
_PHASE_FADE_S  = 4.5    # seconds for a new phase's water colour to wash in from the left
_BOAT_CHAR   = "⛵"     # 2-column wide emoji

_BOAT_DRIFT_AMP   = 3.0   # columns — max horizontal drift of boat
_BOAT_DRIFT_OMEGA = 0.38  # rad/sec — period ≈ 16 s

# Sea creatures: (emoji, visual_cols, spawn_weight, min_speed, max_speed, ansi_color)
_CREATURE_TYPES: List[Tuple[str, int, float, float, float, int]] = [
    ("🐟", 2, 5.0, 1.0, 3.0,  39),   # common fish — blue
    ("🐠", 2, 2.0, 1.5, 3.5,  39),   # tropical fish — blue too (keeps
                                     # fish=blue/sharks=white/horrors=peachy-orange as one
                                     # clear, consistent 3-colour visual code)
    ("🐬", 2, 0.6, 2.5, 5.0, 111),   # dolphin — steel blue
    ("🦈", 2, 0.06, 4.0, 6.5, 250),  # shark — very rare, fast
    ("🐙", 2, 0.04, 0.3, 1.0, 225),  # octopus — extremely rare, slow. 225 (RGB
                                     # 255,215,255, near-white pale pink) is red-dominant,
                                     # not blue, so it doesn't blend into the teal water the
                                     # way a blue-dominant shade would; matches the "white
                                     # like the shark, or lighter purple" colour preference.
]
_PREDATORS = frozenset({"🦈"})
_MAX_CREATURES   = 2
_SPAWN_INTERVAL  = 140.0  # avg seconds between sea-creature spawns — calm (~1/10th of the
                          # old lively rate); capped at _MAX_CREATURES on screen at once

# Birds: (emoji, visual_cols, ansi_color).  Very rare fly-throughs across the sky
# (rendered in the top row only) — they glide edge-to-edge and never touch water.
_BIRD_TYPES: List[Tuple[str, int, int]] = [
    ("🐦", 2, 250),   # small bird — the usual sighting
    ("🦅", 2, 180),   # eagle — rarer
]
_BIRD_WEIGHTS        = (5.0, 1.0)   # relative pick weights, aligned with _BIRD_TYPES
_MAX_BIRDS           = 1            # at most one bird aloft at a time
_BIRD_SPAWN_INTERVAL = 120.0        # avg seconds between birds — a rare fly-through

# Bird food-web interactions (all by horizontal overlap near the surface/sky line):
#   • a bird snatches small fish riding at / leaping above the surface
#   • a breaching shark or dolphin can catch a low-flying bird
_BIRD_PREY       = frozenset({"🐟", "🐠"})   # fish a bird will snatch
_BIRD_PREDATORS  = frozenset({"🦈", "🐬"})   # leap out of the water to catch a bird

# Per-frame chance a creature LEAPS clear of the water when its bob would bring it up
# to the surface (otherwise it just holds one row below).  Dolphins breach eagerly and
# playfully; fish only occasionally flip above the crest; the octopus never jumps.
_JUMP_CHANCE = {"🐬": 0.05, "🐟": 0.006, "🐠": 0.006, "🦈": 0.012, "🐙": 0.0}
_JUMP_CHANCE_DEFAULT = 0.004

# When the boat lands a fish, a skull flashes briefly where it was — so a catch reads
# as "caught!" rather than the fish mysteriously vanishing.
_CATCH_FLASH_S   = 0.4    # seconds the marker lingers (a quick flash, not a lingering mark)
_CATCH_MARK_CHAR = "☠"    # text-presentation skull & crossbones: no variation selector (no
                          # tofu), 1 column, and it TAKES the fg colour so it can be tinted
                          # to the water and blend in (a colour emoji would ignore the code)

# ── Hidden minigame ────────────────────────────────────────────────────────────
# Press ← / → during a run to take the wheel: steer the boat.  Press ↓ to lower a
# fishing line beneath the boat and ↑ to raise it — the hook must directly touch a
# fish to land it, not just pass nearby.  Dodge sharks 🦈 and the deep lurkers 🦑/🐙:
# either one reaching the boat's own cell, OR biting the hook instead of a fish,
# wrecks the boat (a white wreck for a few seconds, then the animation resumes).
# Press q to quit back to ambient.
_GAME_BOAT_STEP        = 3.0    # columns the boat moves per arrow press
_GAME_SPAWN_INTERVAL   = 2.5    # much faster sea-creature spawns while playing
_GAME_MAX_CREATURES    = 6      # more creatures on screen while playing
_GAME_SHARK_WEIGHT     = 1.0    # sharks are a threat but not a swarm (fish still dominate)
_GAME_MONSTER_INTERVAL = 18.0   # horrors surface as a periodic hazard while playing
_GAME_HORROR_SENSE     = 16.0   # cols: a horror only notices the boat once it drifts this close
_GAME_HORROR_SPEED     = 2.4    # cols/s: top speed a roused horror creeps toward the boat (slow, evadable)
_GAME_HORROR_ACCEL     = 1.2    # per-sec easing toward pursuit speed — it looms/hovers, then closes in
_GAME_HORROR_RISE_ACCEL = 0.8   # per-sec easing of the horror's OWN depth toward the boat's row while
                                # hunting (and back toward the sea floor once out of range) -- without
                                # this it stays pinned to the very bottom, where an adjacent-CELL crash
                                # check (see _game_collisions) could never actually reach the boat.
_GAME_CRASH_S          = 10.0   # a wrecked boat sits this long (with a countdown), then respawns --
                                # gives enough time to actually read the flashing death banner +
                                # session stats before it clears.
_GAME_THROW_COOLDOWN_S = 2.0    # min seconds between fish throws
_GAME_THROW_UP         = 2.6    # initial lob velocity (rows/s) applied UPWARD, so bait arcs
_GAME_THROW_HSPEED     = 7.0    # horizontal throw speed (cols/s), toward the nearest threat
_GAME_GRAVITY          = 11.0   # rows/s² pulling the thrown fish back down until it sinks
_GAME_FIRST_FISH       = 10     # first N spawns of a game are always fish (guaranteed ammo)
_BAIT_BG               = 88     # dark-red cell behind the thrown fish → reads as dead/bloody
_DEATH_MARK_CHAR       = "💀"   # big colour skull on the boat when you die (vs the ☠ catch flash)
_GAME_DEATH_MSG        = {"shark":  "SHARK ATTACK!",
                          "horror": "CONSUMED BY AN ELDRITCH HORROR!"}
_HOOKABLE_FISH         = frozenset({"🐟", "🐠"})   # what the hook can actually land
_HOOKABLE_DANGER       = frozenset({"🦈"})          # hooking one of these wrecks the boat instead

# ── Thrown-fish lure: real chase-and-dive instead of instant resolution ────────
# A predator (shark/horror) OR a dolphin can "claim" an unclaimed thrown bait once
# it's close enough to notice it, then visibly chases it down, "catches" it (the
# decoy rides just above it, still flashing red), and dives straight down off the
# bottom of the screen. While chasing/diving, that creature is narratively out of
# the hunt -- collision/hook-bite checks against the boat must skip it entirely
# for the whole chase-to-exit duration (see the `chasing_bait`/`diving` flags on
# `_WaveCreature`, and the guards in `_game_collisions` + the hook-bite checks in
# `_wave_grid`). Dolphins reuse the exact same mechanic for a THEFT rather than a
# kill-threat being diverted (Feature 3): they compete with the player's own
# throw, so a dolphin can steal the bait before the real predator reaches it.
_DOLPHIN_CHAR         = "🐬"     # the dolphin's sprite char, shared with _CREATURE_TYPES/_JUMP_CHANCE
_LURE_TRIGGER_RADIUS  = 9.0      # cols: a predator/dolphin this close to an unclaimed bait notices it
_LURE_CATCH_DIST      = 1.5      # cols: how close a chaser must close to actually seize the bait
_LURE_CHASE_SPEED     = 8.0      # cols/s -- capped pursuit speed while closing on a claimed bait
_LURE_DIVE_SPEED      = 6.0      # rows/s -- straight-down exit speed once the decoy is caught
_LURE_ATTACH_DY       = -0.6     # rows: the caught decoy rides just above its carrier during the dive

# ── Dolphins: a distinct nuisance, not a kill-threat (Feature 3) ───────────────
# While the player is actively fishing, a dolphin lingers near the boat instead of
# just drifting past like an ordinary ambient creature, and occasionally "eats" a
# nearby ambient fish (a cosmetic nuisance, approximated probabilistically rather
# than an exact per-fish collision check). Dolphins never wreck the boat -- see
# `_game_collisions`, which only ever considers `_PREDATORS` and `state.monsters`.
_DOLPHIN_LINGER_RADIUS = 10.0    # cols: how close a dolphin tries to stay to the boat while lingering
_DOLPHIN_LINGER_ACCEL  = 1.0     # per-sec easing toward the linger-target velocity
_DOLPHIN_EAT_RADIUS    = 4.0     # cols: a lingering dolphin can snack on ambient fish this close
_DOLPHIN_EAT_CHANCE    = 0.02    # per-frame chance it actually does, per nearby fish (keeps this a
                                 # rare, cosmetic nuisance, not an instant vacuum)

# The minigame HUD replaces the footer's normal RAM/CPU row (row 5) with plain,
# uncoloured text -- easy to miss that the footer changed mode at all, and the
# death banner in particular sat far from the actual on-screen action with no
# visual alarm. game_hud_color() below picks the colour;
# _with_wave() applies it AFTER the row's fixed-width padding so the invisible
# escape bytes never skew the column alignment with the wave panel appended
# after this row.
_GAME_HUD_COLOR       = 117          # light/sky blue -- marks "this row is the game HUD now"
_DEATH_FLASH_COLORS   = (196, 226)   # bright red / bright yellow, alternated
_DEATH_FLASH_HZ       = 3.0          # toggles per second -- fast enough to read as "flashing"

# Fishing line: ↓ lowers it a row, ↑ raises it a row (max reach = bottom of the panel).
# Plain box-drawing/ASCII glyphs only (not emoji) -- this project has repeatedly hit
# terminal-multiplexer rendering bugs with astral-plane emoji glyphs (see _WAVE_DISABLED's
# own docstring); a thin vertical line + hook has no such risk and reads clearly at 1
# column wide regardless of terminal/font.
_LINE_CHAR   = "│"
_HOOK_CHAR   = "J"
_LINE_COLOR  = 253    # near-white grey monofilament line
_HOOK_COLOR  = 220    # gold hook tip -- the one cell that actually matters, made to stand out

# "+1"/"-1" score flashes: fixed in the top-centre of the panel (not tied to the
# fish/boat position) so they're never clipped at an edge and read like a scoreboard
# blip, not something the player has to track down mid-scene.
_SCORE_FLASH_S      = 1.0
_SCORE_FLASH_CATCH  = ("+1", 46)     # bright green
_SCORE_FLASH_THROW  = ("-1", 196)    # bright red

# Deep-water horrors: an eldritch lurker that VERY rarely rises from the abyss along
# the bottom row, drifts slowly across, and sinks away.  Kept on its own track so it
# never interacts with the boat, fish, or birds — it just looms in the deep.
_MONSTER_TYPES: List[Tuple[str, int, int]] = [
    ("🦑", 2, 208),   # kraken / giant squid — bright orange, RGB(255,135,0). An earlier pastel
                      # lavender (183, RGB 215,175,255) had a distinct RED channel from the water
                      # palette's own teal/cyan family, but shared its high green+blue channels --
                      # still read as a "light cool" tone against bright water in practice (real,
                      # repeated live reports it still blended). A fully warm, saturated hue (zero
                      # green/blue) can't share ANY channel family with a palette that's always
                      # green≈blue and red-starved.
    ("🐙", 2, 199),   # abyssal octopus — hot pink, RGB(255,0,175). Same reasoning: distinct from
                      # both the water (which never has hue this warm) and the kraken's own orange.
]
_MONSTER_WEIGHTS        = (4.0, 1.0)   # relative pick weights, aligned with _MONSTER_TYPES
_MAX_MONSTERS           = 1            # at most one lurking at a time
_MONSTER_SPAWN_INTERVAL = 900.0        # avg seconds between sightings — a rare, ominous cameo

# Clouds: slow, ambient sky drift across the top row(s).  Purely decorative — they
# don't collide with anything.  More frequent than birds but still occasional.
# NOTE: use only variation-selector-FREE, unambiguous 2-column glyphs here — a glyph
# like "☁️" (U+2601 U+FE0F) renders the VS16 as a stray white "tofu" box on some
# terminals, which looked like a flickering artifact next to the clouds.
_CLOUD_TYPES: List[Tuple[str, int, int]] = [
    ("⛅", 2, 250),   # sun behind cloud (no variation selector → renders cleanly)
]
_CLOUD_WEIGHTS        = (1.0,)
_MAX_CLOUDS           = 2
_CLOUD_SPAWN_INTERVAL = 12.0        # avg seconds between clouds — lively default (see below)

_REFRESH_SEC = 0.5


class _WaveCreature:
    """A sea creature with independent horizontal + vertical movement."""
    __slots__ = (
        "char", "cols", "color",
        "x", "y", "base_y",
        "vx", "vy",
        "y_phase", "y_amp", "y_freq",
        "jumping", "jump_vy",
        "diving", "dive_speed",
        "chasing_bait", "lure_bait",
        "chased_by", "bait_kind",
    )

    def __init__(
        self, char: str, cols: int, color: int,
        x: float, y: float, base_y: float,
        vx: float, vy: float,
        y_amp: float, y_freq: float,
    ) -> None:
        self.char  = char
        self.cols  = cols
        self.color = color
        self.x     = float(x)
        self.y     = float(y)
        self.base_y = float(base_y)
        self.vx    = float(vx)    # cols/sec; positive = rightward
        self.vy    = float(vy)    # rows/sec; positive = downward; 0 = oscillating
        self.y_phase = _random.uniform(0.0, 6.28)
        self.y_amp   = float(y_amp)
        self.y_freq  = float(y_freq)
        self.jumping   = False
        self.jump_vy   = 0.0     # rows/sec during jump arc (negative = upward)
        self.diving    = False   # CHASER side: caught the bait, now diving straight down to exit
        self.dive_speed = 0.0    # CHASER side: rows/sec while diving

        # Lure-chase state (Feature 2/3). CHASER fields (a predator or dolphin that
        # may claim a thrown bait): `chasing_bait` is True while closing in on
        # `lure_bait` (before it's actually caught); `diving` (above) takes over once
        # caught. BAIT fields (the thrown fish itself): `chased_by` is the specific
        # creature that claimed it (None = still free-flying/unclaimed), and
        # `bait_kind` records whether that claim is a real predator being lured away
        # ("shark"/"horror") or a dolphin theft ("dolphin") -- resolved once the
        # chaser finishes its dive, to credit the right counter.
        self.chasing_bait = False
        self.lure_bait: Optional["_WaveCreature"] = None
        self.chased_by: Optional["_WaveCreature"] = None
        self.bait_kind = ""


class _WaveAnimState:
    def __init__(self) -> None:
        self.creatures: List[_WaveCreature] = []
        self.birds: List[_WaveCreature] = []
        self.clouds: List[_WaveCreature] = []
        self.monsters: List[_WaveCreature] = []
        self.last_spawn  = 0.0
        self.last_bird_spawn = 0.0
        self.last_cloud_spawn = 0.0
        self.last_monster_spawn = 0.0
        self.last_tick   = 0.0
        self.initialized = False
        self.boat_catch  = 0     # running tally of fish the boat has hauled in
        self.cur_phase   = None            # phase whose water palette is currently showing
        self.trans_from  = _WATER_DEFAULT  # palette being swept out during a phase change
        self.trans_t0    = 0.0             # elapsed at which the current colour sweep began
        self.catch_marks: List[Tuple[float, int, float]] = []  # (x, row, expire) skull flashes

        # Hidden minigame state (dormant until an arrow key is pressed).
        self.game_on = False               # steering the boat interactively
        self.boat_manual: Optional[float] = None   # player boat column (None = auto drift)
        self.game_t0 = 0.0                  # elapsed when the current life started
        self.game_fish = 0                  # fish landed this game
        self.game_shark_hits = 0
        self.game_horror_hits = 0
        self.crashed_until = 0.0            # elapsed until the wreck respawns (0 = alive)
        self.death_cause = ""              # "shark" / "horror" — drives the wreck banner
        self.last_elapsed = 0.0            # most recent frame time (for the HUD's "alive" clock)
        self.bait: List[_WaveCreature] = []  # thrown fish (dead-bait projectiles)
        self.throw_ready_at = 0.0          # elapsed when a throw is available again
        self.game_lured = 0                # predators lured away with thrown fish
        self.game_dolphin_thefts = 0       # fish stolen by a dolphin this life (Feature 3)
        self.last_dir = 1                  # last steer direction (+1 right / -1 left) → throw arc
        self.game_spawn_n = 0              # creature spawns since the game began (early = fish)
        self._game_dx = 0                  # queued horizontal moves from the input layer
        self._game_throw = False           # queued request to throw a fish
        self._game_quit = False            # queued request to leave game mode

        # Session-cumulative minigame stats: total across EVERY life played this whole
        # `fillet batch` process, never reset by a respawn. Unlike game_fish/game_shark_hits/
        # game_horror_hits above (which _game_begin() zeroes at the start of each new life,
        # for the live per-life HUD), these are only ever set here at process start and then
        # only incremented/updated by the actual scoring/death logic -- _game_begin() and
        # _game_end() must never touch them.
        self.session_total_fish = 0            # fish landed across every life this run
        self.session_shark_deaths = 0          # total shark deaths across every life this run
        self.session_horror_deaths = 0         # total horror deaths across every life this run
        self.session_best_survival = 0.0       # longest single-life survival (seconds) this run
        self.session_best_survival_cause = ""  # "shark" / "horror" / "quit" for that best life
        self.session_best_catch = 0            # most fish landed in a single life this run
        self.session_dolphin_thefts = 0        # total fish stolen by dolphins across every life this run

        # Fishing line: 0 = raised/stowed; N = hook sits N rows below the boat.
        # Only the hook's own cell (the line's tip) can land a fish or bite something
        # dangerous -- the line segments above it are cosmetic, not interactive.
        self.line_len = 0
        self._game_line_dy = 0             # queued vertical line moves (+1 down / -1 up)
        self.score_flashes: List[Tuple[str, int, float]] = []  # (text, color, expire) -- fixed position

    # ── Minigame control (called from the input layer; applied in _wave_grid) ──
    def game_key(self, key: str) -> None:
        """Feed a key event: 'left' / 'right' / 'down' / 'up' / 'throw' / 'quit'."""
        if key == "left":
            self._game_dx -= 1
        elif key == "right":
            self._game_dx += 1
        elif key == "down":
            self._game_line_dy += 1
        elif key == "up":
            self._game_line_dy -= 1
        elif key == "throw":
            self._game_throw = True
        elif key == "quit":
            self._game_quit = True

    def game_hud(self) -> str:
        """One-line HUD (emoji-free so it never disturbs the wave-panel alignment).

        Both branches below also surface the SESSION-cumulative best-survival time
        and best single-life catch count (neither ever reset by a respawn) alongside
        the per-life counters. Deliberately no
        emoji here even though the plain-text figures grew: this row is padded via
        _with_wave()'s `left[:left_w].ljust(left_w)`, which counts raw Python
        characters, not terminal display columns -- a double-width emoji character
        would silently throw that fixed-width math off by one column per glyph and
        desync this row from the wave panel appended right after it. The fuller
        session recap (session shark/horror totals, with icons) lives in the
        end-of-run print_batch_summary() instead, which is plain sequential
        print()s with no such fixed-width column budget to protect.
        """
        if not (self.game_on or self.crashed_until):
            return ""
        if self.crashed_until:                 # death banner + respawn countdown
            secs = max(1, int(self.crashed_until - self.last_elapsed + 0.999))
            msg = _GAME_DEATH_MSG.get(self.death_cause, "WRECKED!")
            return (f"  >>> {msg}   respawning in {secs}s ...   "
                    f"fish:{self.game_fish}  sharks:{self.game_shark_hits}  "
                    f"horrors:{self.game_horror_hits}"
                    f"  |  session sharks:{self.session_shark_deaths}"
                    f" horrors:{self.session_horror_deaths}"
                    f"  best:{self.session_best_survival:.0f}s"
                    f"  best catch:{self.session_best_catch}")
        alive = max(0.0, self.last_elapsed - self.game_t0)
        cd = "" if (self.last_elapsed >= self.throw_ready_at and self.game_fish > 0) else "  (reloading)"
        # Counters first so they are never clipped by the wave panel; controls hint last.
        return (f"  MINIGAME  fish:{self.game_fish}  alive:{alive:.0f}s  "
                f"sharks:{self.game_shark_hits}  horrors:{self.game_horror_hits}{cd}"
                f"  best:{self.session_best_survival:.0f}s"
                f"  best catch:{self.session_best_catch}"
                f"   ↓/↑=line  space=throw  q=quit")

    def game_hud_color(self) -> Optional[int]:
        """ANSI-256 colour for game_hud()'s text, or None for the row's usual
        (uncoloured) default. While actually playing, a light blue marks this
        row as "the game HUD now" -- plain text would otherwise be easy to
        miss as a mode change at all. During the death banner, the
        colour alternates between the 2 _DEATH_FLASH_COLORS so it actually
        draws the eye, since this row sits below the wave panel where the real
        action just happened and would otherwise be no more visually alarming
        than the ordinary RAM/CPU line it replaces."""
        if not (self.game_on or self.crashed_until):
            return None
        if self.crashed_until:
            idx = int(self.last_elapsed * _DEATH_FLASH_HZ) % len(_DEATH_FLASH_COLORS)
            return _DEATH_FLASH_COLORS[idx]
        return _GAME_HUD_COLOR


_wave_anim = _WaveAnimState()


def _game_begin(state: "_WaveAnimState", elapsed: float, auto_col: int) -> None:
    state.game_on = True
    state.boat_manual = float(auto_col)
    state.game_t0 = elapsed
    state.game_fish = 0
    state.game_shark_hits = 0
    state.game_horror_hits = 0
    state.game_lured = 0
    state.game_dolphin_thefts = 0
    state.crashed_until = 0.0
    state.death_cause = ""
    state.bait = []
    state.throw_ready_at = 0.0
    state.game_spawn_n = 0
    state.line_len = 0
    state.score_flashes = []


def _game_end(state: "_WaveAnimState") -> None:
    state.game_on = False
    state.boat_manual = None
    state.crashed_until = 0.0
    state.death_cause = ""
    state.bait = []
    state.line_len = 0


def _game_record_life_end(state: "_WaveAnimState", elapsed: float, cause: str) -> None:
    """Update the SESSION-cumulative stats when a life ends -- a shark/horror kill or a
    voluntary quit while still alive. Called once per life-ending event, from each of the
    three places a life can end: the two crash sites (_game_collisions' overlap check, and
    _wave_grid's hook-based shark/horror bite) and _game_step's quit-while-alive branch.

    Deliberately NOT called from (or folded into) _game_begin()/_game_end() -- those reset
    only the PER-LIFE counters (game_fish/game_shark_hits/game_horror_hits) that the live
    in-play HUD needs zeroed at the start of each new life. This function instead updates
    the separate session_* fields that must accumulate across every life this whole
    `fillet batch` process, so a respawn (or a fresh quit-and-resume) never wipes them.
    """
    if cause == "shark":
        state.session_shark_deaths += 1
    elif cause == "horror":
        state.session_horror_deaths += 1
    survival = max(0.0, elapsed - state.game_t0)
    if survival > state.session_best_survival:
        state.session_best_survival = survival
        state.session_best_survival_cause = cause
    # state.game_fish still holds the life that just ended -- _game_end() (called
    # right after this) doesn't touch it, and _game_begin() only zeroes it at the
    # START of the *next* life, so this is exactly this life's final catch count.
    if state.game_fish > state.session_best_catch:
        state.session_best_catch = state.game_fish


def _game_throw_fish(state: "_WaveAnimState", elapsed: float, boat_col: int, boat_row: int) -> None:
    """Throw a fish (costs 1 caught fish; on cooldown) toward the nearest threat as bait."""
    if (not state.game_on or state.crashed_until
            or state.game_fish < 1 or elapsed < state.throw_ready_at):
        return
    state.game_fish -= 1                                   # can't go below 0 (guarded above)
    state.throw_ready_at = elapsed + _GAME_THROW_COOLDOWN_S
    # Aim toward the nearest thing that could plausibly claim the bait -- a real
    # threat (shark/horror) OR a dolphin (Feature 3: throwing at a lingering
    # dolphin with no shark/horror around should still send it away).
    threats = [c.x for c in state.creatures if c.char in _PREDATORS or c.char == _DOLPHIN_CHAR]
    threats += [m.x for m in state.monsters]
    direction = 1
    if threats:
        nearest = min(threats, key=lambda x: abs(x - boat_col))
        direction = 1 if nearest >= boat_col else -1
    # Lob the fish: horizontal speed toward the threat, plus an upward kick (negative vy)
    # that gravity pulls back down over the next few frames — a visible arc, not a skim.
    state.bait.append(_WaveCreature(
        "🐟", 2, 220, float(boat_col), float(boat_row), float(boat_row),
        _GAME_THROW_HSPEED * direction, -_GAME_THROW_UP, 0.0, 0.0))
    text, color = _SCORE_FLASH_THROW
    state.score_flashes.append((text, color, elapsed + _SCORE_FLASH_S))


def _game_step(state: "_WaveAnimState", elapsed: float, width: int, auto_col: int) -> int:
    """Process queued input and return the boat's column for this frame.

    Ambient (no game): returns the drifting auto column.  In game mode: enters on the
    first arrow, steers with queued moves, freezes as a wreck after a crash, and returns
    to ambient once the wreck's respawn timer elapses.
    """
    dx = state._game_dx
    state._game_dx = 0
    if state._game_quit:
        state._game_quit = False
        if state.game_on and not state.crashed_until:
            # Quitting mid-life (not mid-death-countdown) still ends a real life the
            # player survived all the way to -- eligible for the session best-survival
            # record just like a shark/horror kill, tagged "quit" so the eventual
            # recap can say "your longest life ended because you quit, not because
            # you died." (A quit during the post-crash respawn countdown does NOT
            # re-record anything here -- that life's stats were already captured by
            # the crash itself.)
            _game_record_life_end(state, elapsed, "quit")
        _game_end(state)
    # Respawn: a wreck returns the animation to normal after its timer.
    if state.crashed_until and elapsed >= state.crashed_until:
        _game_end(state)
    # First arrow arms the game.
    if dx and not state.game_on and not state.crashed_until:
        _game_begin(state, elapsed, auto_col)
    if not state.game_on:
        return auto_col
    if state.crashed_until:                       # wrecked: boat frozen in place
        return int(max(2, min(width - 4, state.boat_manual)))
    if dx and state.boat_manual is not None:
        state.boat_manual += dx * _GAME_BOAT_STEP
    state.boat_manual = max(2.0, min(float(width - 4), state.boat_manual))
    return int(state.boat_manual)


def _decode_keys(data: bytes) -> List[str]:
    """Decode a raw terminal byte string into game key names.

    Recognises the ←/→/↑/↓ arrow escape sequences (ESC [ D/C/A/B) and q/Q (quit);
    everything else is ignored.  Returns keys in order so rapid presses all register."""
    keys: List[str] = []
    i, n = 0, len(data)
    while i < n:
        if data[i:i + 2] == b"\x1b[" and i + 2 < n:
            arrow = data[i + 2:i + 3]
            if arrow == b"C":
                keys.append("right")
            elif arrow == b"D":
                keys.append("left")
            elif arrow == b"B":
                keys.append("down")
            elif arrow == b"A":
                keys.append("up")
            i += 3
            continue
        if data[i:i + 1] in (b" ", b"f", b"F"):
            keys.append("throw")
        elif data[i:i + 1] in (b"q", b"Q"):
            keys.append("quit")
        i += 1
    return keys


_CREST_CHARS = "≋~"   # surface-crest glyphs, alternated by a smooth phase (see _crest_glyph_index)


def _crest_glyph_index(col: int, elapsed: float) -> int:
    """Index into _CREST_CHARS for the wave-surface glyph at (col, elapsed).

    Driven by a smooth traveling-wave phase (fine spatial alternation + a slow time drift)
    so the crest texture flows with the wave.  Deliberately NOT based on the fractional
    surface height: that fraction barely moves at wave peaks and dithers across its 0.5
    threshold, which made the top-crest ≋/~ cells shimmer frame-to-frame.
    """
    return int(0.7 * col - 0.6 * elapsed) % len(_CREST_CHARS)


def _game_collisions(state: "_WaveAnimState", elapsed: float, boat_col: int, boat_row: int) -> None:
    """In game mode, wreck the boat only when a shark/lurker actually reaches its cell.

    A strike needs BOTH dimensions adjacent -- column overlap/near-miss (as before: cells
    overlap the hull, OR it sits one empty column away AND is moving into the boat, about
    to step onto it next frame) AND the entity's own row within 1 of the boat's. Integer
    rendered cells are used so the strike matches exactly what's drawn on screen (float
    spans triggered it a column too early). Requiring row adjacency too fixes a real bug:
    a predator/horror many rows away (e.g. a horror looming at the sea floor while the
    boat rides the surface) could previously wreck the boat purely from column alignment,
    reading to the player as "caught from several spaces away."

    A predator/horror currently chasing or diving with a thrown-fish decoy (see the
    lure mechanic near `_bait_candidates`/`_advance_lure`) is EXCLUDED from this check
    entirely, even if its chase/dive path happens to cross the boat's own cell -- it's
    narratively preoccupied with the decoy, not hunting the player.
    """
    if not state.game_on or state.crashed_until:
        return
    b0, b1 = boat_col, boat_col + 2               # boat occupies rendered cells [b0, b1)

    def _strikes(x: float, cols: int, vx: float, y: float) -> bool:
        if abs(int(y) - boat_row) > 1:            # not row-adjacent -- can't reach the boat at all
            return False
        e0 = int(x); e1 = e0 + cols               # entity's rendered cells [e0, e1)
        if e0 < b1 and e1 > b0:                   # cells overlap the hull → direct hit
            return True
        if e0 >= b1:                              # entity to the RIGHT of the boat
            return (e0 - b1) <= 1 and vx < 0      # ≤1 empty col away AND moving left, into the boat
        return (b0 - e1) <= 1 and vx > 0          # to the LEFT, ≤1 away AND moving right, into the boat

    shark = any(_strikes(c.x, c.cols, c.vx, c.y)
                for c in state.creatures
                if c.char in _PREDATORS and not (c.chasing_bait or c.diving))
    horror = any(_strikes(m.x, m.cols, m.vx, m.y)
                 for m in state.monsters if not (m.chasing_bait or m.diving))
    if shark or horror:
        state.crashed_until = elapsed + _GAME_CRASH_S
        if horror:                                     # horror takes precedence for the banner
            state.game_horror_hits += 1
            state.death_cause = "horror"
        elif shark:
            state.game_shark_hits += 1
            state.death_cause = "shark"
        _game_record_life_end(state, elapsed, state.death_cause)


def _dolphin_linger(c: "_WaveCreature", boat_col: int, dt: float) -> None:
    """While the player is actively fishing, a dolphin gently orbits near the boat
    instead of just drifting past like an ordinary ambient creature (Feature 3):
    it eases toward the boat once it strays more than `_DOLPHIN_LINGER_RADIUS`
    away, and loiters with a gentle back-and-forth once it's close.  Purely a
    horizontal-velocity nudge -- the caller still applies `c.x += c.vx * dt` and
    the usual vertical bob afterward."""
    dx = boat_col - c.x
    if abs(dx) > _DOLPHIN_LINGER_RADIUS:
        target_vx = math.copysign(2.0, dx)      # swim back toward the boat's neighbourhood
    else:
        target_vx = 1.0 if int(c.y_phase) % 2 == 0 else -1.0   # loiter: gentle back-and-forth
    c.vx += (target_vx - c.vx) * min(1.0, _DOLPHIN_LINGER_ACCEL * dt)


def _bait_candidates(state: "_WaveAnimState") -> List[Tuple[str, "_WaveCreature"]]:
    """('shark' | 'horror' | 'dolphin', creature) for every predator, horror, or
    dolphin that isn't already busy chasing/carrying another bait -- the pool of
    things that can newly claim an unclaimed thrown fish this frame."""
    out: List[Tuple[str, "_WaveCreature"]] = []
    for c in state.creatures:
        if c.chasing_bait or c.diving:
            continue
        if c.char in _PREDATORS:
            out.append(("shark", c))
        elif c.char == _DOLPHIN_CHAR:
            out.append(("dolphin", c))
    for m in state.monsters:
        if m.chasing_bait or m.diving:
            continue
        out.append(("horror", m))
    return out


def _advance_lure(entity: "_WaveCreature", dt: float, n_rows: int) -> None:
    """Advance one frame of a chaser's lure-chase or dive-out (Feature 2/3).

    Chase phase (`chasing_bait`): steer toward the claimed bait's live position at
    a capped speed; once within `_LURE_CATCH_DIST` it "catches" the decoy and
    switches to the dive phase.  Dive phase (`diving`): drop straight down at
    `_LURE_DIVE_SPEED`, dragging the decoy along just above it (still flashing
    red, per its own render treatment) until it exits off the bottom of the
    screen -- the caller is responsible for noticing `entity.y > n_rows + 1` and
    removing both the chaser and its bait.
    """
    bait = entity.lure_bait
    if entity.chasing_bait:
        if bait is None:
            entity.chasing_bait = False        # defensive: nothing to chase after all
            return
        dx, dy = bait.x - entity.x, bait.y - entity.y
        dist = math.hypot(dx, dy)
        if dist <= _LURE_CATCH_DIST:
            entity.chasing_bait = False
            entity.diving = True
            entity.dive_speed = _LURE_DIVE_SPEED
            entity.vx = 0.0
            entity.vy = entity.dive_speed
        else:
            entity.vx = _LURE_CHASE_SPEED * dx / dist
            entity.x += entity.vx * dt
            entity.y += (_LURE_CHASE_SPEED * dy / dist) * dt
        return
    if entity.diving:
        entity.y += entity.dive_speed * dt
        if bait is not None:
            bait.x = entity.x                   # decoy rides along with its carrier,
            bait.y = entity.y + _LURE_ATTACH_DY  # just above it, all the way out


def _wave_grid(width: int, elapsed: float, n_rows: int = _WAVE_ROWS,
               phase: Optional[int] = None) -> List[str]:
    """Return n_rows ANSI-coloured strings forming a scrolling 2-D ocean wave.

    Row 0 = top (sky / crests).  Row n_rows-1 = bottom (deep water).
    Two-harmonic sine drives the wave surface.  The boat drifts horizontally
    and bobs with the surface.  Sea creatures have independent vertical
    oscillation and can rise from the deep or enter from the sides.
    """
    global _wave_anim
    state = _wave_anim
    state.last_elapsed = elapsed

    # Per-phase teal palette (deep→crest).  On a phase change the new palette washes in
    # from the LEFT over _PHASE_FADE_S behind a gently wavy front, rather than the whole
    # ocean flipping colour at once.  (First render / no phase change → no visible sweep.)
    new_pal = _WATER_PALETTES.get(phase, _WATER_DEFAULT)
    if phase != state.cur_phase:
        was_first_call = state.cur_phase is None   # capture before it's overwritten below
        state.trans_from = (_WATER_PALETTES.get(state.cur_phase, _WATER_DEFAULT)
                            if state.cur_phase is not None else new_pal)
        state.trans_t0 = elapsed
        state.cur_phase = phase
        # `elapsed` is PHASE-relative (resets to ~0 on every phase change, see the
        # ph_elapsed call site), but these timers persist on this module-global
        # state object across phase transitions. Without rebasing them here, a
        # phase change leaves e.g. last_spawn sitting at the OLD phase's large
        # final elapsed value while the new phase's elapsed count restarts near
        # zero -- since_spawn = elapsed - last_spawn goes deeply negative and
        # doesn't recover until the new phase has run for as long as the
        # previous phase did, silently stalling all spawning for potentially
        # hours on a long DB-build phase. Rebase on every phase change, not just
        # the very first call (state.cur_phase starts None, so this same branch
        # already covers first-call initialization too).
        state.last_tick  = elapsed
        state.last_spawn = elapsed
        state.last_bird_spawn = elapsed
        state.last_cloud_spawn = elapsed
        state.last_monster_spawn = elapsed
        # Same absolute-elapsed-expiry pattern affects the decorative catch/score
        # flash overlays and the hidden minigame's own timers: catch_marks/
        # score_flashes entries carry an "expire" elapsed value that a stale OLD
        # phase's large elapsed would leave far in the future relative to the new
        # phase's near-zero elapsed, so the flashes would never clear (stuck
        # rendered for as long as the previous phase ran), and the minigame's
        # game_t0/crashed_until/throw_ready_at would similarly appear stuck.
        # Unlike the spawn timers above, only do this on a REAL subsequent
        # transition (not the very first call, where state.cur_phase starts
        # None) -- these fields can hold a genuinely live, freshly-set state
        # (e.g. an active crash) established via direct _wave_grid(phase=None)
        # calls before the phase-aware caller's first call ever reaches here
        # with a real phase number, and that first real-phase call must not be
        # misread as "the previous phase's timers are stale" and cancel it.
        if not was_first_call:
            # Clear outright rather than trying to rebase each tuple's expire
            # field -- they're purely decorative, so losing at most
            # _CATCH_FLASH_S/_SCORE_FLASH_S seconds of an in-flight flash's
            # remaining display time is unobservable in practice.
            state.catch_marks = []
            state.score_flashes = []
            # game_t0 (life-start reference for the "alive" HUD clock) has the
            # same issue -- reset it to the new phase's baseline so the
            # survival clock doesn't freeze at 0 for as long as the previous
            # phase ran. Harmless when no game is in progress: _game_begin()
            # overwrites it unconditionally on the next life anyway.
            state.game_t0 = elapsed
            # throw_ready_at gates the fish-throw cooldown (`elapsed <
            # throw_ready_at` means "still reloading"); rebase so a cooldown
            # that was pending in the old phase doesn't appear to persist
            # until the new phase's elapsed catches up to the old phase's
            # much larger value.
            state.throw_ready_at = elapsed
            # crashed_until is falsy (0.0) while the boat is NOT wrecked --
            # only rebase it when it's already truthy (an active post-crash
            # respawn countdown), so a phase change never fabricates a
            # "crashed" state out of an otherwise-inactive 0.0 sentinel.
            if state.crashed_until:
                state.crashed_until = elapsed
        state.initialized = True
    sweep_frac = (1.0 if _PHASE_FADE_S <= 0
                  else min(1.0, max(0.0, (elapsed - state.trans_t0) / _PHASE_FADE_S)))
    old_pal = new_pal if sweep_frac >= 1.0 else state.trans_from
    colour_front = sweep_frac * width

    dt = min(elapsed - state.last_tick, 0.25)
    state.last_tick = elapsed

    if n_rows < 2:
        n_rows = 2

    # ── Wave surface ──────────────────────────────────────────────────────────
    # The water keeps its original amplitude but is positioned so the crests peak
    # right AT the sky boundary and never rise into the top _SKY_ROWS row(s) — that
    # space stays clear for birds/clouds.  (v ∈ [-1, 1], so crest = mid_row - amp.)
    water_rows = max(2, n_rows - _SKY_ROWS)
    amp     = (water_rows - 1) * 0.44
    mid_row = float(_SKY_ROWS) + amp
    surf: List[float] = []
    for x in range(width):
        v = (math.sin(_WAVE_OMEGA_A * x - _WAVE_SPEED_A * elapsed)
             + 0.45 * math.sin(_WAVE_OMEGA_B * x - _WAVE_SPEED_B * elapsed + 1.2))
        v /= 1.45
        # Floor the surface at the sky boundary so a wave never reaches row 0.
        surf.append(max(float(_SKY_ROWS), min(float(n_rows - 1), mid_row + amp * v)))

    # Typical creature swim depth (used for spawn targeting)
    creature_depth = mid_row + 0.8

    # ── Boat position ─────────────────────────────────────────────────────────
    boat_base  = max(4, width // 3)
    boat_drift = int(_BOAT_DRIFT_AMP * math.sin(_BOAT_DRIFT_OMEGA * elapsed))
    auto_col   = max(2, min(width - 4, boat_base + boat_drift))
    boat_col   = _game_step(state, elapsed, width, auto_col)   # player-steered in game mode
    boat_row   = min(int(surf[boat_col]), n_rows - 2)
    if state._game_throw:
        state._game_throw = False
        _game_throw_fish(state, elapsed, boat_col, boat_row)

    # Snapshot bird spans (from the previous frame) so a shark/dolphin can decide to
    # breach and lunge at a low-flying bird overhead this frame.
    prev_bird_spans: List[Tuple[float, float]] = [(b.x, b.x + b.cols) for b in state.birds]

    # ── Update creatures ──────────────────────────────────────────────────────
    live: List[_WaveCreature] = []
    for c in state.creatures:
        if c.chasing_bait or c.diving:
            # Mid lure-chase or dive-out (Feature 2/3): its position is driven
            # entirely by _advance_lure() below, not the normal swim/bob logic --
            # and it must never be culled by the ordinary off-screen-x check
            # below either, since a dive exits via the BOTTOM of the panel, not
            # an edge. It's removed explicitly once the dive finishes.
            live.append(c)
            continue
        if state.game_on and c.char == _DOLPHIN_CHAR:
            _dolphin_linger(c, boat_col, dt)
        c.x       += c.vx * dt
        c.y_phase += c.y_freq * dt

        safe_col = max(0, min(width - 1, int(c.x)))
        surf_y   = surf[safe_col]

        if c.jumping:
            # Parabolic arc: gravity pulls it back down; on landing it resumes swimming
            # (it never dives off-screen — creatures only leave by swimming to an edge).
            c.jump_vy += 5.0 * dt
            c.y       += c.jump_vy * dt
            if c.y >= surf_y:                        # landed back at the surface
                c.y       = surf_y
                c.jumping = False
        elif c.vy != 0.0:
            # Settling from the spawn edge toward swim depth
            c.y += c.vy * dt
            if (c.vy < 0 and c.y <= c.base_y) or (c.vy > 0 and c.y >= c.base_y):
                c.y  = c.base_y
                c.vy = 0.0
        else:
            # Normal swimming: sinusoidal vertical bob.  Creatures hold at least one
            # row BELOW the local surface so they rarely share the boat's surface line;
            # surfacing or jumping is the exception (dolphins breach eagerly).
            one_below = min(surf_y + 1.0, float(n_rows - 1))
            y_new = c.base_y + c.y_amp * math.sin(c.y_phase)
            if y_new < one_below:
                # Bob would lift it toward the surface.  Mostly hold one row down;
                # occasionally leap, and rarely rise all the way to break the surface.
                jump_chance = _JUMP_CHANCE.get(c.char, _JUMP_CHANCE_DEFAULT)
                if c.char in _BIRD_PREDATORS and prev_bird_spans:
                    lunge0, lunge1 = c.x - 2, c.x + c.cols + 2
                    if any(bx0 < lunge1 and bx1 > lunge0 for bx0, bx1 in prev_bird_spans):
                        jump_chance = 0.35           # lunge hard at the low-flying bird
                r = _random.random()
                if r < jump_chance:
                    c.jumping = True
                    c.jump_vy = -2.6 if c.char == "🐬" else -2.0   # dolphins pop higher
                    c.y       = surf_y
                elif r < jump_chance + 0.015:
                    c.y = surf_y                     # rare: briefly break the surface
                else:
                    c.y = one_below                  # usual: hold one row below the boat
            else:
                c.y = y_new

        # Creatures leave only by swimming fully off an edge (or by being caught below).
        if c.x < -(c.cols + 6) or c.x > width + 6:
            continue

        live.append(c)
    state.creatures = live

    # ── Predator / boat eats prey ─────────────────────────────────────────────
    # The boat only lands FISH (🐟/🐠) it passes over — dolphins, octopuses and even
    # sharks slip beneath the hull untouched.  Sharks still hunt any prey they overlap.
    boat0, boat1 = float(boat_col), float(boat_col + 2)
    shark_spans = [(c.x, c.x + c.cols) for c in state.creatures
                   if c.char in _PREDATORS and not (c.chasing_bait or c.diving)]
    # Lingering dolphins are a nuisance, not a killer (Feature 3): occasionally
    # snack on nearby ambient fish -- a probabilistic approximation (not an exact
    # per-fish collision check) so it reads as "dolphins keep picking off fish"
    # rather than an instant vacuum around every dolphin on screen.
    dolphin_xs = [c.x for c in state.creatures
                  if c.char == _DOLPHIN_CHAR and not (c.chasing_bait or c.diving)]

    boat_landed = False        # land at most one fish per frame (ambient mode only)
    survivors: List[_WaveCreature] = []
    for c in state.creatures:
        if c.char in _PREDATORS:
            survivors.append(c)
            continue
        if c.chasing_bait or c.diving:
            survivors.append(c)            # mid lure-chase/theft -- untouched by ambient eating
            continue
        cx0, cx1 = c.x, c.x + c.cols
        if (not state.game_on and not boat_landed and not state.crashed_until
                and c.char in _BIRD_PREY and boat0 < cx1 and boat1 > cx0):
            # Ambient (no minigame running) decorative auto-catch: the boat passing over
            # a fish lands it. IN the minigame, landing a fish instead requires the
            # fishing line's hook to actually touch it -- see the hook block below.
            state.boat_catch += 1
            # Flash the skull in the water just BELOW the boat's row, never on it — else
            # a same-row catch would overwrite the hull and the ship would flash to a skull.
            mark_row = min(n_rows - 1, max(int(c.y), boat_row + 1))
            state.catch_marks.append((c.x, mark_row, elapsed + _CATCH_FLASH_S))
            boat_landed = True
            continue                          # a fish the boat lands (one per frame)
        if any(px0 < cx1 and px1 > cx0 for px0, px1 in shark_spans):
            continue                          # eaten by a shark (fish or dolphin)
        if (c.char in _BIRD_PREY and dolphin_xs
                and any(abs(dx - c.x) <= _DOLPHIN_EAT_RADIUS for dx in dolphin_xs)
                and _random.random() < _DOLPHIN_EAT_CHANCE):
            continue                          # snacked on by a lingering dolphin
        survivors.append(c)                   # everything else swims on past the boat
    state.creatures = survivors

    # Expire the transient "caught!" skull flashes.
    if state.catch_marks:
        state.catch_marks = [m for m in state.catch_marks if m[2] > elapsed]

    # ── Update birds (glide straight across the top sky row) ───────────────────
    live_birds: List[_WaveCreature] = []
    for b in state.birds:
        b.x += b.vx * dt
        if -(b.cols + 6) < b.x < width + 6:          # cull once fully off either edge
            live_birds.append(b)
    state.birds = live_birds

    # ── Update the deep lurker (drifts its patch; stalks the boat once it strays near) ──
    live_monsters: List[_WaveCreature] = []
    for m in state.monsters:
        if m.chasing_bait or m.diving:
            # Mid lure-chase or dive-out (Feature 2): driven by _advance_lure()
            # below, not the normal hunt/rise logic -- and never culled by the
            # ordinary off-screen-x check here (a dive exits via the bottom).
            live_monsters.append(m)
            continue
        hunting = False
        if state.game_on and not state.crashed_until:
            dxb = boat_col - m.x
            hunting = abs(dxb) <= _GAME_HORROR_SENSE and bool(dxb)
            if hunting:
                # Player strayed into its waters: the horror stirs and creeps toward the
                # boat.  Ease toward the pursuit velocity so it looms/hovers, not darts;
                # out of range it just keeps drifting its patch.
                target_vx = math.copysign(_GAME_HORROR_SPEED, dxb)
                m.vx += (target_vx - m.vx) * min(1.0, _GAME_HORROR_ACCEL * dt)
        # Rise toward the boat's own row while hunting, sink back toward the sea floor
        # once out of range -- without this it stays pinned to the bottom row forever,
        # where a row-adjacent collision/hook check could never actually reach the boat.
        target_base_y = float(boat_row) if hunting else float(n_rows - 1)
        m.base_y += (target_base_y - m.base_y) * min(1.0, _GAME_HORROR_RISE_ACCEL * dt)
        m.x += m.vx * dt
        m.y_phase += m.y_freq * dt
        m.y = m.base_y + m.y_amp * math.sin(m.y_phase)   # bob around its current depth
        if -(m.cols + 4) < m.x < width + 4:              # cull once fully off either edge
            live_monsters.append(m)
    state.monsters = live_monsters

    # Minigame: thrown-fish bait -- real chase-and-dive lure mechanic (Feature 2/3).
    # An unclaimed bait flies its normal ballistic arc; the CLOSEST unclaimed shark,
    # horror, or dolphin within `_LURE_TRIGGER_RADIUS` claims it (a dolphin can beat
    # a real predator to the bait -- see `_bait_candidates`, checked closest-first).
    # Once claimed, the chaser visibly closes in on the bait (`_advance_lure`'s chase
    # phase) rather than resolving instantly, then "catches" it and dives straight
    # down off the bottom of the screen with the still-flashing decoy attached. This
    # is resolved BEFORE the crash check below, so a last-second throw can still save
    # you (predator claims + starts chasing = no longer a boat threat this frame).
    if state.bait:
        live_bait: List[_WaveCreature] = []
        for bf in state.bait:
            if bf.chased_by is not None:
                # Already claimed: its position is driven entirely by the chaser's
                # own _advance_lure() call below (chase-steer, then attached during
                # the dive) -- just keep it around until that chaser is done with it.
                live_bait.append(bf)
                continue
            bf.vy += _GAME_GRAVITY * dt               # gravity arcs the lob back down
            bf.x  += bf.vx * dt
            bf.y  += bf.vy * dt
            best_kind, best_c, best_d = None, None, None
            for kind, cand in _bait_candidates(state):
                d = math.hypot(cand.x - bf.x, cand.y - bf.y)
                if d <= _LURE_TRIGGER_RADIUS and (best_d is None or d < best_d):
                    best_kind, best_c, best_d = kind, cand, d
            if best_c is not None:
                best_c.chasing_bait = True
                best_c.lure_bait = bf
                bf.chased_by = best_c
                bf.bait_kind = best_kind
                bf.vx = 0.0                           # claimed: no longer a free ballistic arc
                bf.vy = 0.0
                live_bait.append(bf)
                continue
            if -(bf.cols + 4) < bf.x < width + 4 and bf.y < n_rows + 1:
                live_bait.append(bf)                  # still arcing, unclaimed; culled once it sinks
        state.bait = live_bait

    # Advance every in-progress chase/dive (shared by the predator-lure and
    # dolphin-theft mechanics) and settle any that just finished exiting off the
    # bottom of the screen -- crediting the right counter (a real predator lured
    # away vs. a dolphin theft) and removing the chaser + its attached bait.
    if any(c.chasing_bait or c.diving for c in state.creatures):
        finished: List[_WaveCreature] = []
        for c in state.creatures:
            if c.chasing_bait or c.diving:
                _advance_lure(c, dt, n_rows)
                if c.diving and c.y > n_rows + 1:
                    finished.append(c)
        if finished:
            for c in finished:
                bait = c.lure_bait
                if bait is not None and bait in state.bait:
                    state.bait.remove(bait)
                if bait is not None and bait.bait_kind == "dolphin":
                    state.game_dolphin_thefts += 1
                    state.session_dolphin_thefts += 1
                else:
                    state.game_lured += 1
            state.creatures = [c for c in state.creatures if c not in finished]
    if any(m.chasing_bait or m.diving for m in state.monsters):
        finished_m: List[_WaveCreature] = []
        for m in state.monsters:
            if m.chasing_bait or m.diving:
                _advance_lure(m, dt, n_rows)
                if m.diving and m.y > n_rows + 1:
                    finished_m.append(m)
        if finished_m:
            for m in finished_m:
                bait = m.lure_bait
                if bait is not None and bait in state.bait:
                    state.bait.remove(bait)
                state.game_lured += 1          # a horror is never a dolphin theft -- always a real lure
            state.monsters = [m for m in state.monsters if m not in finished_m]

    # Minigame: the fishing line. ↓/↑ (queued as _game_line_dy) reel it down/up by one
    # row per press; only the HOOK's own cell (the line's tip, one row past boat_row +
    # line_len) can land a fish or bite something dangerous -- passing nearby is not
    # enough, matching how the boat itself now needs row+column adjacency to be struck.
    if state.game_on and not state.crashed_until:
        max_line = max(0, (n_rows - 1) - boat_row)
        if state._game_line_dy:
            state.line_len = max(0, min(max_line, state.line_len + state._game_line_dy))
        state._game_line_dy = 0
        state.line_len = min(state.line_len, max_line)   # boat_row itself can drift each frame
        if state.line_len > 0:
            hook_row = boat_row + state.line_len
            hook_col = boat_col + 1

            def _at_hook(x: float, cols: int, y: float) -> bool:
                return int(y) == hook_row and int(x) <= hook_col < x + cols

            hooked_fish = next((c for c in state.creatures
                               if c.char in _HOOKABLE_FISH and _at_hook(c.x, c.cols, c.y)), None)
            if hooked_fish is not None:
                state.creatures.remove(hooked_fish)
                state.game_fish += 1
                state.session_total_fish += 1
                state.catch_marks.append((hooked_fish.x, hook_row, elapsed + _CATCH_FLASH_S))
                text, color = _SCORE_FLASH_CATCH
                state.score_flashes.append((text, color, elapsed + _SCORE_FLASH_S))
            else:
                # A shark/horror mid lure-chase or dive-out (Feature 2) is preoccupied
                # with the decoy, not hunting -- it can't bite the hook either.
                hooked_shark = any(c.char in _HOOKABLE_DANGER and not (c.chasing_bait or c.diving)
                                   and _at_hook(c.x, c.cols, c.y)
                                   for c in state.creatures)
                hooked_horror = any(not (m.chasing_bait or m.diving) and _at_hook(m.x, m.cols, m.y)
                                     for m in state.monsters)
                if hooked_shark or hooked_horror:
                    state.crashed_until = elapsed + _GAME_CRASH_S
                    state.line_len = 0
                    if hooked_horror:                  # horror takes precedence for the banner
                        state.game_horror_hits += 1
                        state.death_cause = "horror"
                    else:
                        state.game_shark_hits += 1
                        state.death_cause = "shark"
                    _game_record_life_end(state, elapsed, state.death_cause)
    else:
        state.line_len = 0
        state._game_line_dy = 0

    # Expire score flashes ("+1" catch / "-1" throw).
    if state.score_flashes:
        state.score_flashes = [f for f in state.score_flashes if f[2] > elapsed]

    # Minigame: a shark or lurker overlapping the player's boat wrecks it.
    _game_collisions(state, elapsed, boat_col, boat_row)

    # ── Bird ⇄ creature collisions ─────────────────────────────────────────────
    if state.birds:
        # A breaching shark/dolphin snatches a low bird out of the air.
        leapers = [(c.x, c.x + c.cols) for c in state.creatures
                   if c.char in _BIRD_PREDATORS and c.jumping]
        if leapers:
            state.birds = [
                b for b in state.birds
                if not any(lx0 < b.x + b.cols and lx1 > b.x for lx0, lx1 in leapers)
            ]
        # A surviving bird snatches small fish riding at / leaping above the surface.
        if state.birds:
            bird_spans = [(b.x, b.x + b.cols) for b in state.birds]
            kept: List[_WaveCreature] = []
            for c in state.creatures:
                if c.char in _BIRD_PREY:
                    sc = max(0, min(width - 1, int(c.x)))
                    at_surface = c.jumping or c.y <= surf[sc] + 0.3
                    if at_surface and any(bx0 < c.x + c.cols and bx1 > c.x
                                          for bx0, bx1 in bird_spans):
                        continue  # snatched by the bird from above
                kept.append(c)
            state.creatures = kept

    # ── Spawn ─────────────────────────────────────────────────────────────────
    since_spawn = elapsed - state.last_spawn
    # In game mode: spawn faster, allow more on screen, and make sharks a real threat.
    _max_cr   = _GAME_MAX_CREATURES if state.game_on else _MAX_CREATURES
    _spawn_iv = _GAME_SPAWN_INTERVAL if state.game_on else _SPAWN_INTERVAL
    if (len(state.creatures) < _max_cr
            and since_spawn > _spawn_iv * _random.uniform(0.6, 1.4)):
        state.last_spawn = elapsed
        if state.game_on and state.game_spawn_n < _GAME_FIRST_FISH:
            # Early game: guarantee catchable fish (ammo) before any threat can spawn.
            state.game_spawn_n += 1
            ctype = _CREATURE_TYPES[0]                 # the common fish 🐟
        else:
            if state.game_on:
                state.game_spawn_n += 1
            weights = [(_GAME_SHARK_WEIGHT if t[0] in _PREDATORS else t[2]) for t in _CREATURE_TYPES] \
                if state.game_on else [t[2] for t in _CREATURE_TYPES]
            pick    = _random.random() * sum(weights)
            ctype   = _CREATURE_TYPES[0]
            for t, wgt in zip(_CREATURE_TYPES, weights):
                pick -= wgt
                if pick <= 0:
                    ctype = t
                    break
        char, cols, _, mn_spd, mx_spd, color = ctype

        y_amp  = _random.uniform(0.20, 0.55)   # vertical bob amplitude
        y_freq = _random.uniform(0.40, 1.20)   # bob frequency

        # Enter from OFF-SCREEN only — either rise up through the bottom edge from the
        # deep, or swim in from the left/right edge.  Never materialise mid-scene.
        if _random.random() < 0.30:
            # Rise from below the deepest row, then settle to swim depth and drift on.
            x  = _random.uniform(4.0, max(5.0, width - 4.0))
            y  = float(n_rows) + 0.3               # start off-screen below the bottom row
            vy = -_random.uniform(1.0, 2.0)        # rising (negative = upward)
            vx = _random.uniform(0.3, 0.8) * _random.choice([-1, 1])
        else:
            goes_right = _random.random() < 0.5
            x  = float(-cols) if goes_right else float(width)
            y  = creature_depth + _random.uniform(-0.1, 0.2)
            vx = _random.uniform(mn_spd, mx_spd) * (1 if goes_right else -1)
            vy = 0.0

        state.creatures.append(_WaveCreature(
            char, cols, color,
            x, y, creature_depth,
            vx, vy, y_amp, y_freq,
        ))

    # ── Spawn birds: rare sky fly-throughs (updated + collided above) ──────────
    since_bird = elapsed - state.last_bird_spawn
    if (len(state.birds) < _MAX_BIRDS
            and since_bird > _BIRD_SPAWN_INTERVAL * _random.uniform(0.7, 1.6)):
        state.last_bird_spawn = elapsed
        total_bw = sum(_BIRD_WEIGHTS)
        pick_b   = _random.random() * total_bw
        b_idx    = 0
        for i, wgt in enumerate(_BIRD_WEIGHTS):
            pick_b -= wgt
            if pick_b <= 0:
                b_idx = i
                break
        b_char, b_cols, b_color = _BIRD_TYPES[b_idx]
        goes_right = _random.random() < 0.5
        b_x  = float(-b_cols) if goes_right else float(width)
        b_vx = _random.uniform(4.0, 7.0) * (1 if goes_right else -1)   # birds glide fast
        state.birds.append(_WaveCreature(
            b_char, b_cols, b_color,
            b_x, 0.0, 0.0,        # y = 0 → top (sky) row
            b_vx, 0.0, 0.0, 0.0,  # no vertical motion / bob / dive
        ))

    # ── Clouds: slow ambient drift across the top sky row (purely decorative) ──
    live_clouds: List[_WaveCreature] = []
    for cl in state.clouds:
        cl.x += cl.vx * dt
        if -(cl.cols + 8) < cl.x < width + 8:
            live_clouds.append(cl)
    state.clouds = live_clouds

    since_cloud = elapsed - state.last_cloud_spawn
    if (len(state.clouds) < _MAX_CLOUDS
            and since_cloud > _CLOUD_SPAWN_INTERVAL * _random.uniform(0.6, 1.5)):
        state.last_cloud_spawn = elapsed
        total_cw = sum(_CLOUD_WEIGHTS)
        pick_c   = _random.random() * total_cw
        c_idx    = 0
        for i, wgt in enumerate(_CLOUD_WEIGHTS):
            pick_c -= wgt
            if pick_c <= 0:
                c_idx = i
                break
        cl_char, cl_cols, cl_color = _CLOUD_TYPES[c_idx]
        goes_right = _random.random() < 0.5
        cl_x  = float(-cl_cols) if goes_right else float(width)
        cl_vx = _random.uniform(0.8, 2.0) * (1 if goes_right else -1)   # slow drift
        state.clouds.append(_WaveCreature(
            cl_char, cl_cols, cl_color,
            cl_x, 0.0, 0.0,
            cl_vx, 0.0, 0.0, 0.0,
        ))

    # ── Spawn the deep lurker: a very rare cameo (a periodic hazard while playing) ──
    since_monster = elapsed - state.last_monster_spawn
    _mon_iv = _GAME_MONSTER_INTERVAL if state.game_on else _MONSTER_SPAWN_INTERVAL
    if (n_rows >= 3 and len(state.monsters) < _MAX_MONSTERS
            and since_monster > _mon_iv * _random.uniform(0.6, 1.5)):
        state.last_monster_spawn = elapsed
        total_mw = sum(_MONSTER_WEIGHTS)
        pick_m   = _random.random() * total_mw
        m_idx    = 0
        for i, wgt in enumerate(_MONSTER_WEIGHTS):
            pick_m -= wgt
            if pick_m <= 0:
                m_idx = i
                break
        m_char, m_cols, m_color = _MONSTER_TYPES[m_idx]
        goes_right = _random.random() < 0.5
        m_x    = float(-m_cols) if goes_right else float(width)
        m_vx   = _random.uniform(0.25, 0.5) * (1 if goes_right else -1)  # ominously slow
        m_base = float(n_rows - 1)                                       # the very bottom
        state.monsters.append(_WaveCreature(
            m_char, m_cols, m_color,
            m_x, m_base, m_base,
            m_vx, 0.0, 0.28, _random.uniform(0.3, 0.6),  # small, slow bob near the floor
        ))

    # ── Background character at (row, col) ────────────────────────────────────
    crest_chars = _CREST_CHARS
    fill_chars  = "▒▓█"

    def _bg(row: int, col: int) -> str:
        # Colour front: cells left of the wavy boundary show the new palette, cells to
        # the right still show the old one.  When not transitioning, new_pal == old_pal.
        edge = colour_front + 2.0 * math.sin(0.9 * row - 2.0 * elapsed)
        w_deep, w_mid, w_surf, w_foam, w_crest = new_pal if col < edge else old_pal
        s     = surf[col]
        s_int = int(s)
        if row < s_int:
            return " "
        if row == s_int:
            hf    = 1.0 - s / max(1, n_rows - 1)
            color = (w_crest if hf > 0.60 else w_foam if hf > 0.30
                     else w_surf)
            ci    = _crest_glyph_index(col, elapsed)   # smooth traveling phase → no ≋/~ shimmer
            return f"\033[38;5;{color}m{crest_chars[ci]}\033[0m"
        df    = (row - s) / max(0.1, (n_rows - 1) - s)
        fi    = min(2, int(df * 3))
        color = w_surf if df < 0.4 else w_mid if df < 0.7 else w_deep
        return f"\033[38;5;{color}m{fill_chars[fi]}\033[0m"

    # ── Foreground object map ─────────────────────────────────────────────────
    fg: Dict[int, List[Tuple[int, str, int]]] = {r: [] for r in range(n_rows)}

    if state.crashed_until:      # wrecked in the minigame → the big skull, not the hull
        fg[boat_row].append((boat_col, f"\033[38;5;231m{_DEATH_MARK_CHAR}\033[0m", 2))
    else:
        fg[boat_row].append((boat_col, f"\033[38;5;231m{_BOAT_CHAR}\033[0m", 2))

    # The fishing line: plain segments down to the hook, hook cell coloured to stand out.
    if state.game_on and not state.crashed_until and state.line_len > 0:
        line_col = boat_col + 1
        if 0 <= line_col < width:
            for r in range(boat_row + 1, boat_row + state.line_len):
                if 0 <= r < n_rows:
                    fg[r].append((line_col, f"\033[38;5;{_LINE_COLOR}m{_LINE_CHAR}\033[0m", 1))
            hook_row = boat_row + state.line_len
            if 0 <= hook_row < n_rows:
                fg[hook_row].append((line_col, f"\033[38;5;{_HOOK_COLOR}m{_HOOK_CHAR}\033[0m", 1))

    # Render at the object's TRUE column and skip it while any part is off-screen —
    # do NOT clamp to the edge, or a slow mover (a drifting cloud) sits pinned at the
    # left/right edge for many frames before appearing to move.
    def _onscreen_col(x: float, cols: int) -> Optional[int]:
        c = int(x)
        return c if 0 <= c <= width - cols else None

    for c in state.creatures:
        row = int(c.y)
        col = _onscreen_col(c.x, c.cols)
        if col is None or not (0 <= row < n_rows):
            continue
        # Hidden beneath wave surface unless jumping above it
        if c.y < surf[col] and not c.jumping:
            continue
        fg[row].append((col, f"\033[38;5;{c.color}m{c.char}\033[0m", c.cols))

    # Thrown-fish bait arcs across the surface toward the threat.
    for bf in state.bait:
        row = int(bf.y)
        col = _onscreen_col(bf.x, bf.cols)
        if col is not None and 0 <= row < n_rows:
            fg[row].append(
                (col, f"\033[38;5;{bf.color};48;5;{_BAIT_BG}m{bf.char}\033[0m", bf.cols))

    # Clouds and birds live in the top sky row(s), above the wave — never in water.
    for cl in state.clouds:
        col = _onscreen_col(cl.x, cl.cols)
        if col is not None:
            fg[0].append((col, f"\033[38;5;{cl.color}m{cl.char}\033[0m", cl.cols))
    for b in state.birds:
        col = _onscreen_col(b.x, b.cols)
        if col is not None:
            fg[0].append((col, f"\033[38;5;{b.color}m{b.char}\033[0m", b.cols))

    # The deep lurker looms in the bottom water rows only — never the sky/surface.
    for m in state.monsters:
        row = int(m.y)
        col = _onscreen_col(m.x, m.cols)
        if col is not None and _SKY_ROWS <= row < n_rows:
            fg[row].append((col, f"\033[38;5;{m.color}m{m.char}\033[0m", m.cols))

    # Brief skull flash where a fish was just landed, so a catch reads as "caught!"
    # rather than the fish silently vanishing.  Tinted to the water (foam teal) so it
    # blends in and doesn't stand out as much as a bright marker would.
    _catch_color = new_pal[3]                        # foam teal of the current palette
    for mx, mrow, _expire in state.catch_marks:
        col = _onscreen_col(mx, 1)
        if col is not None and 0 <= mrow < n_rows:
            fg[mrow].append((col, f"\033[38;5;{_catch_color}m{_CATCH_MARK_CHAR}\033[0m", 1))

    # "+1"/"-1" score flashes: fixed top-centre of the panel, overlays whatever's there
    # (clouds/birds included) for the brief moment it's shown -- a scoreboard blip, not
    # a game object that needs to avoid other elements.
    if state.score_flashes:
        flash_col = max(0, min(width - 2, width // 2 - 1))
        text, color = state.score_flashes[-1][0], state.score_flashes[-1][1]
        fg[0].append((flash_col, f"\033[1;38;5;{color}m{text}\033[0m", 2))

    # ── Render ────────────────────────────────────────────────────────────────
    lines: List[str] = []
    for row in range(n_rows):
        objs  = sorted(fg[row], key=lambda o: o[0])
        parts: List[str] = []
        col   = 0
        for obj_col, obj_str, obj_w in objs:
            if obj_col < col:
                continue
            while col < obj_col and col < width:
                parts.append(_bg(row, col))
                col += 1
            if col < width:
                parts.append(obj_str)
                col += obj_w
        while col < width:
            parts.append(_bg(row, col))
            col += 1
        lines.append("".join(parts))

    return lines


# ---------------------------------------------------------------------------
# Module-level TUI helpers (also imported by batch.py)
# ---------------------------------------------------------------------------

def _tui_width() -> int:
    try:
        return max(os.get_terminal_size().columns, 72)
    except OSError:
        return 100


def _fmt_elapsed(seconds: float) -> str:
    s = int(seconds)
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    if h > 0:
        return f"{h}h {m:02d}m {sec:02d}s"
    if m > 0:
        return f"{m}m {sec:02d}s"
    return f"{sec}s"


def _mini_bar(done: int, total: int, width: int = 24) -> str:
    if total <= 0:
        return "░" * width + "   ---"
    frac = min(1.0, done / total)
    filled = int(frac * width)
    pct = f"{frac * 100:4.0f}%"
    return "█" * filled + "░" * (width - filled) + "  " + pct


def _ram_str() -> str:
    try:
        import psutil
        vm = psutil.virtual_memory()
        return f"RAM {vm.used / 1e9:.1f}/{vm.total / 1e9:.0f} GB ({vm.percent:.0f}%)"
    except Exception:
        return ""


_CPU_SCAN_TIMEOUT_SEC = 1.0
_cpu_scan_executor: Optional[Any] = None   # lazy singleton: concurrent.futures.ThreadPoolExecutor
_cpu_scan_future: Optional[Any] = None     # the one outstanding children(recursive=True) call, if any
_cpu_scan_last_pids: "set" = set()


def _scan_child_pids(root_pid: int):
    """psutil.Process(root_pid).children(recursive=True) walks a system-wide
    /proc ppid map internally (there's no cheaper way to find descendants) --
    on a shared multi-tenant box, a single misbehaving process ANYWHERE on the
    box (not necessarily Fillet's own) can make that scan block indefinitely.
    Isolated into its own function so _cpu_str() can bound it with a timeout
    instead of calling it inline."""
    import psutil
    try:
        return {root_pid} | {p.pid for p in psutil.Process(root_pid).children(recursive=True)}
    except psutil.NoSuchProcess:
        return {root_pid}


def _cpu_str(proc_cache: Dict[int, Any]) -> str:
    """Sum %CPU across Fillet's own current subprocess tree (fastp/krakenuniq/
    lastal/...), NOT psutil.cpu_percent()'s system-wide-across-all-cores average.

    On a big shared multi-tenant box, a child pegged at 100% of a single core
    rounds to "0%" against e.g. 128 cores in the system-wide figure — reading as
    hung when it's actually working, just starved of the other 127.

    `proc_cache` must be the SAME dict passed in across calls (keyed by pid):
    psutil's cpu_percent(interval=None) needs the SAME Process object across
    calls to report a meaningful delta — a fresh object every call always
    reads 0 (or a meaningless lifetime-average on the very first call).

    The subprocess-tree scan (`_scan_child_pids`) runs in a persistent
    single-worker background thread with a bounded wait (`_CPU_SCAN_TIMEOUT_SEC`)
    rather than inline: a hung system-wide /proc scan on a shared box can block
    this call indefinitely; since this whole function runs under LiveBatchDisplay's
    redraw lock, that hang doesn't just freeze the footer -- it holds the lock
    hostage, which then deadlocks the *pipeline itself* the next time the main
    thread needs that same lock for a phase transition. On timeout this falls
    back to the last successfully-scanned pid set (or just the root pid) rather
    than blocking; the same single worker/future is reused across calls (never
    resubmitted while still outstanding), so a permanently-hung scan leaks at
    most one background thread for the process's lifetime, not one per tick.
    """
    try:
        import psutil
        import os
        import concurrent.futures
        global _cpu_scan_executor, _cpu_scan_future, _cpu_scan_last_pids

        root_pid = os.getpid()
        if _cpu_scan_executor is None:
            _cpu_scan_executor = concurrent.futures.ThreadPoolExecutor(
                max_workers=1, thread_name_prefix="fillet-cpu-scan"
            )
        if _cpu_scan_future is None or _cpu_scan_future.done():
            if _cpu_scan_future is not None:
                try:
                    _cpu_scan_last_pids = _cpu_scan_future.result()
                except Exception:
                    pass  # keep the previous _cpu_scan_last_pids; harmless staleness
            _cpu_scan_future = _cpu_scan_executor.submit(_scan_child_pids, root_pid)
        try:
            live_pids = _cpu_scan_future.result(timeout=_CPU_SCAN_TIMEOUT_SEC)
            _cpu_scan_last_pids = live_pids
        except concurrent.futures.TimeoutError:
            live_pids = _cpu_scan_last_pids or {root_pid}
        except Exception:
            # An exception here (anything _scan_child_pids doesn't already
            # catch itself) would otherwise propagate to this function's own
            # outer try/except and blank the CPU line entirely for this tick
            # -- fall back the same way a timeout does instead, so a scan
            # failure degrades to "last known" rather than "nothing".
            live_pids = _cpu_scan_last_pids or {root_pid}
        for pid in list(proc_cache):
            if pid not in live_pids:
                del proc_cache[pid]
        total = 0.0
        for pid in live_pids:
            proc = proc_cache.get(pid)
            if proc is None:
                try:
                    proc = psutil.Process(pid)
                    proc.cpu_percent(interval=None)   # prime baseline; this read is meaningless
                except psutil.NoSuchProcess:
                    continue
                proc_cache[pid] = proc
                continue   # skip this round -- would report the meaningless first-call value
            try:
                total += proc.cpu_percent(interval=None)
            except psutil.NoSuchProcess:
                del proc_cache[pid]
        return f"CPU {total:.0f}%"
    except Exception:
        return ""


def _get_tool_version(binary: str) -> str:
    """Run `binary --version` and return the first non-empty line, or empty string."""
    import subprocess
    try:
        result = subprocess.run(
            [binary, "--version"],
            capture_output=True, text=True, timeout=5
        )
        out = (result.stdout or result.stderr or "").strip()
        for line in out.splitlines():
            line = line.strip()
            if line:
                return line[:80]
    except Exception:
        pass
    return ""


def _eta_seconds(phase_elapsed: float, weight_done: float, weight_total: float,
                 cur_item_elapsed: float = 0.0) -> Optional[float]:
    """Return the estimated seconds remaining for the current sample phase, or None
    if not yet estimable (no item finished) or already done.

    Throughput is measured over *finished* items only (``phase_elapsed`` minus the
    in-progress item's elapsed), projected over the remaining work, then the
    in-progress item's already-spent time is subtracted so the estimate counts
    DOWN as that item runs instead of freezing at ``avg * remaining``.
    """
    if weight_total <= 0 or weight_done <= 0 or weight_done >= weight_total:
        return None
    completed_elapsed = max(1e-6, phase_elapsed - cur_item_elapsed)
    rate = weight_done / completed_elapsed          # work per second over finished items
    if rate <= 0:
        return None
    return max(0.0, (weight_total - weight_done) / rate - cur_item_elapsed)


def _eta_str(phase_elapsed: float, weight_done: float, weight_total: float,
             cur_item_elapsed: float = 0.0,
             heuristic_hours: Optional[Tuple[float, float]] = None) -> str:
    """Elapsed-aware, work-weighted ETA string that counts DOWN between completions.

    ``weight_done`` / ``weight_total`` measure completed vs. total work — input
    FASTQ bytes when known (so uneven sample sizes are handled), else 1 per item.

    Before any item has finished there is no real throughput to measure yet;
    ``heuristic_hours`` (from ``_heuristic_eta_hours``, size/thread-based) fills
    that gap with a labelled rough range instead of a bare "warming up...".
    """
    if weight_total <= 0 or weight_done >= weight_total:
        return ""
    secs = _eta_seconds(phase_elapsed, weight_done, weight_total, cur_item_elapsed)
    if secs is None:
        if heuristic_hours is not None:
            lo, hi = heuristic_hours
            return f"ETA: ~{lo:.0f}-{hi:.0f}h (rough estimate, refining...)"
        return "ETA: warming up..."
    return f"ETA: ~{_fmt_elapsed(secs)}"


# Calibration for the pre-throughput heuristic ETA (rough order-of-magnitude only —
# real per-item throughput from _eta_seconds always takes over once available).
# Anchored to observed batch wall-clock times against the full NT
# reference (~100 threads): garg_up_bac/_damage/_bac_euk/_bac_euk_damage samples
# (~110-120 MB gzipped input each) took 29-32 min of align+classify once the shared
# LAST DB already existed (~0.22-0.7 GB/hr observed; we use a conservative 0.12-0.6
# GB/hr band), while garg_up (same size, but the sample that triggers the one-time
# shared-DB build) took 49 min — the extra time is the DB-build overhead, which
# scales with taxonomic breadth hit, not input size, so it's modelled as a mostly
# flat 0.5-6 hr per-batch addend instead of a per-GB term.
_HEURISTIC_BASELINE_THREADS = 100.0
_HEURISTIC_GB_PER_HOUR_FAST = 0.6
_HEURISTIC_GB_PER_HOUR_SLOW = 0.12
_HEURISTIC_DB_BUILD_HOURS_LOW = 0.5
_HEURISTIC_DB_BUILD_HOURS_HIGH = 6.0


def _heuristic_eta_hours(total_bytes: float, threads: int) -> Tuple[float, float]:
    """Rough (low, high) hour estimate for a whole `fillet batch` run, from total
    input size and thread count alone — shown only until real throughput exists.

    `fillet batch` processes samples strictly sequentially (no intra-batch
    parallel slots), so this scales the whole run by one thread-count factor
    rather than modelling per-sample concurrency.
    """
    total_gb = max(0.0, total_bytes) / 1e9
    thread_scale = min(2.0, max(0.15, threads / _HEURISTIC_BASELINE_THREADS))
    hours_low = (_HEURISTIC_DB_BUILD_HOURS_LOW
                 + total_gb / _HEURISTIC_GB_PER_HOUR_FAST) / thread_scale
    hours_high = (_HEURISTIC_DB_BUILD_HOURS_HIGH
                  + total_gb / _HEURISTIC_GB_PER_HOUR_SLOW) / thread_scale
    return hours_low, hours_high


def _overall_remaining_str(heuristic_hours: Optional[Tuple[float, float]],
                            global_elapsed_seconds: float,
                            global_done: int = 0, global_n: int = 0) -> str:
    """Whole-batch remaining-time range for the Total row: the size/thread
    heuristic's (low, high) hours minus elapsed time so far, floored at 0.

    Deliberately separate from _eta_str's phase-scoped estimate — that one only
    knows about the CURRENT phase's throughput (e.g. screening), which says
    nothing about the DB-build / align+classify phases still ahead of it.
    Once elapsed time exceeds the low bound, the range collapses toward the
    high bound alone (still running, past the optimistic case) rather than
    showing a nonsensical negative or frozen number.

    global_done/global_n let the caller report actual completion: a batch that
    finished FASTER than even the heuristic's optimistic low bound must not
    still claim "N hours remaining" once every sample is done.
    """
    if heuristic_hours is None:
        return ""
    if global_n > 0 and global_done >= global_n:
        return ""
    lo, hi = heuristic_hours
    elapsed_h = global_elapsed_seconds / 3600.0
    rem_lo = max(0.0, lo - elapsed_h)
    rem_hi = max(0.0, hi - elapsed_h)
    if rem_hi <= 0.0:
        return "Overall: past rough estimate, still running"
    if rem_lo <= 0.0:
        return f"Overall: ~<{rem_hi:.1f}h remaining (rough, past optimistic case)"
    return f"Overall: ~{rem_lo:.1f}-{rem_hi:.1f}h remaining (rough)"


def _completed_line(count_str: str, recent: List[Tuple[str, str]], avail: int) -> str:
    """Build the 'Completed: …' footer row, packing as many *complete* checkmark
    entries (newest first) as fit within *avail* columns.

    This keeps the running checklist from extending into the right-side wave-panel
    space, so the animation never overwrites/cuts an entry mid-text.  Falls back to
    just the count when even one entry won't fit.
    """
    if not recent:
        return count_str
    prefix = count_str + "   ─   "
    sep = "   │   "
    chosen: List[str] = []
    used = len(prefix)
    for lid, right in reversed(recent):          # newest completions first
        entry = f"✓ {lid}  {right}"
        extra = len(entry) + (len(sep) if chosen else 0)
        if used + extra > avail:
            break
        chosen.append(entry)
        used += extra
    if not chosen:
        return count_str
    chosen.reverse()                              # restore chronological order
    return prefix + sep.join(chosen)


# ---------------------------------------------------------------------------
# Static display helpers (printed once, not part of the live footer)
# ---------------------------------------------------------------------------

def print_tools_section(
    preprocess_tool: str = "auto",
    screener: str = "auto",
    kraken_db: Any = None,
    blast_db_dir: Any = None,
    no_uniweight: bool = False,
    uniqueness_index: Any = None,
) -> None:
    """Print a Tools section showing which programs will be used and their versions."""
    try:
        from .preprocessing import find_preprocessor
        prep_bin, prep_name = find_preprocessor(preprocess_tool)
        prep_ver = _get_tool_version(prep_bin)
        prep_str = prep_name
        if prep_ver:
            # Extract just version number portion if present
            import re
            m = re.search(r'[\d]+\.[\d]+[\.\d]*', prep_ver)
            if m:
                prep_str = f"{prep_name} v{m.group()}"
            else:
                prep_str = f"{prep_name}  ({prep_ver[:40]})"
    except Exception:
        prep_str = f"{preprocess_tool} (not found)"

    try:
        from .krakenutils import find_screener
        screen_bin, screen_name = find_screener(screener)
        screen_ver = _get_tool_version(screen_bin)
        screen_str = screen_name
        if screen_ver:
            import re
            m = re.search(r'[\d]+\.[\d]+[\.\d]*', screen_ver)
            if m:
                screen_str = f"{screen_name} v{m.group()}"
            else:
                screen_str = f"{screen_name}  ({screen_ver[:40]})"
    except Exception:
        screen_str = f"{screener} (not found)"

    import shutil
    lastal_bin = shutil.which("lastal") or ""
    aligner_str = "lastal (not found)"
    if lastal_bin:
        last_ver = _get_tool_version(lastal_bin)
        if last_ver:
            import re
            m = re.search(r'[\d]+', last_ver)
            aligner_str = f"lastal v{m.group()}" if m else f"lastal  ({last_ver[:40]})"
        else:
            aligner_str = "lastal"

    w = _tui_width()
    sep_l = "─" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity

    print()
    print("  Tools")
    print("  " + sep_l[2:])
    print(f"  {'Preprocessor':<20}  {prep_str}")
    print(f"  {'Screener':<20}  {screen_str}"
          + (f"  (DB: {kraken_db})" if kraken_db else ""))
    print(f"  {'Aligner':<20}  {aligner_str}")
    print(f"  {'Classifier':<20}  RELIC-LCA (Fillet internal)")

    from . import __version__
    print(f"  {'Fillet':<20}  v{__version__}")
    print(flush=True)


def print_batch_header(
    samples: List[Dict[str, Any]],
    metadata_path: Any,
    outdir: Any,
    nodes_path: Any,
    blast_db_dir: Any,
    kraken_db: Any,
    regional_taxa: Any,
    fossil_table: Any,
    config: Any,
    uniqueness_index: Any,
    no_uniweight: bool,
    threads: int,
    resume: bool,
    use_shared_db: bool,
    n_complete: int,
    n_screened: int,
    last_train_file: Any = None,
    last_whole_read: bool = True,
    # Phase 1 settings
    min_length: int = 24,
    dedup: bool = True,
    adapter_check: bool = True,
    min_kraken_unique_kmers: int = 50,
    max_kraken_dup_rate: Optional[float] = None,
    min_kraken_reads: int = 5,
    # Phase 2 settings
    max_seqs_per_taxon: Optional[int] = None,
    chunked_db: bool = True,
    min_ref_length: int = 300,
    ref_mode: str = "full",
    # Phase 3 settings
    em_iterations: int = 1,
) -> None:
    from . import __version__
    import time as _time
    w = _tui_width()
    sep_d = "═" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity
    sep_l = "─" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity
    K = 24  # key column width

    def _kv(k: str, v_display: str, raw: Any = None, default: Any = None, note: str = "") -> None:
        """Print a key-value row.  Pass raw= and default= for the ◀ non-default marker."""
        marker = "  ◀" if (default is not None and raw is not None and raw != default) else ""
        note_str = f"  ({note})" if note else ""
        print(f"  {k:<{K}}  {v_display}{marker}{note_str}")

    def _kv_bool(k: str, v: bool, default: bool = True, yes: str = "yes", no: str = "no",
                 note_yes: str = "", note_no: str = "") -> None:
        val_str = yes if v else no
        marker = "  ◀" if v != default else ""
        note = note_yes if v else note_no
        note_str = f"  ({note})" if note else ""
        print(f"  {k:<{K}}  {val_str}{marker}{note_str}")

    print()
    print(sep_d)
    print(f"  Fillet Batch Metagenomics Pipeline  v{__version__}")
    print(f"  {_time.strftime('%Y-%m-%d  %H:%M:%S')}")
    print(sep_d)

    # ── Inputs & outputs ──────────────────────────────────────────────────────
    print()
    print("  Inputs & outputs")
    print("  " + sep_l[2:])
    _kv("Metadata", str(metadata_path))
    _kv("Output dir", str(outdir))
    _kv("Taxonomy nodes", str(nodes_path))
    _kv("BLAST DB dir", str(blast_db_dir) if blast_db_dir else "— (not set)")
    _kv("Kraken DB", str(kraken_db) if kraken_db else "— (not set)")
    if last_train_file:
        _kv("LAST train file", str(last_train_file))
    else:
        _kv("LAST train file", "built-in aDNA model")
    _kv("LAST alignment", "whole-read (lastal -T 1)" if last_whole_read
        else "local (lastal -T 0; --no-last-whole-read)")
    _kv("Plausibility TSV", str(regional_taxa) if regional_taxa else "— not used")
    _kv("Fossil table TSV", str(fossil_table) if fossil_table else "— not used")
    _kv("Config TOML", str(config) if config else "— using defaults")
    if no_uniweight:
        _kv("UniqWeight index", "disabled  (--no-uniqweight)")
    elif uniqueness_index:
        _kv("UniqWeight index", str(uniqueness_index))
    else:
        _kv("UniqWeight index", "auto-discover from BLAST DB dir")

    # ── Phase 1 — Preprocessing & Screening ───────────────────────────────────
    print()
    print("  Phase 1  —  Preprocessing & Screening")
    print("  " + sep_l[2:])
    _kv("Preprocessor", "fastp  (auto-detected)")
    _kv("Min read length", f"{min_length} bp", raw=min_length, default=24)
    # fastp's primary adapter trim always runs unconditionally with a fixed
    # Illumina adapter sequence (preprocessing.py's run_fastp) -- adapter_check
    # does NOT gate that. What it actually gates is a SEPARATE, secondary
    # Hamming-1 adapter-remnant filter applied to the post-trim FASTA
    # (preprocessing.py: `if adapter_check: filter_adapters_fasta(...)`) --
    # matching cli.py's own --no-adapter-check help text. This flag never turns
    # primary trimming on/off; "auto-detect ... disabled" wording elsewhere
    # should not be read as implying otherwise.
    _kv_bool("Adapter trimming (primary)", True, default=True,
             yes="yes  (fastp, fixed Illumina adapter sequence, always runs)")
    _kv_bool("Adapter-remnant filter (secondary)", adapter_check, default=True,
             yes="yes  (extra Hamming-1 pass on the post-trim FASTA)",
             no="no  (disabled via --no-adapter-check)")
    _any_paired = any(s.get("r2_path") for s in samples)
    _pe_merge_yes = "yes  (unmerged reads kept)" if _any_paired else "n/a  (all samples single-end)"
    _kv_bool("PE read merging", _any_paired, default=True,
             yes=_pe_merge_yes, no=_pe_merge_yes)
    _kv_bool("PCR deduplication", dedup, default=True,
             yes="yes", no="no  (disabled)")
    print()
    _kv("Screener", "KrakenUniq  (auto-detected)")
    _kv("Min unique k-mers", f"{min_kraken_unique_kmers}",
        raw=min_kraken_unique_kmers, default=50,
        note="a TAXON's entire read set is excluded if its report line's "
             "cumulative unique k-mer count falls below this -- not a "
             "per-read filter")
    _kv("Min screened reads", f"{min_kraken_reads}",
        raw=min_kraken_reads, default=5,
        note="taxon min to pass to DB build")
    if max_kraken_dup_rate is not None:
        _kv("Max duplicate rate", f"{max_kraken_dup_rate:.2f}",
            note="stacking artifact filter")
    else:
        _kv("Max duplicate rate", "— not set  (all dup rates pass)")

    # ── Phase 2 — Reference DB Build ──────────────────────────────────────────
    print()
    print("  Phase 2  —  Reference DB Build  (RefKing tier selection)")
    print("  " + sep_l[2:])
    _kv("DB mode", "shared — one LAST DB for all samples" if use_shared_db
        else "per-library — separate DB per sample",
        raw=use_shared_db, default=True)
    _kv("Max seqs per taxon", str(max_seqs_per_taxon) if max_seqs_per_taxon
        else "auto-scaled  (based on screened taxon count + available RAM)")
    _kv("Min ref sequence length", f"{min_ref_length} bp",
        raw=min_ref_length, default=300,
        note="short highly-conserved refs removed below this threshold")
    # KNOWN LIMITATION: curate_extracted_fasta(filter_xr=True) -- the
    # step that actually strips XR_/XM_ predicted sequences -- is only called
    # in the non-chunked extraction path (metagenome.py). _build_one_chunk()
    # (builddb.py), used whenever chunked_db=True (the default), never calls
    # it, so predicted transcripts can leak into a chunked shared/batch DB
    # build uncapped. Separately, a taxon whose kingdom lookup resolves to
    # "unknown" also bypasses the per-kingdom predicted_cap=0 override entirely
    # (falls back to the ref_mode's own predicted_cap, e.g. 5 for "full").
    _kv("XR_/XM_ filter", "predicted_cap=0 per-kingdom (see table below)"
        + ("  ⚠ NOT yet enforced in the chunked-DB path (default) -- see code comment" if chunked_db else "  (enforced -- non-chunked path)"))
    _kv_bool("Chunked alignment DB", chunked_db, default=True,
             yes="yes  (split rank auto-selected from RAM/chunk-count heuristic; "
                 "override with --chunked-db-rank)",
             no="no  (single-volume DB)")
    print()
    print(f"  Reference tier caps  (per-kingdom, --ref-mode {ref_mode}; Tier 1 = organelle, Tier 2 = chromosomes, Tier 4 = barcode)")
    print(f"  {'─' * 24}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}")
    print(f"  {'Kingdom':<24}  {'Organelle':>8}  {'Chr/Geno':>8}  {'Barcode':>8}  {'GenBank':>8}  {'Predict':>8}")
    print(f"  {'─' * 24}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}  {'─' * 8}")
    from .builddb import get_kingdom_ref_config, _REF_MODES
    _base_cfg = _REF_MODES.get(ref_mode, _REF_MODES["full"])
    _cap = lambda n: "—" if n == 0 else str(n)
    _diversity_kingdoms = []  # any kingdom below whose config actually engages diversity selection
    for kname, kingdom_key in [
        ("Bacteria/Archaea",  "bacteria"),
        ("Eukaryota (anim.)", "animals"),
        ("Eukaryota (plant)", "plants"),
        ("Eukaryota (other)", "eukaryota"),
        ("Fungi",             "fungi"),
        ("Virus",             "viruses"),
    ]:
        _kc = get_kingdom_ref_config(kingdom_key, _base_cfg)
        # Plants carry a SEPARATE plastid_cap subcap (mito + chloroplast budgeted
        # independently) -- every other kingdom leaves plastid_cap at its -1
        # sentinel (falls back to organelle_cap), so only plants needs the
        # "+N cp" annotation to avoid understating their true organelle-tier budget.
        _organelle_display = _cap(_kc.organelle_cap)
        if _kc.plastid_cap >= 0:
            _organelle_display = f"{_cap(_kc.organelle_cap)}+{_kc.plastid_cap}cp"
        print(f"  {kname:<24}  {_organelle_display:>8}  {_cap(_kc.nuclear_chrom_cap):>8}  "
              f"{_cap(_kc.barcode_cap):>8}  {_cap(_kc.genbank_long_cap):>8}  {_cap(_kc.predicted_cap):>8}")
        if _kc.organelle_diversity_n > 0:
            _diversity_kingdoms.append((kname, _kc.organelle_diversity_n))
    # This table's kingdom configs come from get_kingdom_ref_config(), which today
    # never sets organelle_diversity_n>0 for any of the 6 kingdoms above regardless
    # of --ref-mode -- diversity selection (greedy-diverse haplotype picking, see
    # builddb.py's mini-db-* RefModeConfig entries) is a mini-DB-only feature not
    # reachable via this shared/batch DB build path. Report what's ACTUALLY active
    # for this run rather than a static claim that may not apply to it.
    if _diversity_kingdoms:
        _div_str = ", ".join(f"{kname} (keep {n})" for kname, n in _diversity_kingdoms)
        print(f"  Organelle diversity selection ACTIVE for: {_div_str}")
    else:
        print("  Organelle diversity selection: not engaged for this ref_mode/kingdom set "
              "(a mini-DB-only feature; see builddb.py mini-db-* modes)")

    # ── Phase 3 — Alignment & Classification ──────────────────────────────────
    print()
    print("  Phase 3  —  Alignment & Classification  (RELIC-LCA)")
    print("  " + sep_l[2:])
    _kv("LAST E-value cutoff", "1e-5  (high-sensitivity aDNA alignment)")
    _kv("Max target seqs", "2000  (per query read)")
    _em_note = ("ACTIVE: streaming mode -- reads processed without materializing "
                "the whole file in memory, for very large files"
                if em_iterations == 0 else
                f"{em_iterations} refinement pass{'es' if em_iterations != 1 else ''} "
                f"over the read-taxon assignments; set to 0 for streaming mode instead")
    _kv("EM iterations", f"{em_iterations}", raw=em_iterations, default=1,
        note=_em_note)
    _kv("Cross-clade penalty", "graduated  (≤family=1.0, ≤order=0.60, ≤class=0.25, ≤phylum=0.08, >phylum=0.02)")
    _kv("Genus soft-cap", "enabled  (TP + sister-FP species within 90% of genus-best bitscore)")
    _kv("Max hits per genus", "1  (collapses multi-species genera to best hit)")
    if no_uniweight:
        _kv("UniqWeight scoring", "disabled  (all alignments weighted equally)")
    else:
        _kv("UniqWeight scoring", "enabled  (alignments down-weighted by k-mer uniqueness)")
    if config:
        _kv("Config overrides", f"see {config}  (◀ marks non-default values below)")
    else:
        _kv("Config overrides", "none  (all classification settings at defaults)")

    # ── Batch control ─────────────────────────────────────────────────────────
    print()
    print("  Batch control")
    print("  " + sep_l[2:])
    n_samples = len(samples)
    n_pending = n_samples - n_complete - n_screened
    _kv("Libraries", f"{n_samples}  ({n_complete} complete, {n_screened} screened, {n_pending} pending)")
    _kv("Threads", f"{threads}")
    _kv_bool("Resume mode", resume, default=True,
             yes="yes  (skip completed stages)", no="no  (full fresh run)")

    try:
        import psutil
        vm = psutil.virtual_memory()
        cpu_count = psutil.cpu_count(logical=True)
        sys_line = (f"{cpu_count} logical CPUs  ·  {vm.total / 1e9:.0f} GB RAM total"
                    f"  ·  {vm.available / 1e9:.1f} GB available")
    except Exception:
        sys_line = f"{threads} threads"
    print()
    print("  System")
    print("  " + sep_l[2:])
    _kv("Resources", sys_line)

    # ── Sample list ───────────────────────────────────────────────────────────
    print()
    print("  Samples")
    print("  " + sep_l[2:])
    id_w = max((len(s["library_id"]) for s in samples), default=10)
    for i, s in enumerate(samples, 1):
        lib_id = s["library_id"]
        meta_parts = []
        if s.get("site_name"):
            meta_parts.append(s["site_name"])
        if s.get("country"):
            meta_parts.append(s["country"])
        if s.get("age_BP"):
            meta_parts.append(f"{int(float(s['age_BP'])):,} BP")
        if s.get("sample_type"):
            meta_parts.append(s["sample_type"])
        meta_str = "  [" + ", ".join(meta_parts) + "]" if meta_parts else ""
        print(f"  {i:>{len(str(n_samples))}}.  {lib_id:<{id_w}}{meta_str}")

    print()
    print(sep_d)
    print(flush=True)


def print_phase_header(n: int, total: int, label: str, n_samples: int,
                       description: str = "") -> None:
    w = _tui_width()
    sep = "─" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity
    phase_str = f"Phase {n} of {total}  ──  {label}  ({n_samples} sample{'s' if n_samples != 1 else ''})"
    print()
    print(sep)
    print(f"  {phase_str}")
    print(sep)
    if description:
        words = description.split()
        line = "  "
        for word in words:
            if len(line) + len(word) + 1 > w - 2:
                print(line)
                line = "  " + word
            else:
                line += (" " if len(line) > 2 else "") + word
        if line.strip():
            print(line)
    print(flush=True)


def print_lca_settings(config_path: Optional[str],
                       last_train_file: Any,
                       uniqueness_index: Any,
                       no_uniweight: bool,
                       blast_db_dir: Any = None,
                       lca_overrides: Optional[Dict[str, Any]] = None,
                       last_whole_read: bool = True) -> None:
    """Print a summary of RELIC-LCA classification settings before Phase 2.

    Every row added/edited below must follow two design rules:

    1. Note text must describe the CURRENT live value's actual effect, not a
       static description of what the field means in the abstract. A note
       that always says e.g. "0 = disabled" regardless of whether the live
       value is actually 0 reads as a status claim ("this is currently
       disabled") even when it isn't. Every _row() call below branches its
       note on the actual value for exactly this reason.

    2. The "◀ non-default" marker must compare the live value against
       Fillet's REAL effective default (`default_config()`, the same
       packaged TOML `load_config()` always starts from) -- not a
       hand-maintained Python literal that can silently drift out of sync.
       `load_config(None)` already correctly returns `default_config()` (real
       classifier callers in cli.py call it unconditionally), so this
       function must call `cfg = load_config(config_path)` unconditionally
       rather than gating it behind `if config_path` -- gating it would
       under-report every setting whenever --config is omitted. Separately,
       min_bitscore=40.0/min_pident=80.0 (and regional_prior=0.5) are simply
       Fillet's stock packaged defaults from default_config.toml, not
       overrides, so the ◀ "you changed this" marker must not fire for them
       on a run using zero custom TOML/CLI settings.

    All values printed here are read live from the SAME merge chain the real
    classifier uses (default_config() -> --config TOML -> CLI quick-override
    flags, via cli.apply_config_overrides -- reused directly, not
    reimplemented) — nothing here is hardcoded separately from what the
    classifier itself will actually use, so a --config change or CLI flag
    override is always reflected on the next run's printout, and the ◀
    marker only fires for a REAL override.
    """
    from types import SimpleNamespace
    from .config import load_config, default_config
    from .cli import apply_config_overrides
    from .relic_lca import describe_absolute_quality_bands

    base_cfg = default_config()  # the true baseline every ◀ marker below compares against
    cfg = load_config(config_path)  # already handles config_path=None -> default_config()
    if lca_overrides:
        cfg = apply_config_overrides(cfg, SimpleNamespace(**lca_overrides))
    summary_cfg = cfg.get("summary", {})
    base_summary = base_cfg.get("summary", {})

    w = _tui_width()
    sep = "─" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity

    # Fallback defaults for keys default_config.toml doesn't set at all (the
    # classifier's own hardcoded .get(key, X) fallback applies in that case --
    # kept in sync with relic_lca.py's own literals for these specific keys).
    _CODE_FALLBACKS = {
        "max_stack_concentration_filter":                   1.01,
        "max_stack_concentration_filter_eukaryotes":        0.93,
        "max_stack_concentration_filter_eukaryotes_max_windows": 3.0,
        "min_mean_windows_per_ref":                         0.0,
        "ses_combined_filter":                              0.0,
        "ses_combined_max_windows_per_ref":                 5.0,
        "min_composite_authenticity":                       0.0,
        "suppress_unclassified_nodes":                      False,
        "min_confident_read_fraction":                      1.0,
    }
    DEFAULTS = {k: base_summary.get(k, v) for k, v in _CODE_FALLBACKS.items()}
    DEFAULTS["windows_rank_promote_threshold"] = base_summary.get("windows_rank_promote_threshold", 1.2)
    DEFAULTS["min_direct_reads_for_output"] = base_summary.get("min_direct_reads_for_output", 5)
    DEFAULTS["em_iterations"] = 1
    DEFAULTS["windows_capped_composite_gate"] = bool(base_summary.get("windows_capped_composite_gate", True))
    DEFAULTS["windows_capped_composite_unranked"] = bool(base_summary.get("windows_capped_composite_unranked", True))
    DEFAULTS["windows_capped_composite_min_support_fraction"] = float(
        base_summary.get("windows_capped_composite_min_support_fraction", 0.001))
    DEFAULTS["composite_version"] = str(base_summary.get("composite_version", "hybrid_above_genus"))
    DEFAULTS["min_composite_authenticity_v2"] = float(base_summary.get("min_composite_authenticity_v2", 0.50))
    DEFAULTS["min_composite_authenticity_v2_leaf"] = float(base_summary.get(
        "min_composite_authenticity_v2_leaf", min(0.35, DEFAULTS["min_composite_authenticity_v2"])))

    def _row(label: str, value: Any, default: Any, note: str = "") -> None:
        val_str = str(value)
        marker = ""
        if value != default:
            marker = "  ◀"
        note_str = f"  ({note})" if note else ""
        print(f"  {label:<48}  {val_str}{marker}{note_str}")

    hit_cfg = cfg.get("hit_filters", {})
    weights_cfg = cfg.get("weights", {})
    base_hit = base_cfg.get("hit_filters", {})
    base_weights = base_cfg.get("weights", {})

    print()
    print(sep)
    print("  RELIC-LCA classification settings")
    print(sep)

    # UniqWeight
    if no_uniweight:
        print(f"  {'UniqWeight':<48}  disabled  (--no-uniqweight)")
    elif uniqueness_index:
        print(f"  {'UniqWeight':<48}  {uniqueness_index}")
    else:
        print(f"  {'UniqWeight':<48}  auto-discover from BLAST DB dir  (*.uniqueness.db)")

    if last_train_file:
        print(f"  {'LAST train file':<48}  {last_train_file}")
    print(f"  {'LAST alignment':<48}  "
          + ("whole-read (lastal -T 1)" if last_whole_read
             else "local (lastal -T 0; --no-last-whole-read)"))

    # ── Hit filters ───────────────────────────────────────────────────────────
    print()
    print("  Hit filters  (applied to each LAST alignment; a hit failing ANY of")
    print("  these is dropped entirely and never reaches scoring below)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    top_frac = float(hit_cfg.get("top_bitscore_fraction", 0.80))
    _row("top_bitscore_fraction", top_frac, float(base_hit.get("top_bitscore_fraction", 0.80)),
         "only hits within this fraction of the read's best bitscore are kept")

    min_bs = float(hit_cfg.get("min_bitscore", 0))
    if min_bs > 0:
        _bs_note = (f"ACTIVE hard floor — hits scoring below {min_bs:g} are dropped "
                     f"before scoring/weighting even runs")
    else:
        _bs_note = ("no hard floor at this stage — bitscore still shapes the score "
                     "continuously via w₁ and the graduated bitscore floor below")
    _row("min_bitscore", min_bs, float(base_hit.get("min_bitscore", 0)), _bs_note)

    min_pid = float(hit_cfg.get("min_pident", 0))
    if min_pid > 0:
        _pid_note = (f"ACTIVE hard floor — hits below {min_pid:g}% identity are dropped "
                      f"before scoring/weighting even runs")
    else:
        _pid_note = ("no hard floor at this stage — identity still shapes the score "
                      "continuously via w₃ and the graduated identity bands below")
    _row("min_pident (%)", min_pid, float(base_hit.get("min_pident", 0)), _pid_note)

    min_qcov = float(hit_cfg.get("min_qcov", 0.0))
    if min_qcov > 0:
        _qcov_note = (f"ACTIVE hard floor — hits covering less than {min_qcov:.0%} of "
                       f"the read are dropped before scoring/weighting even runs")
    else:
        _qcov_note = ("NOT a hard floor, but NOT ignored either: every hit's coverage "
                       "still shapes the score continuously via w₂ below AND via the "
                       "graduated coverage bands below — a low-coverage hit is "
                       "discounted, never simply passed through unweighted")
    _row("min_query_coverage", min_qcov, float(base_hit.get("min_qcov", 0.0)), _qcov_note)

    # ── Per-read RELIC scoring weights ────────────────────────────────────────
    print()
    print("  Per-read RELIC score  =  bitscore^w₁ × qcov^w₂ × identity^w₃ × ...")
    print("  (relative to THIS READ's own best hit — always active regardless of")
    print("  the hard-floor settings above; see the graduated absolute bands below")
    print("  for the complementary ABSOLUTE-quality check)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    _row("w₁  bitscore exponent",
         float(weights_cfg.get("bitscore", 1.0)), float(base_weights.get("bitscore", 1.0)),
         "primary alignment quality signal")
    _row("w₂  query coverage exponent",
         float(weights_cfg.get("query_coverage", 0.85)), float(base_weights.get("query_coverage", 0.85)),
         "fraction of read covered by alignment")
    _row("w₃  identity exponent",
         float(weights_cfg.get("identity", 0.65)), float(base_weights.get("identity", 0.65)),
         "% match between read and reference")
    _row("w₄  alignment length exponent",
         float(weights_cfg.get("alignment_length", 0.30)), float(base_weights.get("alignment_length", 0.30)),
         "longer alignments are more informative")
    _row("w₅  EM support boost",
         float(weights_cfg.get("em_support", 0.30)), float(base_weights.get("em_support", 0.30)),
         "reads consistent with prior EM round are up-weighted")
    _row("w₆  taxonomic coherence",
         float(weights_cfg.get("taxonomic_coherence", 0.60)), float(base_weights.get("taxonomic_coherence", 0.60)),
         "sibling hits from the same taxon reinforce each other")
    _row("w₇  isolated hit penalty",
         float(weights_cfg.get("isolated_hit_penalty", 0.45)), float(base_weights.get("isolated_hit_penalty", 0.45)),
         "single hit with no sibling support is penalised")
    w_reg = float(weights_cfg.get("regional_prior", 0.0))
    if w_reg > 0:
        _reg_note = "ACTIVE — applied where --regional-taxa supplies ecological data for a taxon"
    else:
        _reg_note = "disabled (weight=0) — supply --regional-taxa and set weights.regional_prior>0 to enable"
    _row("w₈  regional prior", w_reg, float(base_weights.get("regional_prior", 0.0)), _reg_note)
    _ge_kingdoms = ",".join(sorted(weights_cfg.get("genus_evidence_kingdoms", ["animals"])))
    _row("genus_evidence_alpha", float(weights_cfg.get("genus_evidence_alpha", 0.25)),
         float(base_weights.get("genus_evidence_alpha", 0.25)),
         f"non-top congeners within a genus weighted by this ({_ge_kingdoms} only; 1.0 = off)")
    _row("genus_evidence_kingdoms", _ge_kingdoms,
         ",".join(sorted(base_weights.get("genus_evidence_kingdoms", ["animals"]))),
         "kingdoms the genus-evidence and quality isolated-hit rules apply to")
    _row("isolated_penalty_mode", str(weights_cfg.get("isolated_penalty_mode", "quality")),
         str(base_weights.get("isolated_penalty_mode", "quality")),
         "quality = isolated only if nothing under the parent is competitive with the read's best hit; volume = parent support share < 0.25")
    _row("ref_taxid_mode", str(weights_cfg.get("ref_taxid_mode", "max")),
         str(base_weights.get("ref_taxid_mode", "max")),
         "cross-clade reference: max = single best hit, sum = summed hit scores")

    # ── Graduated absolute-quality bands ───────────────────────────────────────
    # These are a SEPARATE, ALWAYS-ON-BY-DEFAULT mechanism from both the hard
    # floors and the w₁-w₈ weights above: a graduated multiplier based on each
    # hit's ABSOLUTE identity/coverage/bitscore (not relative to the read's own
    # best hit). This is what actually suppresses a read whose every candidate
    # hit is mediocre in an absolute sense (e.g. a single conserved-region
    # cross-mapping with no real reference for the true source organism) --
    # the relative w₁-w₈ terms alone score such a read 1.0, since it IS the
    # read's own best (only) hit. Graduated, not a hard cutoff, so a single
    # damaged/short-alignment true-positive read is discounted, never zeroed.
    bands = describe_absolute_quality_bands()
    quality_enabled = bool(weights_cfg.get("absolute_quality_enabled", True))
    print()
    print("  Graduated absolute-quality bands  (independent of the hit filters and")
    print("  w₁-w₈ above -- multiplies further into the same per-read score)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")
    if quality_enabled:
        print(f"  {'Status':<48}  ENABLED  (default; disable via weights.absolute_quality_enabled=false)")
    else:
        print(f"  {'Status':<48}  DISABLED  ◀  (weights.absolute_quality_enabled=false)")
    if quality_enabled:
        id_desc = ", ".join(
            f">={floor:g}%→×{factor:.2f}" if floor > 0 else f"else→×{factor:.2f}"
            for floor, factor in bands["identity_bands"]
        )
        cov_desc = ", ".join(
            f">={floor:.0%}→×{factor:.2f}" if floor > 0 else f"else→×{factor:.2f}"
            for floor, factor in bands["coverage_bands"]
        )
        print(f"  {'Identity bands':<48}  {id_desc}")
        print(f"  {'Coverage bands':<48}  {cov_desc}")
        print(f"  {'Bitscore floor':<48}  <{bands['bitscore_floor']:g}→×{bands['bitscore_floor_factor']:.2f}, "
              f"else→×1.00")
        print("  (fixed calibration, not config-overridable -- see relic_lca.py's")
        print("  RelicLCAClassifier._IDENTITY_QUALITY_BANDS docstring for the")
        print("  benchmark data these bands were tuned against)")

    # ── Assignment depth + damage-aware scoring ───────────────────────────────
    # These [assignment]/[damage] config.toml settings govern how far down the
    # tree RELIC-LCA descends and whether percent-identity is corrected for
    # aDNA deamination -- damage_mode alone fundamentally changes how a damaged
    # read's identity is scored, so both sections are surfaced here rather than
    # omitted. Sourced the same way as everything above: live cfg (post
    # default_config()+TOML+CLI-override merge) vs. the real default_config()
    # baseline for the ◀ marker.
    assignment_cfg = cfg.get("assignment", {})
    base_assignment = base_cfg.get("assignment", {})
    damage_cfg = cfg.get("damage", {})
    base_damage = base_cfg.get("damage", {})
    print()
    print("  Assignment depth  (how far down the tree RELIC-LCA descends before")
    print("  stopping at a stable ancestor rather than forcing a brittle call)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")
    _row("min_node_posterior", float(assignment_cfg.get("min_node_posterior", 0.65)),
         float(base_assignment.get("min_node_posterior", 0.65)),
         "min Bayesian posterior to accept a call at any rank")
    _row("min_posterior_margin", float(assignment_cfg.get("min_posterior_margin", 0.10)),
         float(base_assignment.get("min_posterior_margin", 0.10)),
         "min gap over the runner-up taxon's posterior")
    _row("min_posterior_species", float(assignment_cfg.get("min_posterior_species", 0.78)),
         float(base_assignment.get("min_posterior_species", 0.78)),
         "stricter floor specifically for species-level calls")
    _row("min_posterior_genus", float(assignment_cfg.get("min_posterior_genus", 0.72)),
         float(base_assignment.get("min_posterior_genus", 0.72)),
         "stricter floor specifically for genus-level calls")
    _row("min_posterior_family", float(assignment_cfg.get("min_posterior_family", 0.66)),
         float(base_assignment.get("min_posterior_family", 0.66)),
         "stricter floor specifically for family-level calls")
    _row("max_entropy_for_species", float(assignment_cfg.get("max_entropy_for_species", 1.80)),
         float(base_assignment.get("max_entropy_for_species", 1.80)),
         "above this posterior entropy, a species call is demoted to genus")
    _row("max_entropy_for_genus", float(assignment_cfg.get("max_entropy_for_genus", 2.20)),
         float(base_assignment.get("max_entropy_for_genus", 2.20)), "same idea, genus→family")
    _row("max_entropy_for_family", float(assignment_cfg.get("max_entropy_for_family", 3.00)),
         float(base_assignment.get("max_entropy_for_family", 3.00)), "same idea, family→order")
    _row("max_entropy_for_order", float(assignment_cfg.get("max_entropy_for_order", 3.50)),
         float(base_assignment.get("max_entropy_for_order", 3.50)), "same idea, order→class")
    _pkg_b = bool(assignment_cfg.get("assignment_package_b", True))
    _base_pkg_b = bool(base_assignment.get("assignment_package_b", True))
    _row("assignment_package_b", _pkg_b, _base_pkg_b,
         "convenience switch: default for the ladder and single-genus-skip keys below (not the entropy-ceiling ladder or LCA cap)")
    for _key, _note, _implied in (
        ("unconfigured_rank_threshold_ladder", "unconfigured ranks species..order take the next finer rank's posterior floor", True),
        ("unconfigured_rank_entropy_ceiling", "unconfigured ranks <=order take the next coarser rank's entropy ceiling (explicit opt-in; region-dependent, not recommended)", False),
        ("entropy_pullup_skip_single_genus", "no entropy pullup when all candidates share one genus", True),
    ):
        _row(_key, bool(assignment_cfg.get(_key, _pkg_b and _implied)),
             bool(base_assignment.get(_key, _base_pkg_b and _implied)), _note)
    _row("entropy_pullup_skip_single_genus_named_only",
         bool(assignment_cfg.get("entropy_pullup_skip_single_genus_named_only", _pkg_b)),
         bool(base_assignment.get("entropy_pullup_skip_single_genus_named_only", _base_pkg_b)),
         "single-genus pullup skip only when the walk stopped on a named rank (restricts entropy_pullup_skip_single_genus)")
    _row("entropy_ceiling_ladder_cap_at_order", bool(assignment_cfg.get("entropy_ceiling_ladder_cap_at_order", False)),
         bool(base_assignment.get("entropy_ceiling_ladder_cap_at_order", False)),
         "ladder-started entropy pullups stop at order (restricts unconfigured_rank_entropy_ceiling)")
    _row("entropy_pullup_cap_at_lca", bool(assignment_cfg.get("entropy_pullup_cap_at_lca", False)),
         bool(base_assignment.get("entropy_pullup_cap_at_lca", False)),
         "entropy pullup never climbs above the candidates' LCA (opt-in; adds FPs)")
    _row("walk_posterior_tolerance", float(assignment_cfg.get("walk_posterior_tolerance", 0.0)),
         float(base_assignment.get("walk_posterior_tolerance", 0.0)),
         "float slack for posterior >= threshold in the tree walk")
    _row("cross_clade_tie_broad_unclassified",
         bool(assignment_cfg.get("cross_clade_tie_broad_unclassified", True)),
         bool(base_assignment.get("cross_clade_tie_broad_unclassified", True)),
         "cross-clade ties resolved only at root/domain -> unclassified (lca_too_broad)")
    _row("outside_best_hit_floor", bool(assignment_cfg.get("outside_best_hit_floor", True)),
         bool(base_assignment.get("outside_best_hit_floor", True)),
         "raise a call to the LCA with the best raw hit's taxon when that hit is outside the called lineage and scores >= the best inside hit plus the margin")
    _row("outside_best_hit_floor_min_score_margin",
         float(assignment_cfg.get("outside_best_hit_floor_min_score_margin", 5.0)),
         float(base_assignment.get("outside_best_hit_floor_min_score_margin", 5.0)),
         "bitscore margin the outside hit must beat the inside one by (0 = a tie or better triggers the floor)")
    _row("em_lineage_prior_rank_ceiling", str(assignment_cfg.get("em_lineage_prior_rank_ceiling", "genus")),
         str(base_assignment.get("em_lineage_prior_rank_ceiling", "genus")),
         "EM lineage prior bounded to ranks at or below this (\"\" = unbounded)")
    max_rank_lvl = int(assignment_cfg.get("max_assignment_rank_level", 0))
    _row("max_assignment_rank_level", max_rank_lvl,
         int(base_assignment.get("max_assignment_rank_level", 0)),
         f"ACTIVE hard cap — any call finer than rank level {max_rank_lvl} is demoted to unclassified"
         if max_rank_lvl > 0 else "disabled (0) — no hard rank cap on how fine a call can be")
    em_coh = float(assignment_cfg.get("min_em_coherence_fraction", 0.0))
    _row("min_em_coherence_fraction", em_coh,
         float(base_assignment.get("min_em_coherence_fraction", 0.0)),
         "ACTIVE — isolated-contaminant assignments get lifted toward the sample's dominant taxon"
         if em_coh > 0 else "disabled (0) — requires em_iterations>=1 to matter even when set")

    print()
    print("  aDNA damage-aware scoring")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")
    dmode = str(damage_cfg.get("damage_mode", "auto"))
    _dmode_notes = {
        "auto": "detects antiquity from a bounded pre-pass probe (antiquity_probe_reads) — works at any em_iterations",
        "ancient": "ALWAYS treats reads as ancient — corrects pident for expected deamination",
        "modern": "NEVER applies damage correction — standard raw pident scoring",
    }
    _row("damage_mode", dmode, str(base_damage.get("damage_mode", "auto")),
         _dmode_notes.get(dmode, ""))
    _row("ancient_damage_threshold", float(damage_cfg.get("ancient_damage_threshold", 0.05)),
         float(base_damage.get("ancient_damage_threshold", 0.05)),
         "mean_damage_score above this, in \"auto\" mode, is treated as ancient")
    _row("n_terminal_bases", int(damage_cfg.get("n_terminal_bases", 5)),
         int(base_damage.get("n_terminal_bases", 5)),
         "terminal bases examined for 5'-C→T / 3'-G→A substitutions")

    # ── Post-classification output filters (summary section) ──────────────────
    print()
    print("  Post-classification output filters")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")

    win_promote = float(summary_cfg.get("windows_rank_promote_threshold", 1.2))
    if win_promote > 0:
        _win_note = (f"ACTIVE — taxa averaging fewer than {win_promote:g} covered windows "
                      f"per reference have their direct reads promoted to the nearest "
                      f"surviving ancestor instead of being reported at this rank")
    else:
        _win_note = "disabled — no soft rank promotion happens (0.0 = off, not just a low threshold)"
    _row("windows_rank_promote_threshold", win_promote,
         DEFAULTS["windows_rank_promote_threshold"], _win_note)
    _row("max_stack_concentration_filter",
         float(summary_cfg.get("max_stack_concentration_filter", 1.01)),
         DEFAULTS["max_stack_concentration_filter"],
         "hard stacking filter (all taxa)")
    _row("max_stack_concentration_filter_eukaryotes",
         float(summary_cfg.get("max_stack_concentration_filter_eukaryotes", 0.93)),
         DEFAULTS["max_stack_concentration_filter_eukaryotes"],
         "eukaryote stacking filter")
    _row("min_direct_reads_for_output",
         int(summary_cfg.get("min_direct_reads_for_output", 5)),
         DEFAULTS["min_direct_reads_for_output"],
         "min direct reads to report a taxon")
    ses = float(summary_cfg.get("ses_combined_filter", 0.0))
    ses_win = float(summary_cfg.get("ses_combined_max_windows_per_ref", 5.0))
    _row("ses_combined_filter",
         ses, DEFAULTS["ses_combined_filter"],
         f"ACTIVE — paired with ses_combined_max_windows={ses_win:g}" if ses > 0
         else "disabled (0.0 = off)")
    min_auth = float(summary_cfg.get("min_composite_authenticity", 0.0))
    _row("min_composite_authenticity", min_auth,
         DEFAULTS["min_composite_authenticity"],
         f"ACTIVE — taxa scoring below {min_auth:g} on the composite score below are suppressed"
         if min_auth > 0 else "disabled (0.0 = off) — every taxon passes this filter regardless of score")
    _cv = str(summary_cfg.get("composite_version", "hybrid_above_genus"))
    _cv_notes = {
        "hybrid_above_genus": "v1 gate for every row, plus the v2 gate for rows above genus rank",
        "1": "v1 gate only",
        "hybrid": "v1 or v2 gate at every rank",
    }
    _row("composite_version", _cv, DEFAULTS["composite_version"],
         _cv_notes.get(_cv, "unrecognised value: v1 gate only"))
    _v2 = float(summary_cfg.get("min_composite_authenticity_v2", 0.50))
    _row("min_composite_authenticity_v2", _v2, DEFAULTS["min_composite_authenticity_v2"],
         "v2 threshold, above-genus rows with a surviving descendant (hybrid modes; 0 = off)")
    _row("min_composite_authenticity_v2_leaf",
         float(summary_cfg.get("min_composite_authenticity_v2_leaf", min(0.35, _v2))),
         DEFAULTS["min_composite_authenticity_v2_leaf"],
         "v2 threshold, last-surviving above-genus rows (hybrid_above_genus only)")
    _cap_gate = bool(summary_cfg.get("windows_capped_composite_gate", True))
    _row("windows_capped_composite_gate", _cap_gate, DEFAULTS["windows_capped_composite_gate"],
         "ACTIVE — windows-capped unranked clades / tiny-support rows are judged by the composite gate"
         if _cap_gate else "off — windows-capped rows (direct reads promoted) skip the composite gate")
    _row("windows_capped_composite_unranked",
         bool(summary_cfg.get("windows_capped_composite_unranked", True)),
         DEFAULTS["windows_capped_composite_unranked"],
         "with the gate on: judge capped unranked clades (never the root)")
    _row("windows_capped_composite_min_support_fraction",
         float(summary_cfg.get("windows_capped_composite_min_support_fraction", 0.001)),
         DEFAULTS["windows_capped_composite_min_support_fraction"],
         "with the gate on: judge capped rows below this share of the sample's classified reads")
    _row("suppress_unclassified_nodes",
         bool(summary_cfg.get("suppress_unclassified_nodes", False)),
         DEFAULTS["suppress_unclassified_nodes"])

    # ── Composite authenticity formula ────────────────────────────────────────
    print()
    print("  Composite authenticity score  (0–1; used for filtering and spider chart)")
    print(f"  {'─' * 48}  {'─' * 10}  ─────")
    print(f"  {'Component':<48}  {'Weight':>6}  Description")
    print(f"  {'─' * 48}  {'─' * 6}  ─────────")
    for label, weight, note in [
        ("Posterior probability (LCA fit)",    "25%", "Bayesian posterior mean across assigned reads"),
        ("Genomic windows (breadth proxy)",    "20%", "log-scaled distinct reference windows covered"),
        ("Gini uniformity (anti-stacking)",    "15%", "1 − Gini: 0=stacked, 1=uniform coverage"),
        ("SES uniformity (anti-stacking)",     "15%", "1 / stack_excess_score"),
        ("Reference breadth",                 "10%", "fraction of reference length covered"),
        ("aDNA damage score",                  " 7%", "terminal C→T / G→A rate (scaled by kingdom)"),
        ("Per-reference SES",                  " 5%", "catches stacking diluted by clean accessions"),
        ("Read count (log-scaled)",            " 3%", "saturates at ~10,000 reads"),
    ]:
        print(f"  {label:<48}  {weight:>6}  {note}")
    print("  (damage weight reduced for short-reference kingdoms: fungi, protists)")

    using_defaults = not any(k in summary_cfg for k in DEFAULTS) and not hit_cfg and not weights_cfg
    if using_defaults:
        print()
        print("  All settings at defaults.  Override via --config TOML.")

    print(sep, flush=True)


def print_batch_summary(
    outdir: Any,
    samples: List[Dict[str, Any]],
    elapsed_sec: float,
    n_ok: int,
    n_failed: int,
    run_log_path: Any = None,
    batch_stats_path: Any = None,
    batch_fltcomp_path: Any = None,
    merged_sqlite: Any = None,
    config_path: Any = None,
) -> None:
    """Print end-of-run summary with output file locations and per-sample top taxa."""
    import sqlite3 as _sqlite3
    import json as _json
    import csv as _csv

    w = _tui_width()
    sep_d = "═" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity
    sep_l = "─" * (w - 1)  # 1 col short of full width: avoids terminal wrap-boundary ambiguity

    print()
    print(sep_d)
    print(f"  Batch complete  ──  {_fmt_elapsed(elapsed_sec)}"
          f"  ──  {n_ok} ok"
          + (f"  ·  {n_failed} FAILED" if n_failed else ""))
    print(sep_d)

    outdir_p = Path(str(outdir))
    libs_dir = outdir_p / "Libraries"

    fillet_files: List[Path] = []
    if libs_dir.exists():
        fillet_files = sorted(libs_dir.glob("*.fillet"))

    # ── Parse batch_stats.tsv ────────────────────────────────────────────────
    stats_p = Path(str(batch_stats_path or (outdir_p / "batch_stats.tsv")))
    stats_rows: Dict[str, Dict[str, str]] = {}
    if stats_p.exists():
        try:
            with open(stats_p, newline="", encoding="utf-8") as _f:
                reader = _csv.DictReader(_f, delimiter="\t")
                for row in reader:
                    lib_id = row.get("Library_ID", "")
                    if lib_id:
                        stats_rows[lib_id] = row
        except Exception:
            pass

    def _si(key: str, row: Dict[str, str], default: str = "?") -> str:
        v = row.get(key, "")
        return v if v else default

    def _fi(key: str, row: Dict[str, str]) -> Optional[float]:
        v = row.get(key, "")
        try:
            return float(v)
        except (ValueError, TypeError):
            return None

    # ── Read funnel (aggregate across all samples) ────────────────────────────
    print()
    print("  Read processing funnel")
    print("  " + sep_l[2:])

    if stats_rows:
        # Column widths
        id_w = max((len(s["library_id"]) for s in samples), default=10)
        id_w = max(id_w, 8)
        cols_h = f"  {'Library':<{id_w}}  {'Raw':>10}  {'Dedup':>10}  {'Screened':>10}  {'LAST hits':>10}  {'Assigned':>10}  {'Taxa':>6}  {'Dmg%':>5}  Status"
        print(cols_h)
        print("  " + "─" * (len(cols_h) - 2))

        total_raw = total_dedup = total_hits = total_assigned = 0
        failed_libs: List[str] = []

        for s in samples:
            lib_id = s["library_id"]
            row = stats_rows.get(lib_id, {})
            # Raw: prefer Raw_Reads; fall back to After_Adapter_Trim as best proxy
            raw = _fi("Raw_Reads", row) or _fi("After_Adapter_Trim", row)
            dedup = _fi("After_Dedup", row)
            # Into LAST aligner
            into_last = _fi("Into_Screening", row) or dedup
            # LAST hits: prefer explicit column; fall back to assigned + unassigned
            hits = _fi("Reads_With_Hits", row)
            if hits is None:
                _assigned = _fi("Reads_Assigned", row) or 0
                _unass = _fi("Reads_Unassigned", row) or 0
                if _assigned or _unass:
                    hits = _assigned + _unass
            assigned = _fi("Reads_Assigned", row)
            taxa = _fi("Taxa_With_Reads", row)
            dmg = _fi("Mean_Damage_Score", row)
            status = _si("Status", row, "?")

            def _fmt_n(v: Optional[float]) -> str:
                return f"{int(v):,}" if v is not None else "?"

            dmg_str = f"{dmg * 100:.1f}" if dmg is not None else "?"
            print(
                f"  {lib_id:<{id_w}}"
                f"  {_fmt_n(raw):>10}"
                f"  {_fmt_n(dedup):>10}"
                f"  {_fmt_n(into_last):>10}"
                f"  {_fmt_n(hits):>10}"
                f"  {_fmt_n(assigned):>10}"
                f"  {_fmt_n(taxa):>6}"
                f"  {dmg_str:>5}"
                f"  {status}"
            )
            if raw:
                total_raw += int(raw)
            if dedup:
                total_dedup += int(dedup)
            if hits:
                total_hits += int(hits)
            if assigned:
                total_assigned += int(assigned)
            if status not in ("complete", "ok"):
                failed_libs.append(lib_id)

        print("  " + "─" * (len(cols_h) - 2))
        pct_ass = f"{total_assigned / total_raw * 100:.1f}%" if total_raw > 0 else "?"
        print(
            f"  {'TOTAL':<{id_w}}"
            f"  {total_raw:>10,}"
            f"  {total_dedup:>10,}"
            f"  {'—':>10}"
            f"  {total_hits:>10,}"
            f"  {total_assigned:>10,}"
            # Taxa counts are per-sample distinct-taxon tallies, NOT additive across
            # samples (a bacterium detected in 5 of 6 scenarios would be counted 5x)
            # -- omit the sum rather than print a misleading number, same as the
            # "into_last" column above which isn't meaningfully summable either.
            f"  {'—':>6}"
            f"  {'':>5}"
            f"  {pct_ass} assigned"
        )
        if failed_libs:
            print()
            print(f"  WARNINGS: {len(failed_libs)} librar{'ies' if len(failed_libs) != 1 else 'y'} did not complete: {', '.join(failed_libs)}")
    else:
        print("  (batch_stats.tsv not found)")

    # ── Reconciliation check (per sample) ───────────────────────────────────────
    # read_fate.reconcile_counts()'s "balances" invariant: every preprocessed read
    # must produce exactly one read_assignments.tsv row. A False here means reads
    # are silently vanishing somewhere in the pipeline (e.g. the zero-LAST-hit
    # population that never reaches classify_read() at all) -- surfaced loudly
    # here rather than only in pipeline_summary.json, since that file is easy to
    # never open.
    try:
        from .metagenome import _DIR_RUNDATA
        _mismatches: List[str] = []
        _total_unaccounted = 0
        for s in samples:
            lib_id = s["library_id"]
            ps_path = outdir_p / _DIR_RUNDATA / lib_id / "pipeline_summary.json"
            if not ps_path.exists():
                continue
            try:
                _ps = _json.loads(ps_path.read_text(encoding="utf-8"))
            except Exception:
                continue
            _rec = _ps.get("reconciliation") or {}
            if _rec.get("balances") is False:
                _gap = abs((_rec.get("n_after_dedup") or 0) - (_rec.get("n_assignment_rows") or 0))
                _total_unaccounted += _gap
                _mismatches.append(f"{lib_id} ({_gap:,})")
        if _mismatches:
            print()
            print(
                f"  RECONCILIATION MISMATCH: {_total_unaccounted:,} reads unaccounted across "
                f"{len(_mismatches)} sample{'s' if len(_mismatches) != 1 else ''}: {', '.join(_mismatches)}"
            )
    except Exception:
        pass

    # ── Read fate & rank distribution ──────────────────────────────────────────
    # "How many reads were kicked out at each step, by which measure, and how far
    # did the rest resolve (subspecies/species/genus/... vs never aligned/assigned)"
    # -- condensed cross-sample tables here; full per-sample detail written to a
    # file since read_fate.format_fate_table()'s box tables run ~20-30 lines each.
    print()
    print("  Read fate & rank distribution  (per sample)")
    print("  " + sep_l[2:])
    try:
        from .read_fate import (
            read_fate_from_outdir, format_fate_table,
            rank_distribution_from_tsv, hit_filter_reason_breakdown_from_tsv,
            hit_filter_reason_breakdown_from_ledger, hit_filter_reason_column_present,
            DEFAULT_HIT_FILTER_THRESHOLDS,
        )

        _thresholds = None
        if config_path:
            try:
                from .config import load_config
                _hf = load_config(str(config_path)).get("hit_filters", {})
                _thresholds = {
                    k: float(_hf.get(k, v)) for k, v in DEFAULT_HIT_FILTER_THRESHOLDS.items()
                }
            except Exception:
                pass

        # Local import (not top-level): metagenome.py imports LiveBatchDisplay from
        # this module, so importing metagenome.py's constants back at THIS module's
        # top level would be circular.
        from .metagenome import _DIR_ANALYSES

        fate_by_sample = {r.sample_id: r for r in read_fate_from_outdir(outdir_p)}
        rank_by_sample: Dict[str, Dict[str, int]] = {}
        reason_by_sample: Dict[str, Dict[str, int]] = {}
        # True only if every sample that contributed a reason breakdown had the
        # exact hit_filter_reason column (plan Part 3, Gap B) -- a batch mixing
        # pre-Phase-2 and post-Phase-2 runs in one outdir keeps the cautious
        # "(approximate)" label rather than overclaiming precision.
        _reason_source_exact = True
        for _idx, s in enumerate(samples, start=1):
            lib_id = s["library_id"]
            tsv_path = outdir_p / _DIR_ANALYSES / lib_id / f"{lib_id}.read_assignments.tsv"
            if not tsv_path.exists():
                # Pre-migration / bare `fillet classify` layout fallback.
                tsv_path = outdir_p / f"{lib_id}.read_assignments.tsv"
            if not tsv_path.exists():
                continue
            # print_batch_summary() runs AFTER LiveBatchDisplay.stop() (the live
            # footer is already torn down by this point), and each of these two
            # calls streams the sample's full read_assignments.tsv -- one row per
            # READ, not per taxon, so a large sample (millions of reads) can take
            # real minutes with zero visible output otherwise -- indistinguishable
            # from a genuine hang from the outside (no footer, no log line) even
            # though the process is actively burning CPU the whole time.
            print(f"  Computing read-fate summary [{_idx}/{len(samples)}]  {lib_id} ...", flush=True)
            try:
                rank_by_sample[lib_id] = rank_distribution_from_tsv(tsv_path)
            except Exception:
                pass
            try:
                if hit_filter_reason_column_present(tsv_path):
                    reason_by_sample[lib_id] = hit_filter_reason_breakdown_from_ledger(tsv_path)
                else:
                    reason_by_sample[lib_id] = hit_filter_reason_breakdown_from_tsv(
                        tsv_path, thresholds=_thresholds)
                    _reason_source_exact = False
            except Exception:
                pass

        if not fate_by_sample and not rank_by_sample:
            print("  (no read_assignments.tsv / .fillet read-fate data found)")
        else:
            id_w2 = max((len(s["library_id"]) for s in samples), default=10)
            id_w2 = max(id_w2, 8)

            if fate_by_sample:
                fate_h = (f"  {'Library':<{id_w2}}  {'Assigned':>10}  {'EM-demot':>9}  "
                          f"{'LCAbroad':>9}  {'RankCap':>8}  {'OtherUnc':>9}  "
                          f"{'NoHit':>10}  {'Filtered':>9}")
                print(fate_h)
                print("  " + "─" * (len(fate_h) - 2))
                for s in samples:
                    lib_id = s["library_id"]
                    r = fate_by_sample.get(lib_id)
                    if r is None:
                        continue
                    def _c(fate, _r=r):
                        return _r.count(fate) or 0
                    print(
                        f"  {lib_id:<{id_w2}}"
                        f"  {_c('assigned'):>10,}"
                        f"  {_c('unclassified_em_demoted'):>9,}"
                        f"  {_c('unclassified_lca_broad'):>9,}"
                        f"  {_c('unclassified_rank_capped'):>8,}"
                        f"  {_c('unclassified_other'):>9,}"
                        f"  {_c('unclassified_no_hits'):>10,}"
                        f"  {_c('excluded_by_filter'):>9,}"
                    )
                print()

            if rank_by_sample:
                print("  Rank depth of assigned reads  (+ never aligned / never assigned)")
                rank_h = (f"  {'Library':<{id_w2}}  {'Subsp/Strn':>10}  {'Species':>9}  "
                          f"{'Genus':>9}  {'Family':>9}  {'Order+':>9}  "
                          f"{'NotAssgn':>9}  {'NotAlign':>9}")
                print(rank_h)
                print("  " + "─" * (len(rank_h) - 2))
                for s in samples:
                    d = rank_by_sample.get(s["library_id"])
                    if d is None:
                        continue
                    print(
                        f"  {s['library_id']:<{id_w2}}"
                        f"  {d['subspecies_or_below']:>10,}"
                        f"  {d['species']:>9,}"
                        f"  {d['genus']:>9,}"
                        f"  {d['family']:>9,}"
                        f"  {d['order_or_above']:>9,}"
                        f"  {d['not_assigned']:>9,}"
                        f"  {d['not_aligned']:>9,}"
                    )
                print()

            if reason_by_sample and any(sum(d.values()) for d in reason_by_sample.values()):
                _reason_header_suffix = "" if _reason_source_exact else "  (approximate — best raw hit only)"
                print(f"  Why no-valid-hit reads were excluded{_reason_header_suffix}")
                reason_h = (f"  {'Library':<{id_w2}}  {'NotAlign':>9}  {'LowBitscr':>9}  "
                            f"{'ShortAln':>9}  {'LowIdent':>9}  {'LowQcov':>8}  "
                            f"{'ReadLen':>8}  {'Other':>7}")
                print(reason_h)
                print("  " + "─" * (len(reason_h) - 2))
                for s in samples:
                    d = reason_by_sample.get(s["library_id"])
                    if d is None:
                        continue
                    print(
                        f"  {s['library_id']:<{id_w2}}"
                        f"  {d['not_aligned']:>9,}"
                        f"  {d['low_bitscore']:>9,}"
                        f"  {d['short_alignment']:>9,}"
                        f"  {d['low_identity']:>9,}"
                        f"  {d['low_query_coverage']:>8,}"
                        f"  {d['read_length']:>8,}"
                        f"  {d['other']:>7,}"
                    )
                print()

            if fate_by_sample:
                fate_report_path = outdir_p / "read_fate_report.txt"
                try:
                    with open(fate_report_path, "w", encoding="utf-8") as fh:
                        for s in samples:
                            r = fate_by_sample.get(s["library_id"])
                            if r is not None:
                                fh.write(format_fate_table(r) + "\n\n")
                    print(f"  Full per-sample read-fate detail: {fate_report_path}")
                except OSError:
                    pass

            # Read-fate ledger (read-fate ledger plan Phase 5, --read-ledger):
            # one row per input read, spanning preprocessing -> screening ->
            # alignment -> hit filtering -> RELIC-LCA -> post-classification
            # filters. Off by default -- only printed when at least one
            # sample actually has one.
            _n_ledgers = sum(
                1 for s in samples
                if (outdir_p / _DIR_ANALYSES / s["library_id"] / f"{s['library_id']}.read_ledger.manifest.json").exists()
            )
            if _n_ledgers:
                print(f"  Read-fate ledger: {_n_ledgers} sample(s) -- Analyses/<sample>/<sample>.read_ledger.*")
    except Exception as _exc:
        print(f"  (read fate summary unavailable: {_exc})")

    # ── Per-sample top taxa ───────────────────────────────────────────────────
    print()
    print("  Top taxa per sample  (by direct weighted reads)")
    print("  " + sep_l[2:])

    RANKS = ("species", "genus", "family")
    TOP_N = 3

    def _query_fillet(fillet_path: Path) -> Optional[Dict[str, Any]]:
        """Return dict with top_taxa, versions_json, damage_summary from a .fillet SQLite DB."""
        try:
            con = _sqlite3.connect(str(fillet_path), timeout=5.0,
                                   check_same_thread=False)
            con.row_factory = _sqlite3.Row

            # Top taxa by direct_weighted_reads (stored inside metrics_json)
            rows = con.execute(
                """
                SELECT t.name, t.rank, s.metrics_json
                FROM   taxon t
                JOIN   summary s ON t.taxid = s.taxid
                WHERE  t.rank IN ('species','genus','family')
                """
            ).fetchall()
            by_rank: Dict[str, List[tuple]] = {}
            dmg_scores: List[float] = []
            for row in rows:
                try:
                    m = _json.loads(row["metrics_json"])
                    dwr = float(m.get("direct_weighted_reads", 0) or 0)
                    if dwr > 0:
                        by_rank.setdefault(row["rank"], []).append((row["name"], dwr))
                    dmg = m.get("mean_damage_score")
                    if dmg:
                        dmg_scores.append(float(dmg))
                except Exception:
                    pass

            for rank in by_rank:
                by_rank[rank].sort(key=lambda x: x[1], reverse=True)

            # Software versions
            versions_json: str = ""
            try:
                v_row = con.execute(
                    "SELECT value FROM meta WHERE key='versions_json'"
                ).fetchone()
                if v_row:
                    versions_json = v_row[0]
            except Exception:
                pass

            con.close()
            return {
                "by_rank": by_rank,
                "mean_dmg": sum(dmg_scores) / len(dmg_scores) if dmg_scores else None,
                "versions_json": versions_json,
            }
        except Exception:
            return None

    versions_json_str: str = ""
    for s in samples:
        lib_id = s["library_id"]
        fillet_p = libs_dir / f"{lib_id}.fillet"
        if not fillet_p.exists():
            fillet_p = libs_dir / f"{lib_id}.fltmerge"

        print(f"  {lib_id}")
        if not fillet_p.exists():
            print("    (output not found — may have failed or still running)")
            continue

        result = _query_fillet(fillet_p)
        if result is None:
            print("    (could not read database)")
            continue

        by_rank = result["by_rank"]
        if not by_rank:
            print("    (no taxa with direct reads)")
        else:
            for rank in RANKS:
                entries = by_rank.get(rank, [])[:TOP_N]
                if entries:
                    top_str = "  |  ".join(
                        f"{name}  ({reads:,.0f})" for name, reads in entries
                    )
                    print(f"    {rank:<10}  {top_str}")

        dmg = result.get("mean_dmg")
        if dmg is not None:
            print(f"    {'mean damage':<10}  {dmg * 100:.2f}%  (across taxa with direct reads)")

        if result.get("versions_json") and not versions_json_str:
            versions_json_str = result["versions_json"]

    # ── Software versions ─────────────────────────────────────────────────────
    if versions_json_str:
        try:
            vd = _json.loads(versions_json_str)
            print()
            print("  Software versions  (recorded in output databases)")
            print("  " + sep_l[2:])
            KEY_TOOLS = ["fillet", "fastp", "krakenuniq", "kraken2", "lastdb", "lastal",
                         "blastdbcmd", "PyQt6"]
            for tool in KEY_TOOLS:
                info = vd.get(tool)
                if info:
                    ver = info.get("version", "?")
                    if ver and ver not in ("not found", "unknown flag: --version", "USAGE"):
                        # strip "lastdb 1650" → "1650" (tool name repeated in version string)
                        if ver.lower().startswith(tool.lower() + " "):
                            ver = ver[len(tool) + 1:].strip()
                        print(f"  {tool:<18}  {ver}")
        except Exception:
            pass

    # ── Output files ─────────────────────────────────────────────────────────
    print()
    print("  Output files")
    print("  " + sep_l[2:])

    if fillet_files:
        print(f"  {'Individual DBs':<22}  {libs_dir}/")
        for fp in fillet_files:
            try:
                sz = fp.stat().st_size
                sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
            except OSError:
                sz_str = "?"
            print(f"    {fp.name:<40}  {sz_str}")
    else:
        print(f"  {'Individual DBs':<22}  (none found in {libs_dir})")

    # comparison .fltcomp
    fltcomp_p: Optional[Path] = None
    if merged_sqlite:
        fltcomp_p = Path(str(merged_sqlite))
    else:
        candidate = outdir_p / "Libraries" / "batch.fltcomp"
        if candidate.exists():
            fltcomp_p = candidate

    if fltcomp_p and fltcomp_p.exists():
        try:
            sz = fltcomp_p.stat().st_size
            sz_str = f"{sz / 1e6:.1f} MB" if sz < 1e9 else f"{sz / 1e9:.2f} GB"
        except OSError:
            sz_str = "?"
        print(f"  {'Comparison DB':<22}  {fltcomp_p}  ({sz_str})")
    else:
        print(f"  {'Comparison DB':<22}  (not generated — use 'fillet merge' to create)")

    if stats_p.exists():
        print(f"  {'Batch stats TSV':<22}  {stats_p}")
        print(f"  {'Batch stats XLSX':<22}  {stats_p.with_suffix('.xlsx')}")

    log_p = Path(str(run_log_path or (outdir_p / "batch_run_log.txt")))
    if log_p.exists():
        print(f"  {'Run log':<22}  {log_p}")

    screening_dir = outdir_p / "screening"
    if screening_dir.exists():
        print(f"  {'Screening reports':<22}  {screening_dir}/")

    shared_db = outdir_p / "shared_last_db"
    if shared_db.exists():
        try:
            total_sz = sum(f.stat().st_size for f in shared_db.iterdir() if f.is_file())
            sz_str = f"{total_sz / 1e9:.1f} GB"
        except OSError:
            sz_str = "?"
        print(f"  {'Shared LAST DB':<22}  {shared_db}/  ({sz_str})")

    # ── Next steps ────────────────────────────────────────────────────────────
    print()
    print("  Next steps")
    print("  " + sep_l[2:])
    print("  1.  Open the GUI to explore results interactively:")
    if fltcomp_p and fltcomp_p.exists():
        print(f"        fillet gui {fltcomp_p}")
        print(f"        (comparison view — all {n_ok} samples side-by-side)")
    elif fillet_files:
        for fp in fillet_files[:3]:
            print(f"        fillet gui {fp}")
    else:
        print("        fillet gui <path/to/library.fillet>")
    print()
    print("  2.  Compare samples (if not already done):")
    print(f"        fillet merge --input {libs_dir}/*.fillet --output comparison.fltcomp")
    print()
    print("  3.  Review per-sample stats:")
    print(f"        {stats_p}")
    if log_p.exists():
        print(f"        {log_p}")
    print()
    print("  4.  Check plausibility / ecological context (if --regional-taxa was used):")
    print("        Look for eco_support / pal_support badges in the auth panel")
    print()
    print("  5.  For publication figures:")
    print("        File → Export publication figure  (in the GUI)")
    print("        Or: fillet plot <library.fillet> --format pdf")

    # ── Hidden wave-footer minigame recap ───────────────────────────────────────
    # Only shown if the player actually played this run (never touched the arrow
    # keys → every session_* stat stays at its zeroed __init__ default) -- no point
    # cluttering the report for the common case of nobody finding/using the game.
    if (_wave_anim.session_total_fish > 0 or _wave_anim.session_shark_deaths > 0
            or _wave_anim.session_horror_deaths > 0 or _wave_anim.session_dolphin_thefts > 0):
        print()
        print("  Wave-footer minigame")
        print("  " + sep_l[2:])
        # Icon legend so the sprites in the live footer actually mean something --
        # the horror icon here (🦑) is the same glyph _MONSTER_TYPES[0] renders on
        # screen, not an invented one (the abyssal octopus 🐙 is the rarer variant).
        print("  Legend:  🐟 fish   🦈 shark   🦑 eldritch horror   🐬 dolphin (fish thief)")
        cause_label = {
            "shark": "shark attack",
            "horror": "eldritch horror",
            "quit": "quit (no death)",
        }.get(_wave_anim.session_best_survival_cause,
              _wave_anim.session_best_survival_cause or "n/a")
        print(f"  🐟 Fish caught (total):        {_wave_anim.session_total_fish}")
        print(f"  🦈 Shark deaths (total):       {_wave_anim.session_shark_deaths}")
        print(f"  🦑 Eldritch horror deaths:     {_wave_anim.session_horror_deaths}")
        print(f"  🐬 Dolphin thefts (fish stolen): {_wave_anim.session_dolphin_thefts}")
        print(f"  ⛵ Longest life this run:      "
              f"{_wave_anim.session_best_survival:.0f}s  ({cause_label})")
        print(f"  🏆 Best single-life catch:     {_wave_anim.session_best_catch}")

    print()
    print(sep_d)
    print(flush=True)


# ---------------------------------------------------------------------------
# LiveBatchDisplay — scroll-region sticky footer
# ---------------------------------------------------------------------------

class LiveBatchDisplay:
    """
    Persistent footer using a terminal scroll region.

    On TTY: reserves the bottom FOOTER_HEIGHT rows via ANSI DECSTBM
    (\033[1;{N}r).  Normal output scrolls in rows 1 to N; the footer stays
    pinned below.  Background thread redraws every 2 s unconditionally —
    subprocess output does NOT affect the footer.

    On non-TTY (piped/tee): periodic one-line status prints to stdout.
    """

    def __init__(self, n_samples: int, global_total: int = 0, verbose: bool = True):
        self._n_samples = n_samples
        self._verbose = verbose

        # Open /dev/tty directly so the footer renders even when stdout is piped
        # to an external `tee` command (which makes isatty() return False on the
        # pipe end, breaking scroll-region mode).  Falls back to the real stdout
        # if /dev/tty cannot be opened (CI, batch job, true non-TTY run).
        #
        # buffering=64KiB (rather than the default) is deliberate: Python opens a
        # TTY path in text mode with line_buffering=True by default -- a plain
        # `open(path, "w")` flushes on every embedded "\n", independent of any
        # explicit .flush() call. A confirmed resize's
        # just_resized handling in _draw_footer() writes a burst of escape
        # sequences that includes a `for _ in range(FOOTER_HEIGHT): write("\n")`
        # loop -- under line buffering, each of those newlines is its own flush,
        # i.e. its own write() syscall, splitting one logical "frame" into many
        # separate writes to the SAME physical terminal that ordinary log output
        # (this process's own stdout, and any subprocess's inherited stdout) is
        # ALSO concurrently writing to via a different fd, with no OS-level
        # ordering guarantee between the two (the two-fd race already
        # acknowledged, narrowly, in the diagnostic-note-ordering comment further
        # down). Every one of those extra flush points is an extra window for a
        # concurrent log line to land physically interleaved mid-burst, appearing
        # as an orphaned progress-bar fragment, detached from its own label, baked
        # into the scrolled-back log with gaps around it. Forcing a real block buffer
        # means the whole burst accumulates in userspace and reaches the kernel
        # in as few writes as this method's own explicit .flush() calls allow
        # (already present at every point content must actually become visible),
        # not on every embedded newline -- narrowing, though per the two-fd
        # structure not fully eliminating, that window.
        _dev_tty = None
        try:
            _dev_tty = open("/dev/tty", "w", buffering=1 << 16)  # noqa: WPS515
        except OSError:
            pass

        if _dev_tty is not None:
            self._is_tty = bool(verbose)
            self._tty_out = _dev_tty
            self._owns_tty = True
        else:
            _real = getattr(sys.stdout, "_real", sys.stdout)
            self._is_tty = verbose and _real.isatty()
            self._tty_out = _real
            self._owns_tty = False

        # Phase state
        self._phase_n = 0
        self._phase_total = 2
        self._phase_label = ""
        self._phase_n_samples = n_samples
        self._phase_done = 0
        self._phase_start = time.time()
        self._phase_times: List[float] = []

        # Global state
        self._global_start = time.time()

        # Active sample
        self._active_lib_id: Optional[str] = None
        self._active_stage: str = ""
        self._active_t0: float = 0.0
        self._active_idx: int = 0   # 1-indexed position of the in-progress sample

        # Recent completions: (lib_id, right_label)
        self._recent: List[Tuple[str, str]] = []

        # Scroll region tracking
        self._scroll_bottom: int = 0
        # Debounce for _draw_footer()'s resize detection: a terminal-size read that
        # differs from the current geometry must repeat on the NEXT tick before it's
        # treated as a real resize. Guards against a one-off bad/transient read (e.g.
        # from `screen` attach/detach) triggering the resize-clear against a size that
        # was never real -- a genuine resize persists across ticks by definition, a
        # spurious flicker doesn't.
        self._pending_size: Optional[Tuple[int, int]] = None
        self._pending_count: int = 0
        # Wall-clock timestamp (time.monotonic()) of the first tick that sighted
        # the CURRENT self._pending_size candidate. _RESIZE_CONFIRM_TICKS alone
        # only guarantees N consecutive _draw_footer() *calls* agree -- it says
        # nothing about elapsed real time, and _draw_footer() is also invoked
        # directly (not just from the ~2s-interval bg thread) from event-driven
        # call sites (sample_starting/sample_done/set_phase/...), which can fire
        # in a rapid burst milliseconds apart. A second resize arriving before the
        # terminal/multiplexer finishes repainting from the first one can leave
        # footer glyphs stuck in the plain scrolling region even though the first
        # resize was clean -- consistent with acting on a just-read new size before
        # the terminal/multiplexer (`screen` in particular does its own internal
        # reflow) has actually finished repainting itself to match it, so our own
        # absolute-cursor writes land against geometry that is about to be stomped
        # on by the terminal's own delayed catch-up repaint. Requiring a minimum
        # elapsed time (_RESIZE_SETTLE_SEC), in addition to the tick count, before
        # ever acting on a resize gives that repaint time to finish.
        self._pending_size_first_seen: float = 0.0
        # Scroll-region defense against rapid resize oscillation (see
        # _RESIZE_PROTECT_TICKS). A resize resets the terminal's DECSTBM scroll
        # margins (xterm/screen -- and the pyte terminal emulator -- all
        # drop the region on resize); the debounced confirm path re-establishes it,
        # but during an oscillation that never confirms, the region would otherwise
        # stay dropped for the whole flap and log output would scroll the full
        # screen, dragging footer content into scrollback. _last_raw_size is the
        # previous tick's RAW physical reading (used to notice a resize even when
        # the debounce is masking it); _unstable_ticks counts consecutive ticks the
        # physical size disagrees with committed geometry (regardless of whether the
        # disagreeing size is identical each tick, unlike _pending_count);
        # _min_unstable_rows is the smallest physical height seen during the current
        # instability run, so the defensive region can be clamped to fit every size
        # the terminal is bouncing between.
        #
        # _last_protect_bottom tracks the bottom margin the LAST protective assert
        # actually used (0 = none asserted yet this instability run). A sustained
        # oscillation that dips to a small size and later grows back tall again
        # keeps _min_unstable_rows clamped to the smallest dip (by design -- the
        # terminal could revisit that size at any tick), which means the protective
        # bottom margin can shrink from one assert to the next even while nothing
        # has repainted the rows that fall out of the newly-smaller region. Left
        # alone, whatever was last physically written to those now-excluded rows
        # (an earlier log line, or the frozen footer's last-good frame) just sits
        # there stale -- and since a raster top-to-bottom read of the screen sees
        # the smaller region's freshly-scrolled content ABOVE those stale leftover
        # rows, it looks exactly like log lines rendering out of chronological
        # order: LOG lines from ticks after a shrink appear, in screen/history
        # order, before older LOG lines physically stuck below the new margin. Recorded
        # so _assert_protective_region() can blank precisely the newly-excluded
        # band on a further shrink, rather than leaving it stale.
        self._last_raw_size: Optional[Tuple[int, int]] = None
        self._unstable_ticks: int = 0
        self._min_unstable_rows: int = 0
        self._last_protect_bottom: int = 0
        # True once _terminal_size() has obtained an actual tty/stdout reading at
        # least once THIS call; see _terminal_size()'s docstring. Defaults True so
        # tests that monkeypatch _terminal_size() wholesale (bypassing the real
        # implementation that maintains this flag) get the pre-existing "trust the
        # returned size immediately" behavior unchanged.
        self._had_real_size: bool = True

        # Threading
        self._lock = threading.Lock()
        self._stop_event = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self._last_fallback: float = 0.0

        # Cached psutil.Process handles for this process's own subprocess tree
        # (fastp/krakenuniq/lastal/...), keyed by pid — see _cpu_str(). psutil's
        # cpu_percent(interval=None) needs the SAME Process object across calls to
        # report a meaningful delta; a fresh object every redraw always reads 0.
        self._proc_cache: Dict[int, Any] = {}

        # Hidden minigame: optional keyboard capture on /dev/tty (arrow keys steer the
        # boat).  Best-effort — any failure just leaves the ambient animation running.
        self._tty_in = None
        self._termios_old = None

        # Global / cross-phase tracking
        self._global_done: int = 0
        self._global_n: int = global_total if global_total > 0 else n_samples
        self._total_reads: int = 0   # accumulates within current phase
        self._total_taxa: int = 0

        # Work-weighted ETA: per-sample weights (input FASTQ bytes, optional), plus
        # the completed/total/in-progress weight tracked within the current phase.
        self._sample_weights: Dict[str, float] = {}
        self._weight_total: float = 0.0
        self._weight_done: float = 0.0
        self._active_weight: float = 0.0

        # Pre-throughput heuristic ETA (size + thread count only; see
        # _heuristic_eta_hours) shown in place of "warming up..." until the
        # first sample finishes and a real weighted ETA becomes available.
        self._heuristic_hours: Optional[Tuple[float, float]] = None

        # Differential redraw cache
        self._last_lines: List[str] = []
        self._last_w: int = 0

        # Animation state (plasma wave during idle DB-build phases)
        self._anim_frame: int = 0

        # DB build sub-stage label and step counter (shown in footer during DB-build phases).
        # Each substage_cb call = one DB step completed. Default total is 3 steps
        # (extract, lastdb, barcode) but the caller passes the real total via
        # set_db_substage(..., total=N) since it varies with which optional
        # sub-builds are enabled (e.g. +1 when UniqWeight is on) — a hardcoded
        # total previously undercounted, making the bar hit "100%" a full step
        # early and then sit there through the remaining (invisible) work.
        self._db_substage: str  = ""
        self._db_steps_done: int = 0
        self._db_steps_total: int = 3
        # Byte/rate watcher for the active DB-build substage, so the footer shows real
        # movement (GB written + throughput) instead of a bar frozen between the 3 steps.
        self._db_watch: List[str] = []       # files whose combined size tracks this substage
        self._db_rate_t: float = 0.0         # wall-clock at last rate sample
        self._db_rate_bytes: int = 0         # watched bytes at last rate sample
        self._db_rate_bps: float = 0.0       # smoothed bytes/sec
        # Externally-computed substage progress (see set_db_substage_progress) --
        # for substeps with a real completion fraction that ISN'T file-size-based
        # (e.g. "Processed N/M sequences" parsed live from a subprocess's own
        # stdout), as an alternative/addition to the _db_watch byte-rate readout
        # above. None means "no percentage available for this substage" -- shown
        # as elapsed-time-only rather than a fabricated bar (see set_db_substage_
        # progress's own docstring).
        self._db_substage_pct: Optional[float] = None
        self._db_substage_note: str = ""

    # ── Lifecycle ─────────────────────────────────────────────────────────────

    def start(self) -> None:
        if not self._verbose:
            return
        if self._is_tty:
            self._tty_out.write("\033[?25l")        # hide cursor: otherwise it blinks as a
            self._tty_out.flush()                   # white block darting through the footer
            self._setup_scroll_region()
            self._setup_input()                     # enable the hidden minigame keys (best-effort)
            with self._lock:
                self._draw_footer()
            self._thread = threading.Thread(target=self._bg_thread, daemon=True)
            self._thread.start()

    def stop(self) -> None:
        self._stop_event.set()
        if self._thread:
            # 3s was the original timeout; bumped to 5s as cheap insurance (the
            # bg thread polls _stop_event every 0.05-0.2s per _bg_thread, so it
            # should always exit almost immediately -- but if this timeout is
            # ever hit under load/lock contention, a redraw could theoretically
            # still be mid-write when the teardown below runs). Surfacing it
            # rather than silently proceeding, since a hung redraw thread here
            # is exactly the pre-condition for the static-print splicing this
            # method's teardown sequence below is hardened against.
            self._thread.join(timeout=5)
            if self._thread.is_alive():
                print("  [tui] warning: footer redraw thread did not stop within "
                      "5s of the batch finishing -- tearing down anyway, but "
                      "stale footer content may briefly overlap the final summary",
                      file=sys.stderr, flush=True)
        self._restore_input()
        if self._is_tty:
            with self._lock:
                # force_full=True: unconditionally re-clear-and-rewrite every
                # footer row rather than trusting the differential-update cache
                # (see _draw_footer's own comment) -- this is the ONE draw whose
                # output has to be trustworthy regardless of whatever geometry/
                # width assumptions held during the live run, since the very
                # next thing that happens once this method returns is plain,
                # unsynchronized print() calls (print_batch_summary et al.) that
                # never erase-to-EOL and assume a blank terminal below them.
                self._draw_footer(final=True, force_full=True)
                # Re-measure the terminal FRESH rather than trusting
                # self._scroll_bottom, which is only updated once a resize has
                # been confirmed across _RESIZE_CONFIRM_TICKS consecutive ticks
                # (see _draw_footer's debounce) and so can lag the terminal's
                # actual current size by several redraw intervals. Computing the
                # final cursor row from a stale value risks landing somewhere
                # that isn't really the last row, in which case the "\n" below
                # would just move the cursor down normally instead of scrolling
                # the footer's own rows out of the way.
                _w, _rows = self._terminal_size()
                _last_row = max(_rows, self._scroll_bottom + FOOTER_HEIGHT) if self._had_real_size \
                    else (self._scroll_bottom + FOOTER_HEIGHT)
                self._tty_out.write("\033[r")           # reset scroll region to full screen
                # Belt-and-suspenders: explicitly erase every row this footer
                # could ever have occupied, one row at a time, regardless of
                # whether the scroll triggered by the trailing "\n" below lands
                # exactly where expected -- this doesn't depend on correctly
                # modeling scroll-region/resize timing at all, unlike the "\n"
                # scroll trick alone (which is all this teardown used to do).
                for _row in range(self._scroll_bottom + 1, _last_row + 1):
                    self._tty_out.write(f"\033[{_row};1H\033[2K")
                # Park at the final row, erase anything at/after it too (covers
                # a terminal that grew since self._scroll_bottom was last
                # confirmed, so _last_row's own row wasn't included in the
                # per-row loop above), then advance one line and restore the
                # cursor.
                self._tty_out.write(f"\033[{_last_row};1H\033[J\n")
                self._tty_out.write("\033[?25h")        # restore cursor
                self._tty_out.flush()
        elif self._verbose:
            self._print_fallback()
        # Close /dev/tty if we opened it
        if self._owns_tty:
            try:
                self._tty_out.close()
            except OSError:
                pass

    # ── Phase / sample events ─────────────────────────────────────────────────

    def set_phase(self, n: int, total: int, label: str,
                  n_samples: Optional[int] = None) -> None:
        with self._lock:
            self._phase_n = n
            self._phase_total = total
            self._phase_label = label
            self._phase_n_samples = n_samples if n_samples is not None else self._n_samples
            self._phase_done = 0
            self._phase_start = time.time()
            self._phase_times = []
            # Reset per-phase work-weight accounting for the ETA.
            self._weight_done = 0.0
            self._active_weight = 0.0
            if self._phase_n_samples > 0 and self._sample_weights:
                self._weight_total = float(sum(self._sample_weights.values()))
            else:
                self._weight_total = float(self._phase_n_samples)
            self._recent = []
            self._total_reads = 0
            self._total_taxa = 0
            self._last_lines = []   # force full redraw on phase change
            self._db_substage = ""  # clear sub-stage label from previous phase
            self._db_steps_done = 0
            self._db_steps_total = 3
            self._db_watch = []
            self._db_rate_bps = 0.0
            self._db_substage_pct = None
            self._db_substage_note = ""
            self._anim_frame = 0
            self._active_idx = 0
            if self._is_tty:
                self._draw_footer()

    def set_sample_weights(self, weights: Dict[str, float]) -> None:
        """Provide per-sample work weights (e.g. input FASTQ byte sizes) for a
        size-aware ETA that handles uneven sample sizes.  Optional: without it the
        ETA weights every sample equally (1 each).  Must be called before the first
        sample phase so ``set_phase`` can pick up the total."""
        with self._lock:
            self._sample_weights = {k: float(v) for k, v in weights.items() if v and v > 0}
            if self._phase_n_samples > 0 and self._sample_weights:
                self._weight_total = float(sum(self._sample_weights.values()))

    def set_heuristic_eta_inputs(self, total_bytes: float, threads: int) -> None:
        """Precompute the rough pre-throughput ETA range (see _heuristic_eta_hours)
        from total input size and thread count, for display before any sample has
        finished and a real weighted-throughput ETA exists."""
        with self._lock:
            self._heuristic_hours = _heuristic_eta_hours(total_bytes, threads)

    def set_db_substage(self, label: str, watch: Optional[List[str]] = None,
                         total: Optional[int] = None) -> None:
        """Update the DB-build sub-stage label (and optionally the file(s) to watch).

        *watch* is a list of paths whose combined on-disk size tracks this substage's
        progress (e.g. the growing combined.fa during extraction, or the lastdb index
        files) — the footer shows the live GB + throughput so the bar actually moves.

        *total*, if given, sets the real number of substeps this DB build will call
        (varies with which optional sub-builds — e.g. UniqWeight — are enabled).
        Pass it once, on the first call, before _db_steps_done starts climbing.
        """
        with self._lock:
            self._db_substage = label
            self._db_steps_done += 1   # each call = one step completed
            if total is not None:
                self._db_steps_total = total
            self._db_watch = [str(p) for p in (watch or [])]
            self._db_rate_t = time.time()
            self._db_rate_bytes = self._db_watched_bytes()
            self._db_rate_bps = 0.0
            # A new substage starts with no externally-computed percentage yet --
            # the previous substage's own % must not visually carry over onto this
            # one's (different) unit of work.
            self._db_substage_pct = None
            self._db_substage_note = ""
            if self._is_tty:
                self._draw_footer()

    def set_db_substage_label(self, label: str) -> None:
        """Update the CURRENT substage's display label only, without advancing
        the step counter or resetting its watch-list/percentage -- for
        finer-grained text updates within one already-counted top-level step
        (see set_db_substage, which both advances the counter and resets
        watch/percentage; this is for sub-transitions the caller doesn't want
        counted as separate top-level steps, e.g. krakenuniq-build's own
        internal jellyfish/db_sort/set_lcas phases inside the single "run
        krakenuniq-build" step)."""
        with self._lock:
            self._db_substage = label
            if self._is_tty:
                self._draw_footer()

    def set_db_substage_progress(self, pct: Optional[float], note: str = "") -> None:
        """Report a real completion fraction for the CURRENT DB-build substage,
        parsed by the caller from a subprocess's own progress output (e.g.
        krakenuniq-build's "Processed N sequences" or jellyfish's "NN%" meter) --
        for substeps whose progress isn't file-size-based, as an alternative to
        set_db_substage's *watch* mechanism.

        *pct*: 0-100, or None to explicitly clear back to "no percentage
        available" (e.g. a step like db_sort's actual sort pass that genuinely
        has no internal progress signal to parse -- callers should pass None,
        or simply never call this for that substage, rather than fabricating a
        number). *note*: short human-readable detail shown alongside the
        percentage (e.g. "3,263,512 / 3,273,146 sequences").
        """
        with self._lock:
            self._db_substage_pct = None if pct is None else max(0.0, min(100.0, pct))
            self._db_substage_note = note
            if self._is_tty:
                self._draw_footer()

    def _db_watched_bytes(self) -> int:
        """Combined size of the currently-watched DB-build output files (0 if none)."""
        total = 0
        for p in self._db_watch:
            try:
                total += os.path.getsize(p)
            except OSError:
                pass
        return total

    def _sample_db_rate(self) -> None:
        """Refresh the smoothed write-throughput for the active DB substage."""
        if not self._db_watch:
            return
        now = time.time()
        cur = self._db_watched_bytes()
        dt = now - self._db_rate_t
        if dt > 0:
            inst = max(0.0, (cur - self._db_rate_bytes) / dt)
            self._db_rate_bps = inst if self._db_rate_bps == 0 else 0.5 * self._db_rate_bps + 0.5 * inst
        self._db_rate_t = now
        self._db_rate_bytes = cur

    @contextlib.contextmanager
    def atomic_print(self):
        """Hold the SAME lock the background footer-redraw thread acquires
        before every `_draw_footer()` call (see `_bg_thread`'s `with
        self._lock:`) for the duration of a caller-supplied block of related
        print() calls (e.g. a per-sample "Output:/Site:/..." header).

        `_draw_footer()`'s resize-recovery path (a confirmed resize genuinely
        scrolls FOOTER_HEIGHT blank lines to keep old footer/log content
        safely in scrollback -- see its own docstring for why it deliberately
        never erases by row number) writes via self._tty_out, a SEPARATE file
        descriptor from the plain print()/sys.stdout calls scattered through
        batch.py's main loop, with no OS-level ordering guarantee between the
        two. If that scroll-push fires on the background thread in between
        two of a caller's sequential print() calls for one logical block, the
        pushed blank lines land physically between them -- visually
        indistinguishable from "content went missing" even though nothing was
        actually erased: the real information is still printed by the
        following print() calls, just with blank lines spliced in before them
        by the race. Wrapping a print block in this context manager prevents
        that specific interleaving for that block, by holding the exact lock
        _draw_footer() needs before it can run at all.

        Usage:
            with display.atomic_print():
                print(f"  Output: {outdir}")
                print(f"  Site:   {site}")
        """
        with self._lock:
            yield

    def sample_starting(self, idx: int, lib_id: str) -> None:
        with self._lock:
            self._active_lib_id = lib_id
            self._active_stage = "starting"
            self._active_t0 = time.time()
            self._active_idx = idx   # match the "[idx/n]" shown in the scrolling log
            if self._sample_weights:
                # Fall back to the mean known weight for an unlisted sample so it
                # never contributes zero work (which would distort the throughput).
                _mean_w = sum(self._sample_weights.values()) / len(self._sample_weights)
                self._active_weight = self._sample_weights.get(lib_id, _mean_w)
            else:
                self._active_weight = 1.0
            if self._is_tty:
                self._draw_footer()

    def sample_stage(self, lib_id: str, stage_label: str) -> None:
        with self._lock:
            if lib_id == self._active_lib_id:
                self._active_stage = stage_label
                if not self._is_tty and self._verbose:
                    now = time.time()
                    elapsed = _fmt_elapsed(now - self._active_t0) if self._active_t0 else ""
                    print(f"  ▶ {lib_id}  {stage_label}"
                          + (f"  [{elapsed}]" if elapsed else ""), flush=True)

    def sample_done(self, lib_id: str, elapsed: float,
                    reads: int = 0, taxa: int = 0,
                    weight: Optional[float] = None) -> None:
        """Resolve one sample as done, advancing both the count-based bars
        (_phase_done/_global_done against _phase_n_samples/_global_n) and the
        work-weighted ETA accounting (_weight_done against _weight_total).

        *weight*, if given, is credited to _weight_done instead of the
        tracked _active_weight -- this is what a caller resolving a sample
        that was never itself made "active" via sample_starting() must pass
        (e.g. a ``--resume`` run's samples that were already complete before
        this invocation started: batch.py's resume-skip branches never call
        sample_starting() for those, since no work is actually run, so
        _active_weight would otherwise be 0.0 for them). n_samples/global_total
        are fixed at the FULL batch size regardless of --resume (so the footer
        reflects whole-batch progress across runs), so every sample --
        including ones skipped as already-complete -- must still resolve
        through here (or sample_failed()) or the numerator can never catch up
        to that denominator, leaving the footer stuck below 100% for the rest
        of an otherwise-successful run. Passing the resolved sample's known
        weight (e.g. from the same weights dict given to set_sample_weights())
        keeps weight_done in step with weight_total too, so the phase ETA
        doesn't keep reporting time remaining for work that was actually
        already done in a prior invocation.  Omit it for a sample that WAS
        made active via sample_starting() in this run (existing behavior:
        credits _active_weight, unchanged) -- passing it does NOT touch
        _active_weight, which may still legitimately belong to a DIFFERENT,
        genuinely in-progress sample tracked separately.
        """
        with self._lock:
            parts = [_fmt_elapsed(elapsed)]
            if reads:
                parts.append(f"{reads:,} reads")
            if taxa:
                parts.append(f"{taxa:,} taxa")
            self._recent.append((lib_id, "  ".join(parts)))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_times.append(elapsed)
            self._phase_done += 1
            self._global_done += 1
            if weight is not None:
                self._weight_done += weight
            else:
                self._weight_done += self._active_weight
                self._active_weight = 0.0
            self._total_reads += reads
            self._total_taxa += taxa
            self._active_lib_id = None
            self._active_stage = ""
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    def sample_failed(self, lib_id: str, weight: Optional[float] = None) -> None:
        """Resolve one sample as failed, advancing both the count-based bars
        and the work-weighted ETA accounting -- mirrors sample_done()'s own
        *weight* handling exactly (see its docstring for the full rationale).

        *weight*, if given, is credited to _weight_done instead of the
        tracked _active_weight -- required for a caller resolving a sample
        that was never made "active" via sample_starting() in this
        invocation (e.g. a --resume run's Phase-3 loop skipping a sample
        whose screening already failed in Phase 1 of this SAME invocation,
        or whose screening data is otherwise missing/invalid -- neither
        case ever calls sample_starting() for that sample in Phase 3, so
        _active_weight would otherwise be 0.0 for it). Omit it for a sample
        that WAS made active via sample_starting() in this run (existing
        behavior: credits _active_weight, unchanged).
        """
        with self._lock:
            self._recent.append((lib_id, "FAILED"))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_done += 1
            self._global_done += 1   # a failed sample still RESOLVES its unit of
                                      # global work -- omitting this left "Total"/
                                      # "Completed" permanently stuck below 100% for
                                      # the rest of the batch after any failure.
            if weight is not None:
                self._weight_done += weight
            else:
                self._weight_done += self._active_weight
                self._active_weight = 0.0
            self._active_lib_id = None
            self._active_stage = ""
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    # ── Background thread ─────────────────────────────────────────────────────

    # ── Hidden minigame input (arrow keys on /dev/tty) ─────────────────────────

    def _setup_input(self) -> None:
        """Put /dev/tty in cbreak so arrow keys can steer the boat.  Best-effort:
        disabled by FILLET_NO_TUI_GAME, or if there's no interactive tty."""
        if os.environ.get("FILLET_NO_TUI_GAME"):
            return
        try:
            import termios
            import tty as _tty
            fin = open("/dev/tty", "rb", buffering=0)      # controlling terminal for input
            fd = fin.fileno()
            self._termios_old = termios.tcgetattr(fd)
            _tty.setcbreak(fd)                             # chars without Enter; keeps Ctrl-C
            self._tty_in = fin
        except Exception:
            self._tty_in = None                            # no keyboard → ambient only

    def _restore_input(self) -> None:
        if self._tty_in is None:
            return
        try:
            import termios
            if self._termios_old is not None:
                termios.tcsetattr(self._tty_in.fileno(), termios.TCSADRAIN, self._termios_old)
        except Exception:
            pass
        try:
            self._tty_in.close()
        except Exception:
            pass
        self._tty_in = None

    def _poll_input(self, timeout: float) -> None:
        """Wait up to `timeout` for a keypress; parse arrow keys / q into the game.
        Doubles as the loop's sleep so a keypress redraws promptly."""
        if self._tty_in is None:
            self._stop_event.wait(timeout)
            return
        import select
        try:
            r, _, _ = select.select([self._tty_in], [], [], timeout)
        except Exception:
            self._stop_event.wait(timeout)
            return
        if not r:
            return
        try:
            data = self._tty_in.read(32)
        except Exception:
            return
        if not data:
            return
        for key in _decode_keys(data):
            _wave_anim.game_key(key)

    def _bg_thread(self) -> None:
        last_draw = 0.0
        while not self._stop_event.is_set():
            # Poll keys (this is also the loop's sleep); redraw faster while playing.
            playing = bool(_wave_anim.game_on or _wave_anim.crashed_until)
            self._poll_input(0.05 if playing else 0.2)
            now = time.monotonic()
            playing = bool(_wave_anim.game_on or _wave_anim.crashed_until)
            if now - last_draw < (0.1 if playing else _REFRESH_SEC):
                continue
            last_draw = now
            with self._lock:
                self._sample_db_rate()   # keep DB-build throughput fresh
                if self._is_tty:
                    self._draw_footer()
                else:
                    wall = time.time()
                    if wall - self._last_fallback > _FALLBACK_SEC:
                        self._print_fallback()
                        self._last_fallback = wall

    # ── Scroll region management ──────────────────────────────────────────────

    def _terminal_size(self) -> Tuple[int, int]:
        """Return (columns, rows) for the real terminal.

        When we own /dev/tty (stdout was piped to an external tee), query the
        tty fd directly — os.get_terminal_size() with no args queries stdout
        (fd 1), which is a pipe and raises OSError, causing a wrong 24-row
        fallback that places the footer in the middle of the screen.

        Also updates self._had_real_size, set False when either (a) BOTH probes
        below fail and this falls through to the hardcoded (100, 24) last resort,
        or (b) a probe DID succeed but returned a suspiciously tiny row count
        (< _MIN_SANE_ROWS). Case (a) happens for the entire lifetime of a `screen`
        window that no client has ever attached to yet: /dev/tty opens but its
        ioctl query raises EBADF with zero attached clients. Case (b): that SAME
        kind of unattached window can report a real, successfully-read size
        that's just `screen`'s own small pre-attach default (80x24, the classic
        VT100 default) rather than anything a human is actually looking at.
        Trusting either as real geometry anchors
        the scroll region at a tiny position -- and going from a ~16-row region to
        a much taller one in a single resize (once a real client finally attaches)
        was observed to lose entire lines of real log content outright, not just
        misplace them -- apparently a `screen`-internal reflow limitation on a
        large single jump, not anything fixable from this side of the pty.
        _setup_scroll_region()/_draw_footer() check this flag to defer establishing
        (or trusting) geometry from it entirely, so the very first real reading --
        whenever it arrives -- is what gets used, and it only has to grow from a
        reasonably-sized starting point rather than from a tiny placeholder.
        """
        try:
            size = os.get_terminal_size(self._tty_out.fileno())
            self._had_real_size = size[1] >= _MIN_SANE_ROWS
            return size
        except OSError:
            pass
        try:
            size = os.get_terminal_size()
            self._had_real_size = size[1] >= _MIN_SANE_ROWS
            return size
        except OSError:
            self._had_real_size = False
            return (100, 24)

    def _setup_scroll_region(self) -> None:
        w, rows = self._terminal_size()
        if not self._had_real_size:
            # No client has attached to this `screen` window yet -- defer. Leaving
            # self._scroll_bottom at 0 means the next _draw_footer() tick still sees
            # is_first_call True and retries this same establishment, this time with
            # whatever reading is available then -- real, the moment anyone attaches.
            return
        self._scroll_bottom = max(10, rows - FOOTER_HEIGHT)
        self._last_w = w
        # The startup banner just printed using the full, unrestricted terminal
        # height, so its tail is sitting exactly in the rows about to become the
        # footer. Scroll it into scrollback with plain newlines (full-height scroll
        # semantics) *before* clearing the footer area below — otherwise \033[J
        # erases that banner tail in place with no trace, since no region is set
        # up yet to scroll it out of the way first.
        for _ in range(FOOTER_HEIGHT):
            self._tty_out.write("\n")
        # Set scroll region: rows 1 to scroll_bottom
        self._tty_out.write(f"\033[1;{self._scroll_bottom}r")
        # Clear footer area (safe now — banner tail already scrolled clear of it)
        self._tty_out.write(f"\033[{self._scroll_bottom + 1};1H\033[J")
        # Park the cursor at the bottom of the scroll region so the next newline
        # triggers a real DECSTBM scroll rather than overwriting via direct addressing.
        self._tty_out.write(f"\033[{self._scroll_bottom};1H")
        self._tty_out.flush()

    def _assert_protective_region(self, rows: int) -> None:
        """Defend scrollback during a sustained resize oscillation.

        Called from _draw_footer()'s pending window when the physical size has been
        unstable for >= _RESIZE_PROTECT_TICKS consecutive ticks -- a genuine, rapid
        monitor-switch flap that never holds one size long enough for the debounce
        to confirm. Each such resize reset the terminal's DECSTBM scroll region, so
        without a region in force ordinary log output scrolls the full screen and can
        drag footer content into scrollback. Re-assert a region whose bottom margin
        is clamped to the SMALLEST height seen during the current instability run
        (self._min_unstable_rows): that boundary is valid on every size the terminal
        is bouncing between (it is <= the current height by construction), and it
        sits at or above the committed footer's top, so whichever size the terminal
        is momentarily at, the footer zone below the margin is never scrolled.

        Deliberately does NOT touch self._scroll_bottom / self._last_w (the committed
        geometry) or repaint the footer -- it is a passive, idempotent guard that
        only confines log output. It never emits the bare "\\033[r" unrestrict that
        marks the full resize-clear path, so it introduces no scroll-region churn of
        the kind a single flaky read is required to avoid.

        One exception to "never repaints anything": if this call's bottom margin is
        SMALLER than the last protective assert's (self._last_protect_bottom) -- a
        sustained flap that dipped further than it had before -- the band of rows
        between the new, smaller bottom and the old one is blanked. Those rows just
        fell out of the confined region; whatever was last physically written there
        (an earlier log line still mid-scroll-away, or the footer's frozen last-good
        frame) would otherwise sit there stale while a fresh, smaller region scrolls
        NEW content above it -- which reads, top-to-bottom, as later content
        appearing before older content still stuck below. Blanking is
        limited to exactly that newly-excluded band, not the whole footer zone, so a
        flap that keeps re-confirming the SAME protective bottom causes no repeated
        churn here.
        """
        committed_bottom = self._scroll_bottom or (rows - FOOTER_HEIGHT)
        min_rows = self._min_unstable_rows or rows
        protect_bottom = min(committed_bottom, min_rows - FOOTER_HEIGHT)
        # Never exceed the current physical screen, and keep a sane floor.
        protect_bottom = max(10, min(protect_bottom, rows - FOOTER_HEIGHT))
        self._tty_out.write(f"\033[1;{protect_bottom}r")
        old_bound = self._last_protect_bottom or committed_bottom
        if protect_bottom < old_bound:
            for row in range(protect_bottom + 1, old_bound + 1):
                self._tty_out.write(f"\033[{row};1H\033[2K")
        self._last_protect_bottom = protect_bottom
        self._tty_out.write(f"\033[{protect_bottom};1H")
        self._tty_out.flush()

    # ── Footer rendering ──────────────────────────────────────────────────────

    def _draw_footer(self, final: bool = False, force_full: bool = False) -> None:
        if not self._is_tty:
            return
        w, rows = self._terminal_size()
        if not self._had_real_size:
            # No real reading available this tick (see _terminal_size()) -- skip
            # entirely rather than draw/resize against the (100, 24) sentinel.
            # Harmless whether or not geometry was already established: if not,
            # is_first_call stays True for the next tick to retry; if so, the
            # footer just doesn't visually update this tick and resumes normally
            # once real readings return.
            return

        scroll_bottom = max(10, rows - FOOTER_HEIGHT)

        # A physical resize this tick (raw reading differs from the previous tick's
        # raw reading) means the terminal has just reset its DECSTBM scroll region.
        # We track this independently of the debounce so the scroll-region defense
        # below can react to a resize even while the debounce is still masking the
        # geometry change from the footer-paint path.
        raw_changed = self._last_raw_size is not None and (w, rows) != self._last_raw_size
        self._last_raw_size = (w, rows)

        # Debounce: a change from the current geometry must be seen on
        # _RESIZE_CONFIRM_TICKS consecutive ticks, AND have been pending for at
        # least _RESIZE_SETTLE_SEC of real wall-clock time, before it's acted on
        # (see _pending_size's / _pending_size_first_seen's docstrings in
        # __init__ and _RESIZE_SETTLE_SEC's docstring above). Not the
        # first-ever call (self._scroll_bottom == 0) -- that one must always
        # establish geometry immediately.
        is_first_call = self._scroll_bottom == 0
        size_changed = scroll_bottom != self._scroll_bottom or w != self._last_w
        if size_changed and not is_first_call:
            now_mono = time.monotonic()
            # Instability tracking, independent of pending-size IDENTITY: counts
            # consecutive ticks the physical size disagrees with committed geometry
            # even when the disagreeing size DIFFERS every tick (a true oscillation,
            # which _pending_count -- keyed to one exact size -- resets to 1 on each
            # tick and so can never surface). Feeds the scroll-region defense below.
            self._unstable_ticks += 1
            self._min_unstable_rows = (
                rows if self._min_unstable_rows == 0 else min(self._min_unstable_rows, rows)
            )
            if self._pending_size == (w, rows):
                self._pending_count += 1
            else:
                self._pending_size = (w, rows)
                self._pending_count = 1
                self._pending_size_first_seen = now_mono
            _settled = (now_mono - self._pending_size_first_seen) >= _RESIZE_SETTLE_SEC
            if self._pending_count >= _RESIZE_CONFIRM_TICKS and _settled:
                self._pending_size = None
                self._pending_count = 0
                # confirmed -- act on it below
            else:
                w = self._last_w
                scroll_bottom = self._scroll_bottom
        else:
            self._pending_size = None
            self._pending_count = 0
            self._unstable_ticks = 0
            self._min_unstable_rows = 0
            self._last_protect_bottom = 0

        # On first call or terminal resize: re-establish scroll region and force full redraw.
        #
        # Deliberately never ERASE any specific row range here (neither \033[J nor a
        # per-row \033[2K loop over a computed range) -- both require deciding, from
        # `rows`/`scroll_bottom` math alone, which absolute rows are safe to wipe. A
        # confirmed resize is real (the debounce above already ruled out a bad
        # one-off read), but a REAL resize -- most commonly a client actually attaching
        # through `screen` with its own terminal size -- can still have genuine,
        # wanted log content sitting in exactly the rows that math says are
        # "old/new footer territory";
        # erasing by row number can't tell that content apart from stale footer glyphs.
        # Instead, mirror _setup_scroll_region()'s startup technique: drop the region,
        # park at the bottom of the (real, current) full screen, and push FOOTER_HEIGHT
        # plain newlines. That's a genuine scroll, not an erase -- whatever was on
        # screen, footer or real log, moves safely into scrollback, and the freed rows
        # are guaranteed blank without ever having to identify what used to be there.
        # Captured before self._scroll_bottom/_last_w are overwritten below --
        # used to force a full clear-then-redraw of every footer row further
        # down, rather than trusting the differential cache (which _last_lines
        # = [] already biases toward a full rewrite of CONTENT, but not an
        # explicit erase-to-EOL of each row first -- see force_full's own
        # docstring on the per-row loop below for why that extra guarantee
        # matters specifically on a just-confirmed resize, not only at
        # stop()'s teardown).
        just_resized = scroll_bottom != self._scroll_bottom or w != self._last_w

        # Anti-ghosting guard: `size_changed` (above) already tells us the RAW
        # physical terminal this tick disagrees with our last-committed geometry;
        # `just_resized` tells us whether the debounce is confirming/applying that
        # change THIS tick. If the physical size changed but the debounce is still
        # pending (size_changed True, just_resized False -- the debounce fallback a
        # few lines up quietly reset the local w/scroll_bottom back to the stale
        # committed values), painting the footer at those stale absolute rows is
        # unsafe: the physical screen right now is a DIFFERENT size than the one
        # those row numbers were computed for. If it's physically SHORTER, the
        # write lands clamped onto the real last row, corrupting live log content
        # that a subsequent "\n" then scrolls permanently into scrollback -- the
        # "footer glyphs baked into the log" defect that surfaces after switching
        # monitors back-to-back. If it's physically TALLER, the footer paints into
        # rows that sit ABOVE the (still stale, too-low) DECSTBM boundary but BELOW
        # what the terminal/multiplexer will treat as log-writable territory once a
        # resize eventually confirms (to this or a later size) or the screen
        # re-shrinks: this bakes the same stray footer rows into scrollback
        # several ticks later, even though the paint itself was in-bounds at the
        # moment it happened. Skipping the paint entirely for the whole pending window (a
        # briefly-frozen footer frame) is harmless; either failure mode above is
        # not. Once the debounce confirms (just_resized True) or the physical size
        # reverts to the last-committed one (size_changed False), painting resumes.
        #
        # Skipping the PAINT, however, is not on its own enough to keep scrollback
        # clean during a sustained oscillation. The resize that got us here already
        # reset the terminal's DECSTBM scroll region (see _RESIZE_PROTECT_TICKS), and
        # the debounced confirm path -- the only place that re-establishes it -- may
        # never run for the entire flap. With no region in force, ordinary log
        # output scrolls the FULL physical screen and can drag footer content that
        # is still resident on screen (from a paint at an earlier, valid geometry)
        # up into scrollback -- the exact residual "ghost footer" leak that survives
        # the paint-skip guard alone. So once instability is
        # SUSTAINED (>= _RESIZE_PROTECT_TICKS consecutive deviating ticks -- enough
        # to rule out a single flaky ioctl read, which reverts after one tick and is
        # still ignored here), re-assert a defensive scroll region clamped to fit
        # every size the terminal is bouncing between, keeping log output confined.
        # This never moves the committed geometry (self._scroll_bottom) or repaints
        # the footer; it only defends scrollback until a size finally settles and
        # the normal confirm path takes over.
        if size_changed and not is_first_call and not just_resized:
            if self._unstable_ticks >= _RESIZE_PROTECT_TICKS:
                self._assert_protective_region(rows)
            return

        # A revert-to-committed resize (physical size bounced back to exactly the
        # committed geometry, so size_changed is False and we're not on the
        # just_resized re-establish path) still reset the terminal's scroll region on
        # the way back. The ordinary differential redraw below never re-establishes
        # it, so without this the region would stay dropped and the next log line
        # would scroll the full screen. Re-assert the committed region (a no-op write
        # when it's genuinely already in place, e.g. after a one-off bad READ where
        # the terminal never physically resized at all).
        if raw_changed and not just_resized and not is_first_call:
            self._tty_out.write(f"\033[1;{scroll_bottom}r")
            self._tty_out.write(f"\033[{scroll_bottom};1H")

        if just_resized:
            old_bottom = self._scroll_bottom
            old_w = self._last_w
            self._scroll_bottom = scroll_bottom
            self._last_w = w
            self._last_lines = []
            # A confirmed resize fully re-establishes geometry from scratch below
            # (drop region, scroll everything into history, blank the new footer
            # rows) -- any protective-region bookkeeping from the oscillation that
            # led up to this confirm no longer applies to the new committed state.
            self._last_protect_bottom = 0
            self._tty_out.write("\033[r")
            # Column-width counterpart to the row-clearing below: \033[2K only
            # erases "the entire line" as WIDE as the terminal itself currently
            # believes a line to be. The wave panel's row-construction (_wave_grid)
            # advances its own column bookkeeping by each glyph's *assumed* width
            # (2 for the astral-plane fish/bird/boat emoji -- see `obj_w`/`c.cols`
            # above) so the row it hands back is exactly _WAVE_W columns by
            # Fillet's own accounting. But _WAVE_DISABLED's docstring already
            # documents that GNU screen, across many still-common versions, can
            # render these SAME glyphs as 1 column wide instead of 2 -- so a row
            # built to Fillet's width assumption can render narrower than that on
            # an affected terminal/multiplexer, AND can desync that terminal's own
            # notion of "how wide is this line" (used to interpret \033[2K) after
            # enough ticks of drift. `pyte` does not reproduce this directly --
            # pyte's Screen.draw() is itself wcwidth-aware and advances the cursor
            # by 2 columns for these glyphs exactly as Fillet assumes, so a
            # single-buffer, standards-compliant emulator can't stand in for the
            # specific incomplete-UTF-8-handling bug `_WAVE_DISABLED` documents for
            # GNU screen; that bug is a property of the external multiplexer, not
            # something reproducible in a standards-compliant terminal emulator.
            # Either failure means \033[2K can fall short of the terminal's real
            # right edge, leaving an OLDER (wider) frame's glyphs sitting past
            # wherever that erase actually reached -- stale bird/fish/wave
            # decoration surviving past the new, narrower width after a shrink.
            # A literal run of space CHARACTERS, sized to the wider of the old/new
            # committed width and written with autowrap disabled (so an over-wide
            # run can't spill onto the next row if the terminal is already the
            # narrower size), physically overwrites that territory regardless of
            # how the terminal's own erase semantics or column bookkeeping
            # interpreted the resize -- the same "don't trust modeling what
            # `screen` did internally" guarantee the row-clearing below already
            # relies on, extended from rows to columns. Emitted as writes separate
            # from each bare "\033[2K" (rather than appended to the same string) so
            # the clear step's own signature -- asserted on by the resize-debounce
            # tests -- is unchanged.
            hard_blank_w = max(old_w, w)
            hard_blank = " " * hard_blank_w
            if hard_blank_w > 0:
                self._tty_out.write("\033[?7l")
            # The scroll below preserves EVERYTHING currently on screen into real
            # scrollback -- including the OLD footer's own last-rendered frame
            # (progress bars, wave glyphs, RAM/CPU line), which would then look like
            # garbled log output stuck mid-run every time a resize is confirmed.
            # Erasing those specific rows first is always safe (unlike any other row):
            # only footer-drawing code ever writes below old_bottom, since the DECSTBM
            # region caps ordinary log output at old_bottom -- so there is never real
            # content to lose here. Skip entirely on the very first-ever establishment
            # (old_bottom == 0), when no footer has been drawn yet.
            if old_bottom > 0:
                for row in range(old_bottom + 1, old_bottom + FOOTER_HEIGHT + 1):
                    self._tty_out.write(f"\033[{row};1H\033[2K")
                    if hard_blank_w > 0:
                        self._tty_out.write(hard_blank)
            self._tty_out.write(f"\033[{rows};1H")
            for _ in range(FOOTER_HEIGHT):
                self._tty_out.write("\n")
            # Belt-and-suspenders: `screen` itself can reflow/rewrap already-
            # committed rows during certain resizes, which happens before this tick
            # ever runs -- no ordering of clear-then-scroll on our side can fully
            # anticipate where content already landed as a result. Blanking the NEW
            # footer's rows -- using the just-confirmed FINAL geometry, right before
            # anything is drawn into them -- is the one guarantee that doesn't depend
            # on modeling what `screen` did internally.
            for row in range(scroll_bottom + 1, rows + 1):
                self._tty_out.write(f"\033[{row};1H\033[2K")
                if hard_blank_w > 0:
                    self._tty_out.write(hard_blank)
            if hard_blank_w > 0:
                self._tty_out.write("\033[?7h")
            self._tty_out.write(f"\033[1;{scroll_bottom}r")
            self._tty_out.write(f"\033[{scroll_bottom};1H")
            # Flush + THEN print the diagnostic note -- not the other way around.
            # self._tty_out and sys.stdout/print are two independent file
            # descriptors onto the same physical terminal (self._tty_out is a
            # dedicated `open("/dev/tty", ...)`, opened regardless of whether
            # --log-file is active -- see __init__), so the OS gives no
            # ordering guarantee between writes issued on one channel vs. the
            # other. Printing this note before, or interleaved with, this entire
            # burst of raw ANSI geometry writes on the OTHER channel risks the
            # two visually splicing together on screen: a malformed size string
            # with a stray row/column fragment from the footer's own concurrent
            # redraw spliced into it. Flushing self._tty_out here
            # ensures every geometry byte above has actually left the process
            # before the note is written at all, and firing the note only
            # once the NEW region is fully settled (rather than mid-transition)
            # means it's no longer sitting in territory this same block is
            # about to scroll/clear. This narrows, but per the two-fd
            # structure above can't fully eliminate, the splice risk -- so the
            # note still goes through the same stdout/log-file path as
            # ordinary log lines (not the direct tty write above) for an
            # actual record of when/how often a resize fires, deliberately
            # kept even though print()-based verbose progress noise
            # elsewhere (e.g. cli.py's _progress_groups) is suppressed
            # outright while a live TUI is active -- this one is rare
            # (fires only on a confirmed resize) and diagnostically useful.
            self._tty_out.flush()
            print(f"  [tui] terminal resized: {old_w}x{old_bottom + FOOTER_HEIGHT} -> {w}x{rows}", flush=True)
            if old_bottom == 0:
                # First-ever establishment is exactly the "attaching to an
                # already-running detached `screen` session" moment -- whatever
                # scrollback survives the resize above depends on the terminal/
                # multiplexer's own reflow, not anything guaranteed from this side.
                # A short, current-state recap here means whoever just attached
                # always sees something concrete about where the run actually is,
                # independent of scrollback behaviour.
                recap_bits = []
                if self._phase_n:
                    recap_bits.append(f"Phase {self._phase_n}/{self._phase_total}: {self._phase_label}")
                if self._active_lib_id:
                    stage_part = f" ({self._active_stage})" if self._active_stage else ""
                    recap_bits.append(f"active: {self._active_lib_id}{stage_part}")
                if self._total_reads:
                    recap_bits.append(f"{self._total_reads:,} reads")
                if self._total_taxa:
                    recap_bits.append(f"{self._total_taxa:,} taxa")
                recap = "  |  ".join(recap_bits) if recap_bits else "starting up"
                print(f"  [tui] attached -- current status: {recap}", flush=True)

        lines = self._build_footer_lines(w, final=final)

        # Differential update — only write lines that changed.
        # Lines with ANSI escape codes (e.g. plasma animation) use \033[2K to clear
        # before writing, since their raw string length includes escape sequences and
        # can't be padded to terminal width with ljust().  Plain lines use padded
        # overwrite to avoid the erase flash.
        #
        # force_full=True (used by stop()'s final teardown draw, and forced on
        # here for a just-confirmed resize) bypasses the differential cache
        # entirely AND explicitly erases-to-end-of-line before writing every
        # row, even plain ones whose ljust(w) padding would normally be trusted
        # to cover stale content on its own -- that trust only holds if `w`
        # here is identical to whatever width was in effect when the OLD
        # content on that row was written. A just-confirmed resize is exactly
        # the case where that can't be assumed: the terminal/multiplexer may
        # still be finishing its own internal reflow (see _RESIZE_SETTLE_SEC's
        # docstring), so "make the footer fully disappear, then redraw fresh"
        # -- an explicit erase on every row, not an incremental patch relying
        # on content happening to differ -- is the requested, defensible
        # behavior rather than trusting the scroll+clear above alone.
        force_full = force_full or just_resized
        for i, line in enumerate(lines):
            has_ansi = "\033[" in line
            changed = force_full or (i >= len(self._last_lines) or self._last_lines[i] != line)
            if changed or has_ansi:
                row = scroll_bottom + 1 + i
                if force_full and not has_ansi:
                    self._tty_out.write(f"\033[{row};1H\033[2K")
                if has_ansi:
                    self._tty_out.write(f"\033[{row};1H\033[2K{line}\033[0m")
                else:
                    padded = line[:w].ljust(w)
                    self._tty_out.write(f"\033[{row};1H{padded}")

        self._last_lines = list(lines)
        self._tty_out.write(f"\033[{scroll_bottom};1H")
        self._tty_out.flush()

    def _build_footer_lines(self, w: int, final: bool = False) -> List[str]:
        sep = "─" * w
        now = time.time()
        BAR_W = 22   # both bars same width → columns align

        # Row 1 — top separator
        lines: List[str] = [sep]

        # Pre-compute the 5-row wave panel appended to the right of rows 2-6.  Row 0
        # of the panel is the sky lane (where birds fly), sitting beside the stage
        # label; rows 1-4 sit beside the bars/resources/checklist.  Wave width
        # (_WAVE_W) is fixed so the left-side text has a known column budget.
        ph_elapsed = now - self._phase_start
        wave_panel: List[str] = (
            _wave_grid(_WAVE_W, ph_elapsed, phase=self._phase_n)
            if (w > _WAVE_W + 20 and not _WAVE_DISABLED) else []
        )

        def _with_wave(left: str, wave_idx: int, color: Optional[int] = None) -> str:
            """Return left text padded to (w - _WAVE_W) then wave row appended.

            *color*, if given, wraps the fixed-width LEFT text (never the wave
            panel graphic, which is already coloured on its own) in that
            ANSI-256 foreground colour -- applied AFTER truncation/padding so
            the invisible escape bytes never skew the fixed-width column math
            that keeps this row aligned with the wave panel appended after it.
            """
            if not wave_panel or wave_idx >= len(wave_panel):
                return f"\033[38;5;{color}m{left}\033[0m" if color is not None else left
            left_w = w - _WAVE_W
            padded = left[:left_w].ljust(left_w)
            if color is not None:
                padded = f"\033[38;5;{color}m{padded}\033[0m"
            return padded + wave_panel[wave_idx]

        # Row 2 — stage label + active sample; sky lane (wave row 0) on the right.
        if self._phase_n:
            stage_label = f"  Phase {self._phase_n}/{self._phase_total}  {self._phase_label}"
        else:
            stage_label = "  Initializing ..."
        if self._active_lib_id and not final:
            active_elapsed = _fmt_elapsed(now - self._active_t0)
            stage_str = f"  {self._active_stage}" if self._active_stage else ""
            active_part = f"   ▶ {self._active_lib_id}{stage_str}  [{active_elapsed}]"
            stage_label = stage_label + active_part
        lines.append(_with_wave(stage_label, 0))

        # Row 3 — current stage progress bar (or running timer during DB build).
        # Show the 1-indexed position of the sample being worked on (matching the
        # scrolling log's "[idx/n]"), not the completed count — otherwise the footer
        # reads one behind the log (e.g. "3/6" while the log says "[4/6] screening").
        # cur_item_elapsed is needed by both the phase ETA (row 3) and the overall
        # remaining estimate (row 4), so compute it once up front.
        cur_item_elapsed = (now - self._active_t0) if (self._active_lib_id and self._active_t0) else 0.0

        if self._phase_n_samples > 0:
            cur = self._active_idx if (self._active_lib_id and self._active_idx) else self._phase_done
            cur = min(max(cur, 0), self._phase_n_samples)
            ph_bar = _mini_bar(cur, self._phase_n_samples, width=BAR_W)
            reads_str = f"  {self._total_reads:,} reads" if self._total_reads else ""
            taxa_str = f"  {self._total_taxa:,} taxa" if self._total_taxa else ""
            # This ETA is scoped to the CURRENT PHASE only (e.g. "screening" for all
            # samples) — it belongs on the Stage row, not the cross-phase Total row
            # below, since it says nothing about the phases (DB build, align+classify)
            # that haven't started yet and are usually far slower.
            ph_eta = _eta_str(ph_elapsed, self._weight_done, self._weight_total, cur_item_elapsed,
                               heuristic_hours=None)
            ph_eta_str = f"  {ph_eta}" if ph_eta else ""
            stage_line = (
                f"  {'Stage':<7}[{ph_bar}]  {cur}/{self._phase_n_samples}"
                f"{reads_str}{taxa_str}{ph_eta_str}"
            )
            lines.append(_with_wave(stage_line, 1))
        else:
            substage_str = f"  {self._db_substage}" if self._db_substage else ""
            timer_line = (
                f"  {'Stage':<7}  running  [{_fmt_elapsed(ph_elapsed)}]{substage_str}"
            )
            lines.append(_with_wave(timer_line, 1))

        # Row 4 — DB-build step progress (during DB build) or global sample bar
        g_elapsed = now - self._global_start
        if self._phase_n_samples == 0:
            # Step position out of the REAL total for this build (varies with which
            # optional sub-builds — e.g. UniqWeight — are enabled; see
            # set_db_substage's total= param), plus a LIVE byte/throughput readout
            # of the active substage so the row actually moves (extraction / lastdb
            # / UniqWeight-index are long and the step bar alone would sit frozen
            # for tens of minutes each).
            db_total = max(1, self._db_steps_total)
            db_steps = min(self._db_steps_done, db_total)
            db_bar   = _mini_bar(db_steps, db_total, width=BAR_W)
            prog = ""
            if self._db_watch:
                gb = self._db_watched_bytes() / (1024 ** 3)
                rate = self._db_rate_bps / 1e6
                prog = f"  ·  {gb:.1f} GB" + (f" @ {rate:.0f} MB/s" if rate >= 1.0 else "")
            if self._db_substage_pct is not None:
                note = f"  ({self._db_substage_note})" if self._db_substage_note else ""
                prog += f"  ·  {self._db_substage_pct:.0f}%{note}"
            g_line = (
                f"  {'DB Build':<7}[{db_bar}]  step {db_steps}/{db_total}{prog}"
                f"  ·  {_fmt_elapsed(g_elapsed)}"
            )
        else:
            g_bar = _mini_bar(self._global_done, self._global_n, width=BAR_W)
            # Whole-batch remaining estimate (heuristic hours-so-far vs. total input
            # size/threads), NOT the current-phase ETA above — the "Total" row tracks
            # cross-phase progress (screen+build+align+classify), and a phase-scoped
            # throughput figure has no bearing on phases that haven't started yet.
            g_eta = _overall_remaining_str(self._heuristic_hours, g_elapsed,
                                            self._global_done, self._global_n)
            g_line = (
                f"  {'Total':<7}[{g_bar}]  {self._global_done}/{self._global_n}"
                f"  elapsed: {_fmt_elapsed(g_elapsed)}"
            )
            if g_eta:
                g_line += f"  {g_eta}"
        lines.append(_with_wave(g_line, 2))

        # Row 5 — system resources, or the minigame HUD while playing (text-only so it
        # never throws off the wave-panel column alignment on this row). Coloured
        # (light blue while playing, flashing red/yellow during the death banner)
        # so it's obvious this row switched into game mode at all, and the death
        # message actually draws the eye instead of sitting as plain text.
        hud = _wave_anim.game_hud()
        hud_color: Optional[int] = None
        if hud:
            res_line = hud
            hud_color = _wave_anim.game_hud_color()
        else:
            ram = _ram_str()
            cpu = _cpu_str(self._proc_cache)
            res_parts: List[str] = []
            if ram:
                res_parts.append(ram)
            if cpu:
                res_parts.append(cpu)
            # Fun stat: how many fish the boat has hauled in over the run.
            if _wave_anim.boat_catch:
                res_parts.append(f"fish caught: {_wave_anim.boat_catch}")
            res_line = "  " + "  ·  ".join(res_parts) if res_parts else ""
        lines.append(_with_wave(res_line, 3, color=hud_color))

        # Row 6 — completion count on left; deep-water wave[4] on right.  Pack only
        # as many *complete* checkmark entries as fit before the wave panel begins,
        # so the animation never cuts an entry mid-text.
        count_str = f"  Completed: {self._global_done}/{self._global_n}"
        avail = ((w - _WAVE_W) if wave_panel else w) - 2   # gap so text never touches the wave
        count_line = _completed_line(count_str, self._recent, avail)
        lines.append(_with_wave(count_line, 4))

        # Row 7 — bottom separator
        lines.append(sep)

        # Row 8 — blank padding
        lines.append("")

        return lines

    def _print_fallback(self) -> None:
        now = time.time()
        elapsed = now - self._global_start
        ph_elapsed = now - self._phase_start
        cur_item_elapsed = (now - self._active_t0) if (self._active_lib_id and self._active_t0) else 0.0
        eta = _eta_str(ph_elapsed, self._weight_done, self._weight_total, cur_item_elapsed,
                        heuristic_hours=None)
        overall = _overall_remaining_str(self._heuristic_hours, elapsed,
                                          self._global_done, self._global_n)
        cur = self._active_idx if (self._active_lib_id and self._active_idx) else self._phase_done
        cur = min(max(cur, 0), self._phase_n_samples)
        bar = _mini_bar(cur, self._phase_n_samples, width=18)
        ram = _ram_str()
        active_part = ""
        if self._active_lib_id:
            sample_elapsed = _fmt_elapsed(now - self._active_t0) if self._active_t0 else ""
            stage = f"  {self._active_stage}" if self._active_stage else ""
            active_part = f"  ·  ▶ {self._active_lib_id}{stage}"
            if sample_elapsed:
                active_part += f"  [{sample_elapsed}]"
        parts = [
            f"  [{cur}/{self._phase_n_samples}  {self._phase_label}]"
            f"  [{bar}]  elapsed: {_fmt_elapsed(elapsed)}"
            + active_part
        ]
        if eta:
            parts.append(eta)
        if overall:
            parts.append(overall)
        if ram:
            parts.append(ram)
        print("  ".join(parts), flush=True)
