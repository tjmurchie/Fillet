"""Mini-game visual-code invariant: fish are blue, sharks are white/grey,
horrors (the deep-water lurkers) are peachy-orange -- a clear 3-colour
code so a player can read danger at a glance (Tyler, 2026-07-15)."""

from fillet.batch_display import _CREATURE_TYPES, _MONSTER_TYPES, _PREDATORS


def _color(char, types):
    return next(t[5] for t in types if t[0] == char)


class TestMinigameVisualColorCode:
    def test_all_fish_share_the_same_blue(self):
        common_fish_color = _color("🐟", _CREATURE_TYPES)
        tropical_fish_color = _color("🐠", _CREATURE_TYPES)
        assert tropical_fish_color == common_fish_color

    def test_shark_color_distinct_from_fish(self):
        shark_color = _color("🦈", _CREATURE_TYPES)
        fish_color = _color("🐟", _CREATURE_TYPES)
        assert shark_color != fish_color
        assert "🦈" in _PREDATORS

    def test_horror_colors_distinct_from_fish_and_shark(self):
        fish_color = _color("🐟", _CREATURE_TYPES)
        shark_color = _color("🦈", _CREATURE_TYPES)
        horror_colors = {t[2] for t in _MONSTER_TYPES}  # (emoji, cols, ansi_color)
        assert fish_color not in horror_colors
        assert shark_color not in horror_colors
