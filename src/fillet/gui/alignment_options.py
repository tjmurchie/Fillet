"""View options of the large alignment window (W61): the Geneious-style display choices, with QSettings persistence.

Kept free of widgets so the canvas, the window and the tests share one definition.  All keys live under the
``alignment/`` prefix of the application's ``QSettings("TackleBox", "Fillet")``.
"""
from __future__ import annotations

from dataclasses import dataclass, fields
from typing import Any, Dict

from .alignment_palette import BASE_SCHEME_NAMES, DEFAULT_BASE_SCHEME

DISPLAY_MODES = ("Dots for matches", "Letters", "Differences only")
MISMATCH_STYLES = ("Highlight cell", "Letter only", "Outline box")
COLOR_MODES = ("Strand", "Identity", "Posterior", "Damage")
READ_ORDERS = ("Start", "Identity", "Posterior", "Strand", "Damage")
ROW_HEIGHTS = ("Compact", "Normal", "Expanded")
RULER_UNITS = ("bp", "kb")
CONSENSUS_STYLES = ("Consensus letters", "Sequence logo")
FONT_SIZES = (0, 8, 9, 10, 11, 12, 14)          # 0 = automatic (fits the column width)

#: row heights in px at (reads LOD, letters LOD)
ROW_PX = {"Compact": (8, 14), "Normal": (12, 18), "Expanded": (17, 24)}

SETTINGS_PREFIX = "alignment/"


@dataclass
class ViewOptions:
    display_mode: str = DISPLAY_MODES[0]
    base_scheme: str = DEFAULT_BASE_SCHEME
    mismatch_style: str = MISMATCH_STYLES[0]
    identity_shade: bool = False
    color_mode: str = COLOR_MODES[0]
    damage_colour: bool = True
    read_order: str = READ_ORDERS[0]
    row_height: str = ROW_HEIGHTS[1]
    font_size: int = 0
    ruler_units: str = RULER_UNITS[0]
    show_overview: bool = True
    show_coverage: bool = True
    show_reference: bool = True
    show_consensus: bool = False
    consensus_style: str = CONSENSUS_STYLES[0]
    show_genes: bool = True
    hover_highlight: bool = True
    crosshair: bool = False

    # ------------------------------------------------------------ validation
    _CHOICES = {"display_mode": DISPLAY_MODES, "base_scheme": BASE_SCHEME_NAMES, "mismatch_style": MISMATCH_STYLES,
                "color_mode": COLOR_MODES, "read_order": READ_ORDERS, "row_height": ROW_HEIGHTS,
                "ruler_units": RULER_UNITS, "consensus_style": CONSENSUS_STYLES}

    def sanitise(self) -> "ViewOptions":
        for k, allowed in self._CHOICES.items():
            if getattr(self, k) not in allowed:
                setattr(self, k, allowed[0])
        if self.font_size not in FONT_SIZES:
            self.font_size = 0
        return self

    # ----------------------------------------------------------- persistence
    def to_dict(self) -> Dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self) if not f.name.startswith("_")}

    def save(self, settings) -> None:
        for k, v in self.to_dict().items():
            settings.setValue(SETTINGS_PREFIX + k, v)

    @classmethod
    def load(cls, settings) -> "ViewOptions":
        o = cls()
        for f in fields(cls):
            if f.name.startswith("_"):
                continue
            raw = settings.value(SETTINGS_PREFIX + f.name, None)
            if raw is None:
                continue
            cur = getattr(o, f.name)
            try:
                if isinstance(cur, bool):
                    val = raw if isinstance(raw, bool) else str(raw).lower() in ("true", "1", "yes")
                elif isinstance(cur, int):
                    val = int(raw)
                else:
                    val = str(raw)
            except (TypeError, ValueError):
                continue
            setattr(o, f.name, val)
        return o.sanitise()
