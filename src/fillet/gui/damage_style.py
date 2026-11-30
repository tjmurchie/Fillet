"""W60: look of the on-screen damage plot (colours, line widths, fill, background/grid, fonts, legend, interior line,
per-node palette) with presets that mirror the PDF damage plots (``fillet.damage_plots``: C->T red ``#C0392B``, G->A blue
``#2980B9``, fragment length green ``#5DC288``, white page, light solid grid).  The style is remembered in QSettings
(key ``damage/style``, JSON) and is applied to PNG/SVG export (a style other than "GUI dark" ignores the app theme).
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from typing import Dict, List, Optional

SETTINGS_KEY = "damage/style"

LEGEND_POSITIONS = ("top-right", "top-left", "bottom-right", "below", "hidden")

PALETTES: Dict[str, List[str]] = {
    "Fillet default": ["#4fc3f7", "#f06292", "#aed581", "#ffb74d", "#ba68c8", "#4db6ac", "#e57373", "#90a4ae"],
    "Okabe-Ito": ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"],
    "PDF (tab10)": ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f"],
}


@dataclass
class DamageStyle:
    preset: str = "GUI dark"
    use_app_theme: bool = True          # True: background / axis / grid follow the active app theme
    ct_color: str = "#C0392B"
    ga_color: str = "#2980B9"
    fld_color: str = "#5DC288"
    bg: str = "#ffffff"
    axis: str = "#333333"
    grid: str = "#e0e0e0"
    grid_on: bool = True
    grid_dashed: bool = True
    fill_on: bool = True
    fill_alpha: float = 0.18
    line_width: float = 1.5
    show_points: bool = True
    show_interior: bool = False         # dashed line at each curve's interior (positions 11-25) mean: the undamaged level
    font_scale: float = 1.3
    legend_pos: str = "top-right"
    palette_name: str = "Fillet default"
    palette: List[str] = field(default_factory=lambda: list(PALETTES["Fillet default"]))
    palette_override: bool = False      # True: per-node colours come from ``palette`` instead of the node chips

    def node_color(self, index: int, fallback: str) -> str:
        if self.palette_override and self.palette:
            return self.palette[index % len(self.palette)]
        return fallback

    def to_json(self) -> str:
        return json.dumps(asdict(self))

    @classmethod
    def from_json(cls, text: str) -> "DamageStyle":
        try:
            d = json.loads(text)
        except Exception:
            return cls()
        if not isinstance(d, dict):
            return cls()
        names = {f.name for f in fields(cls)}
        s = cls(**{k: v for k, v in d.items() if k in names})
        if s.legend_pos not in LEGEND_POSITIONS:
            s.legend_pos = "top-right"
        s.fill_alpha = min(1.0, max(0.0, float(s.fill_alpha)))
        s.line_width = min(8.0, max(0.3, float(s.line_width)))
        s.font_scale = min(3.0, max(0.5, float(s.font_scale)))
        return s


def preset_names() -> List[str]:
    return ["GUI dark", "PDF style", "Publication white"]


def make_preset(name: str) -> DamageStyle:
    if name == "PDF style":
        return DamageStyle(preset=name, use_app_theme=False, bg="#ffffff", axis="#333333", grid="#e0e0e0",
                           grid_on=True, grid_dashed=False, fill_on=True, fill_alpha=0.35, line_width=1.0,
                           show_points=True, show_interior=False, font_scale=1.0, legend_pos="top-right",
                           palette_name="PDF (tab10)", palette=list(PALETTES["PDF (tab10)"]), palette_override=True)
    if name == "Publication white":
        return DamageStyle(preset=name, use_app_theme=False, ct_color="#B2182B", ga_color="#2166AC", fld_color="#4D9221",
                           bg="#ffffff", axis="#000000", grid="#d0d0d0", grid_on=False, grid_dashed=False,
                           fill_on=True, fill_alpha=0.15, line_width=1.8, show_points=False, show_interior=True,
                           font_scale=1.4, legend_pos="top-right", palette_name="Okabe-Ito",
                           palette=list(PALETTES["Okabe-Ito"]), palette_override=True)
    return DamageStyle()      # "GUI dark" (follows the app theme)


def load_style(settings) -> DamageStyle:
    try:
        raw = settings.value(SETTINGS_KEY, "")
    except Exception:
        raw = ""
    return DamageStyle.from_json(str(raw)) if raw else DamageStyle()


def save_style(settings, style: DamageStyle) -> None:
    try:
        settings.setValue(SETTINGS_KEY, style.to_json())
    except Exception:
        pass
