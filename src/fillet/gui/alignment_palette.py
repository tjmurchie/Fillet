"""Colour palette accessor for the large alignment window (single place to rewire theme sync).

``current_palette()`` reads the live app theme through :func:`_theme_roles` (the main-window
``C_*`` QColor singletons, the same mechanism :mod:`fillet.gui.theme_sync` uses) and derives the
data colours (strand, mismatch classes, bases) so they stay legible on both dark and light pages.
``current_palette("light" | "dark")`` returns the export palette from :mod:`fillet.export_theme`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional

from qtpy.QtGui import QColor


@dataclass
class AlnPalette:
    name: str
    light: bool
    bg: QColor
    panel: QColor
    border: QColor
    text: QColor
    dim: QColor
    plus: QColor
    minus: QColor
    unresolved: QColor
    aligned: QColor
    ct: QColor
    ga: QColor
    mismatch: QColor
    insertion: QColor
    deletion: QColor
    clip: QColor
    highlight: QColor
    depth: QColor
    gene: QColor
    bases: Dict[str, QColor] = field(default_factory=dict)


def _theme_roles() -> Dict[str, str]:
    """Role -> hex of the ACTIVE app theme.  Rewire here if the theme registry changes."""
    try:
        from . import main_window as mw
        return {"bg": mw.C_BG.name(), "panel": mw.C_PANEL.name(), "border": mw.C_BORDER.name(),
                "text": mw.C_TEXT.name(), "dim": mw.C_DIM.name()}
    except Exception:
        from ..export_theme import DARK
        return {"bg": DARK["C_BG"], "panel": DARK["C_PANEL"], "border": DARK["C_BORDER"],
                "text": DARK["C_TEXT"], "dim": DARK["C_DIM"]}


def _is_light(hex_bg: str) -> bool:
    c = QColor(hex_bg)
    return (0.299 * c.red() + 0.587 * c.green() + 0.114 * c.blue()) > 140


def _roles_for(theme: Optional[str]) -> Dict[str, str]:
    if theme is None:
        return _theme_roles()
    from ..export_theme import THEMES, normalise_theme
    t = THEMES[normalise_theme(theme)]
    return {"bg": t["C_BG"], "panel": t["C_PANEL"], "border": t["C_BORDER"], "text": t["C_TEXT"], "dim": t["C_DIM"]}


def current_palette(theme: Optional[str] = None) -> AlnPalette:
    roles = _roles_for(theme)
    light = _is_light(roles["bg"])
    if light:
        d = dict(plus="#e8710a", minus="#f2a65a", aligned="#e8710a", unresolved="#8a8f98", ct="#d1242f", ga="#8250df",
                 mismatch="#24292f", insertion="#1a7f37", deletion="#24292f", clip="#c8ccd2",
                 highlight="#0969da", depth="#57606a", gene="#6e7781",
                 A="#1a7f37", C="#0969da", G="#bf8700", T="#cf222e")
    else:
        d = dict(plus="#ff9f1c", minus="#ffc46b", aligned="#ff9f1c", unresolved="#8b949e", ct="#ff6b6b", ga="#b58cf2",
                 mismatch="#e6edf3", insertion="#3fb950", deletion="#e6edf3", clip="#4a5463",
                 highlight="#58a6ff", depth="#8b98a8", gene="#7d8590",
                 A="#3fb950", C="#58a6ff", G="#e3b341", T="#ff7b72")
    q = QColor
    return AlnPalette(
        name=("export-" + theme) if theme else "app", light=light,
        bg=q(roles["bg"]), panel=q(roles["panel"]), border=q(roles["border"]), text=q(roles["text"]),
        dim=q(roles["dim"]), plus=q(d["plus"]), minus=q(d["minus"]), unresolved=q(d["unresolved"]), aligned=q(d["aligned"]),
        ct=q(d["ct"]), ga=q(d["ga"]), mismatch=q(d["mismatch"]), insertion=q(d["insertion"]),
        deletion=q(d["deletion"]), clip=q(d["clip"]), highlight=q(d["highlight"]), depth=q(d["depth"]),
        gene=q(d["gene"]), bases={b: q(d[b]) for b in "ACGT"},
    )


# --------------------------------------------------------------------------- W61: base colour schemes
# name -> (light-page colours, dark-page colours) for A, C, G, T, N.  'Monochrome' uses the page text colour.
BASE_SCHEMES: Dict[str, Dict[str, Dict[str, str]]] = {
    "Standard (A green, C blue, G yellow, T red)": {
        "light": dict(A="#1a7f37", C="#0969da", G="#bf8700", T="#cf222e", N="#8a8f98"),
        "dark": dict(A="#3fb950", C="#58a6ff", G="#e3b341", T="#ff7b72", N="#8b949e")},
    "Clustal / Jalview (A green, C orange, G red, T blue)": {
        "light": dict(A="#2da02d", C="#d98200", G="#d6322b", T="#2b6fcf", N="#8a8f98"),
        "dark": dict(A="#64f73f", C="#ffb340", G="#eb413c", T="#5aa0ff", N="#8b949e")},
    "Colour-blind safe (Okabe-Ito)": {
        "light": dict(A="#009e73", C="#0072b2", G="#c98a00", T="#d55e00", N="#8a8f98"),
        "dark": dict(A="#2fd0a3", C="#56b4e9", G="#f0e442", T="#ff9a4d", N="#8b949e")},
    "Monochrome": {"light": {}, "dark": {}},
}
BASE_SCHEME_NAMES = tuple(BASE_SCHEMES)
DEFAULT_BASE_SCHEME = BASE_SCHEME_NAMES[0]


def base_colours(scheme: str, light: bool, text: QColor, dim: QColor) -> Dict[str, QColor]:
    """Letter colours for A/C/G/T/N under *scheme* (unknown names fall back to the standard one)."""
    spec = BASE_SCHEMES.get(scheme, BASE_SCHEMES[DEFAULT_BASE_SCHEME])
    d = spec["light" if light else "dark"]
    if not d:                                          # monochrome
        return {b: QColor(text) for b in "ACGT"} | {"N": QColor(dim)}
    return {b: QColor(c) for b, c in d.items()}


def blend(a: QColor, b: QColor, t: float) -> QColor:
    """Linear mix: t=0 -> a, t=1 -> b."""
    t = max(0.0, min(1.0, t))
    return QColor(int(a.red() + (b.red() - a.red()) * t), int(a.green() + (b.green() - a.green()) * t),
                  int(a.blue() + (b.blue() - a.blue()) * t))


def ramp(pal: AlnPalette, t: float) -> QColor:
    """Sequential ramp for identity / posterior colouring: t=0 (poor) -> t=1 (good)."""
    lo = QColor("#d1242f" if pal.light else "#ff7b72")
    mid = QColor("#bf8700" if pal.light else "#e3b341")
    hi = QColor("#1a7f37" if pal.light else "#3fb950")
    t = max(0.0, min(1.0, t))
    return blend(lo, mid, t * 2) if t < 0.5 else blend(mid, hi, (t - 0.5) * 2)
