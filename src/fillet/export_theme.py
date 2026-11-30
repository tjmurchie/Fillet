"""Export theme: every exportable Fillet figure defaults to a WHITE page with dark ink.

Default is ``"light"`` (white background, dark text/lines/ticks/legend frames, tier-coloured labels darkened
to WCAG >= 4.5:1 while keeping their hue).  ``"dark"`` is the app's navy look, available as an explicit option:

* GUI: QSettings key ``export/theme`` ("light" | "dark"), exposed as an "Export theme" combo / menu.
* CLI: ``--export-theme {light,dark}`` on figure-producing commands (see :func:`add_cli_flag`).
* Library: ``rc_for(theme)`` (rcParams for ``plt.rc_context`` around figure CREATION),
  ``apply_export_theme(fig, theme)`` (post-render recolour of a drawn Figure, in place),
  ``save_figure(fig, path, theme)`` (recolour + savefig with the right facecolor), and
  ``export_palette(theme)`` (context manager that temporarily swaps the mutable ``C_*`` Qt colour
  singletons so QGraphicsScene / QPainter exports render on white).

Text drawn on a coloured data cell (heatmap in-cell values, ...) opts out of the recolour pass with
``gid="on_cell"``.  Pure Python; matplotlib / Qt are imported lazily.
"""
from __future__ import annotations

import colorsys
import contextlib
import os
from typing import Any, Dict, Iterator, Optional

DEFAULT_EXPORT_THEME = "light"
SETTINGS_KEY = "export/theme"
ENV_VAR = "FILLET_EXPORT_THEME"
ON_CELL_GID = "on_cell"

LIGHT: Dict[str, str] = {
    "name": "light", "fig_bg": "#ffffff", "axes_bg": "#ffffff", "fg": "#111111",
    "fg_dim": "#555555", "spine": "#333333", "grid": "#cccccc",
    "legend_face": "#ffffff", "legend_edge": "#bbbbbb",
    # Qt-scene palette (matches the 'Light Classic' app theme, with a pure white page)
    "C_BG": "#ffffff", "C_PANEL": "#f5f7fa", "C_BORDER": "#d0d7de", "C_TEXT": "#24292f", "C_DIM": "#6e7781",
}
DARK: Dict[str, str] = {
    "name": "dark", "fig_bg": "#0d1220", "axes_bg": "#131a28", "fg": "#e6edf3",
    "fg_dim": "#9bb0c2", "spine": "#2c3a4a", "grid": "#2c3a4a",
    "legend_face": "#1c2536", "legend_edge": "#2c3a4a",
    "C_BG": "#0d1220", "C_PANEL": "#131a28", "C_BORDER": "#2c3a4a", "C_TEXT": "#e6edf3", "C_DIM": "#7890a0",
}
THEMES: Dict[str, Dict[str, str]] = {"light": LIGHT, "dark": DARK}
CHOICES = ("light", "dark")


def normalise_theme(theme: Optional[str]) -> str:
    """Map anything (None, 'White', 'Light', 'dark', ...) to 'light' or 'dark' (default light)."""
    t = str(theme or "").strip().lower()
    if t.startswith("dark"):
        return "dark"
    return "light"


# ── persisted choice ─────────────────────────────────────────────────────────

def get_export_theme(settings: Any = None) -> str:
    """The user's export theme: env override, then QSettings 'export/theme', else 'light'."""
    env = os.environ.get(ENV_VAR)
    if env:
        return normalise_theme(env)
    try:
        if settings is None:
            from qtpy.QtCore import QSettings
            settings = QSettings("TackleBox", "Fillet")
        return normalise_theme(settings.value(SETTINGS_KEY, DEFAULT_EXPORT_THEME))
    except Exception:
        return DEFAULT_EXPORT_THEME


def set_export_theme(theme: str, settings: Any = None) -> str:
    theme = normalise_theme(theme)
    try:
        if settings is None:
            from qtpy.QtCore import QSettings
            settings = QSettings("TackleBox", "Fillet")
        settings.setValue(SETTINGS_KEY, theme)
    except Exception:
        pass
    return theme


def make_export_theme_combo(parent: Any = None) -> Any:
    """A small 'Light | Dark' QComboBox bound to the persisted export theme (QSettings 'export/theme').
    Changing it saves immediately; every export in the program reads the same setting."""
    from qtpy.QtWidgets import QComboBox
    cb = QComboBox(parent)
    cb.addItem("Export: Light", "light")
    cb.addItem("Export: Dark", "dark")
    cb.setFixedHeight(26)
    cb.setToolTip("Background of exported figures (PNG / SVG / PDF / clipboard).\n"
                  "Light = white page with dark text (default, journal-ready); Dark = navy page.\n"
                  "Remembered between sessions and shared by every panel.")
    cb.setCurrentIndex(1 if get_export_theme() == "dark" else 0)
    cb.currentIndexChanged.connect(lambda _i, c=cb: set_export_theme(c.currentData()))
    return cb


def add_cli_flag(parser: Any) -> None:
    """Add ``--export-theme {light,dark}`` (default light) to an argparse parser."""
    parser.add_argument("--export-theme", choices=list(CHOICES), default=DEFAULT_EXPORT_THEME,
                        help="Background of exported figures: 'light' = white page with dark ink (default), "
                             "'dark' = navy page with light ink.")


# ── matplotlib ───────────────────────────────────────────────────────────────

def rc_for(theme: str = DEFAULT_EXPORT_THEME) -> dict:
    """rcParams for ``plt.rc_context()``: wrap figure CREATION so nothing inherits another panel's style."""
    t = THEMES[normalise_theme(theme)]
    return {
        "figure.facecolor": t["fig_bg"], "axes.facecolor": t["axes_bg"], "savefig.facecolor": t["fig_bg"],
        "axes.edgecolor": t["spine"], "axes.labelcolor": t["fg"], "axes.titlecolor": t["fg"],
        "text.color": t["fg"], "xtick.color": t["fg"], "ytick.color": t["fg"], "grid.color": t["grid"],
        "legend.facecolor": t["legend_face"], "legend.edgecolor": t["legend_edge"],
    }


def _lin(c: float) -> float:
    return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4


def luminance(rgb) -> float:
    r, g, b = (_lin(x) for x in rgb[:3])
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a, b) -> float:
    la, lb = luminance(a), luminance(b)
    hi, lo = max(la, lb), min(la, lb)
    return (hi + 0.05) / (lo + 0.05)


def ensure_contrast(rgb, bg, minimum: float = 4.5):
    """Keep the hue, move lightness away from ``bg`` until WCAG contrast >= ``minimum``."""
    r, g, b = rgb[:3]
    if contrast((r, g, b), bg) >= minimum:
        return (r, g, b)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    going_dark = luminance(bg) > 0.5
    for _ in range(60):
        l = max(0.0, l - 0.02) if going_dark else min(1.0, l + 0.02)
        cand = colorsys.hls_to_rgb(h, l, s)
        if contrast(cand, bg) >= minimum:
            return cand
    return (0.0, 0.0, 0.0) if going_dark else (1.0, 1.0, 1.0)


def text_color_on_cell(rgba) -> str:
    """Black or white, whichever reads better on a heatmap cell of colour ``rgba`` (luminance rule)."""
    return "black" if luminance(rgba) > 0.4 else "white"


def apply_export_theme(fig, theme: str = DEFAULT_EXPORT_THEME) -> None:
    """Re-colour an already drawn Figure IN PLACE for ``theme`` ('light' | 'dark').

    Use on a throw-away figure (or after the screen copy is no longer needed)."""
    import matplotlib.colors as mc
    import matplotlib.patheffects as pe_mod
    from matplotlib.legend import Legend
    from matplotlib.lines import Line2D
    from matplotlib.text import Text
    theme = normalise_theme(theme)
    t = THEMES[theme]
    bg = mc.to_rgb(t["fig_bg"])
    dark_target = luminance(bg) < 0.5
    fig.set_facecolor(t["fig_bg"])
    for ax in list(fig.axes) + [c for a in fig.axes for c in getattr(a, "child_axes", ())]:  # W34: inset axes too
        # recolour only axes whose face is on the "wrong" side (keeps deliberately tinted panels)
        try:
            fc = mc.to_rgba(ax.get_facecolor())
            if fc[3] > 0.05 and (luminance(fc) < 0.5) != dark_target:
                ax.set_facecolor(t["axes_bg"])
        except Exception:
            pass
        for sp in ax.spines.values():
            sp.set_edgecolor(t["spine"])
        # W34: tick MARK colour only; the tick-label colour is handled by the Text pass below (chrome -> ink,
        # tier-coloured labels keep their hue) -- colors= used to flatten tier-coloured taxon labels to ink.
        ax.tick_params(color=t["fg"], which="both")
        for ln in ax.get_xgridlines() + ax.get_ygridlines():
            if ln.get_visible():
                ln.set_color(t["grid"])
    for txt in fig.findobj(Text):
        if txt.get_gid() == ON_CELL_GID:
            continue
        try:
            rgb = mc.to_rgb(txt.get_color())
        except Exception:
            continue
        chrome = (luminance(rgb) > 0.6) if not dark_target else (luminance(rgb) < 0.15)
        txt.set_color(t["fg"] if chrome else ensure_contrast(rgb, bg))
        effects = txt.get_path_effects()
        if effects:        # text halos: the halo colour must follow the page colour
            new = []
            for e in effects:
                if isinstance(e, (pe_mod.Stroke, pe_mod.withStroke)):
                    gc = dict(getattr(e, "_gc", {}) or {})
                    off = getattr(e, "_offset", (0, 0))
                    gc["foreground"] = t["fig_bg"]
                    new.append(pe_mod.withStroke(**gc) if isinstance(e, pe_mod.withStroke)
                               else pe_mod.Stroke(offset=off, **gc))
                else:
                    new.append(e)
            txt.set_path_effects(new)
        bp = txt.get_bbox_patch()
        if bp is not None and (luminance(mc.to_rgb(bp.get_facecolor())) < 0.5) != dark_target:
            bp.set_facecolor(t["legend_face"])
            bp.set_edgecolor(t["legend_edge"])
    for lg in fig.findobj(Legend):
        fr = lg.get_frame()
        fr.set_facecolor(t["legend_face"])
        fr.set_edgecolor(t["legend_edge"])
        fr.set_alpha(0.95)
    for ln in fig.findobj(Line2D):
        try:
            c = mc.to_rgb(ln.get_color())
        except Exception:
            continue
        if (luminance(c) > 0.7 and not dark_target) or (luminance(c) < 0.05 and dark_target):
            ln.set_color(ensure_contrast(c, bg, 3.0))


def save_figure(fig, path, theme: str = DEFAULT_EXPORT_THEME, dpi: int = 200, **kw) -> None:
    """``savefig()`` honouring the export theme (recolours ``fig`` in place first)."""
    theme = normalise_theme(theme)
    apply_export_theme(fig, theme)
    kw.setdefault("bbox_inches", "tight")
    fig.savefig(path, dpi=dpi, facecolor=THEMES[theme]["fig_bg"], edgecolor="none", **kw)


# ── Qt (QGraphicsScene / QPainter) exports ───────────────────────────────────

def qt_export_palette(theme: str = DEFAULT_EXPORT_THEME) -> dict:
    """QColor palette for QPainter exports (keys: bg, panel, border, text, dim)."""
    from qtpy.QtGui import QColor
    t = THEMES[normalise_theme(theme)]
    return {"bg": QColor(t["C_BG"]), "panel": QColor(t["C_PANEL"]), "border": QColor(t["C_BORDER"]),
            "text": QColor(t["C_TEXT"]), "dim": QColor(t["C_DIM"])}


@contextlib.contextmanager
def export_palette(theme: str = DEFAULT_EXPORT_THEME, refresh=None) -> Iterator[dict]:
    """Temporarily set the mutable main-window colour singletons (``C_BG`` ... ``C_TREE_*``) to the export
    theme, call ``refresh()`` (e.g. ``view.refresh_theme``) so scenes rebuild, yield the QColor palette, then
    restore the previous colours and ``refresh()`` again.  Nothing leaks even if the body raises."""
    from qtpy.QtGui import QColor
    from .gui import main_window as mw
    t = THEMES[normalise_theme(theme)]
    names = ("C_BG", "C_PANEL", "C_BORDER", "C_TEXT", "C_DIM")
    tree_map = {"C_TREE_BG": "C_BG", "C_TREE_TEXT": "C_TEXT", "C_TREE_DIM": "C_DIM"}
    saved = {n: QColor(getattr(mw, n)) for n in list(names) + list(tree_map)}
    try:
        for n in names:
            getattr(mw, n).setNamedColor(t[n])
        for n, src in tree_map.items():
            getattr(mw, n).setNamedColor(t[src])
        if refresh is not None:
            refresh()
        yield qt_export_palette(theme)
    finally:
        for n, col in saved.items():
            getattr(mw, n).setRgba(col.rgba())
        if refresh is not None:
            try:
                refresh()
            except Exception:
                pass


@contextlib.contextmanager
def scene_text_legible(scene, bg, minimum: float = 4.5) -> Iterator[int]:
    """Temporarily push every text item of a QGraphicsScene to WCAG ``minimum`` contrast against ``bg``
    (hue kept; tier-coloured labels written for a dark page become readable on white), restoring the
    original colours on exit.  Yields the number of items adjusted."""
    from qtpy.QtGui import QBrush, QColor
    from qtpy.QtWidgets import QGraphicsSimpleTextItem, QGraphicsTextItem
    bg_rgb = (bg.redF(), bg.greenF(), bg.blueF())
    undo = []
    try:
        for it in scene.items():
            if isinstance(it, QGraphicsTextItem):
                old = QColor(it.defaultTextColor())
                new = ensure_contrast((old.redF(), old.greenF(), old.blueF()), bg_rgb, minimum)
                if tuple(round(x, 3) for x in new) != (round(old.redF(), 3), round(old.greenF(), 3), round(old.blueF(), 3)):
                    undo.append((it, "t", old))
                    c = QColor.fromRgbF(*new)
                    c.setAlphaF(old.alphaF())
                    it.setDefaultTextColor(c)
            elif isinstance(it, QGraphicsSimpleTextItem):
                old = QColor(it.brush().color())
                new = ensure_contrast((old.redF(), old.greenF(), old.blueF()), bg_rgb, minimum)
                if tuple(round(x, 3) for x in new) != (round(old.redF(), 3), round(old.greenF(), 3), round(old.blueF(), 3)):
                    undo.append((it, "s", old))
                    c = QColor.fromRgbF(*new)
                    c.setAlphaF(old.alphaF())
                    it.setBrush(QBrush(c))
        yield len(undo)
    finally:
        for it, kind, old in undo:
            try:
                if kind == "t":
                    it.setDefaultTextColor(old)
                else:
                    it.setBrush(QBrush(old))
            except RuntimeError:  # item deleted by a rebuild
                pass


def export_scene_themed(scene_getter, path: str, theme: Optional[str] = None, refresh=None,
                        rect_fn=None, title: str = "Fillet figure") -> None:
    """Export a QGraphicsScene as PNG or SVG on the export-theme background (white by default).

    ``scene_getter`` runs AFTER the palette swap (``refresh()`` may rebuild the scene, e.g.
    ``view.refresh_theme``); ``rect_fn(scene)`` picks the source rect (default ``sceneRect()``).  SVG gets
    an explicit full-page background rect; text colours are pushed to >= 4.5:1 against the page.  The
    on-screen palette and item colours are restored afterwards.  Raises OSError if a PNG cannot be saved."""
    from qtpy.QtGui import QPainter, QPixmap
    from qtpy.QtCore import QSize
    theme = normalise_theme(theme) if theme else get_export_theme()
    with export_palette(theme, refresh=refresh) as pal:
        scene = scene_getter()
        rect = rect_fn(scene) if rect_fn else scene.sceneRect()
        if rect.isEmpty():
            return
        with scene_text_legible(scene, pal["bg"]):
            if path.lower().endswith(".svg"):
                from qtpy.QtSvg import QSvgGenerator
                gen = QSvgGenerator()
                gen.setFileName(path)
                gen.setSize(QSize(max(1, int(rect.width())), max(1, int(rect.height()))))
                gen.setViewBox(rect)
                gen.setTitle(title)
                gen.setDescription("Generated by Fillet")
                painter = QPainter(gen)
                painter.setRenderHint(QPainter.Antialiasing)
                painter.fillRect(rect, pal["bg"])
                scene.render(painter, source=rect)
                painter.end()
            else:
                pm = QPixmap(max(1, int(rect.width())), max(1, int(rect.height())))
                pm.fill(pal["bg"])
                painter = QPainter(pm)
                painter.setRenderHint(QPainter.Antialiasing)
                scene.render(painter, source=rect)
                painter.end()
                if not pm.save(path):
                    raise OSError(f"QPixmap.save failed for {path}")


def svg_with_background(svg_path: str, color: str) -> None:
    """Insert a full-page background ``<rect>`` right after the opening ``<svg ...>`` tag of an SVG file
    (QSvgGenerator output is transparent by default)."""
    import re
    with open(svg_path, "r", encoding="utf-8") as fh:
        s = fh.read()
    m = re.search(r"<svg\b[^>]*>", s)
    if not m or 'id="export-background"' in s:
        return
    rect = ('<rect id="export-background" x="-100000" y="-100000" width="200000" height="200000" '
            f'fill="{color}" stroke="none"/>')
    s = s[:m.end()] + rect + s[m.end():]
    with open(svg_path, "w", encoding="utf-8") as fh:
        fh.write(s)


# ── HTML report ──────────────────────────────────────────────────────────────

def html_css(theme: str = DEFAULT_EXPORT_THEME) -> Dict[str, str]:
    """Colours for the HTML report CSS: body background/foreground, muted text, table borders."""
    t = THEMES[normalise_theme(theme)]
    return {"bg": t["fig_bg"], "fg": t["fg"], "dim": t["fg_dim"], "border": t["legend_edge"],
            "panel": t["C_PANEL"]}
