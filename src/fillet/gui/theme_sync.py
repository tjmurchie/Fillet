"""Whole-GUI theme sync (W33).

Most panels were written against the original dark-navy palette and carry hard-coded colour literals in their
style sheets and matplotlib figures.  Instead of editing hundreds of call sites, this module re-maps those literals
ROLE-wise onto the active theme (``main_window.THEMES``):

    navy page  (#0d1220 ...)  -> theme C_BG            navy panel (#131a28 ...) -> theme C_PANEL
    navy rule  (#2c3a4a ...)  -> theme C_BORDER        light ink  (#e6edf3 ...) -> theme C_TEXT
    grey ink   (#7890a0 ...)  -> theme C_DIM

Under "Dark Navy" the mapping is the identity, so nothing changes there.  Accent / semantic colours (tier greens,
ambers, reds, blue buttons) are kept; on a LIGHT theme chromatic text colours are pushed to >= 3.5:1 against the
panel so amber/green text stays readable.

Entry points:
  * ``install_style_sync(app)`` -- an application event filter that re-maps a widget's style sheet when it is first
    shown (so dialogs, popups and rebuilt panels follow the theme); ``resync_all()`` for a live theme switch.
  * ``install_canvas_theming(canvas)`` -- wraps a matplotlib canvas' ``draw`` so the figure is re-coloured onto
    the active theme just before every draw (each artist remembers its original colour, so switching themes back
    and forth is exact and colours the code sets later are respected).

Exports are a separate path (``export_theme``): white by default, untouched by this module.
"""
from __future__ import annotations

import re
from typing import Dict, Optional, Tuple

_BG = {"#0d1220", "#0d1117", "#0f1522"}
_PANEL = {"#131a28", "#192030", "#1a2535", "#182030", "#1c2536", "#1c2638", "#1c2a3a", "#202e40", "#2a3540",
          "#16161f", "#1c1c2a"}
_BORDER = {"#2c3a4a", "#3a4a5e", "#1e2a38", "#30363d", "#3a4a5a", "#3d5a6a", "#3d5570", "#3d7090", "#586e75"}
_TEXT = {"#e6edf3", "#c0d4e8", "#d0dde8", "#cfe0ef", "#dde8f0", "#e8f0fa", "#c8d8e8", "#b0c4d0", "#a0b8d0",
         "#9bb0c2", "#b0c8d8", "#8bacc8", "#d4d4d4", "#dcdce0"}
_DIM = {"#7890a0", "#5a7898", "#5a7090", "#4a6a8a", "#8b949e", "#8898b0", "#9ea8b4", "#7d8590", "#5a6870", "#858585",
        "#6a8a9a", "#5588aa"}

_ROLE: Dict[str, str] = {}
for _roles, _name in ((_BG, "bg"), (_PANEL, "panel"), (_BORDER, "border"), (_TEXT, "text"), (_DIM, "dim")):
    for _h in _roles:
        _ROLE[_h] = _name

_HEX = re.compile(r"#[0-9a-fA-F]{6}\b")
_COLOR_PROP = re.compile(r"(?<![-\w])color\s*:\s*(#[0-9a-fA-F]{6})\b")


_THEMES_ADDED = False
_CLASH: Dict[str, Dict[str, str]] = {}    # hex -> {"text": ink role, "fill": fill role} for colours that are both


def _add_theme_colours_to_roles(themes: Dict[str, dict]) -> None:
    """W55: code that builds a style sheet from the LIVE ``C_PANEL.name()`` etc. at construction time bakes in whatever
    theme was active then (e.g. Solarized ``#073642`` / ``#eee8d5``), which the dark-navy role table did not know, so a
    live theme switch left that widget (the selection-panel lists) in the old theme.  Every theme's own C_* colours
    are therefore registered as the same roles (never overriding an existing entry, never pure white/black)."""
    global _THEMES_ADDED
    if _THEMES_ADDED:
        return
    seen: Dict[str, set] = {}
    for t in themes.values():
        for key, role in (("C_BG", "bg"), ("C_PANEL", "panel"), ("C_BORDER", "border"), ("C_TEXT", "text"),
                          ("C_DIM", "dim")):
            h = str(t.get(key, "")).lower()
            if len(h) == 7 and h not in ("#ffffff", "#000000"):
                seen.setdefault(h, set()).add(role)
    for h, roles in seen.items():
        if h in _ROLE:
            continue
        if len(roles) == 1:
            _ROLE[h] = next(iter(roles))
        else:
            # the same hex is "panel" in one theme and "text" in another (the Solarized pair): decide by use --
            # as a colour: value it is ink, anywhere else it is a fill
            ink = sorted(r for r in roles if r in ("text", "dim"))
            fill = sorted(r for r in roles if r in ("bg", "panel", "border"))
            _CLASH[h] = {"text": ink[0] if ink else "", "fill": fill[0] if fill else ""}
    _THEMES_ADDED = True


def _active() -> Tuple[Dict[str, str], bool]:
    """(role -> hex for the ACTIVE theme, is_light).  Read live from the main-window singletons."""
    from . import main_window as mw
    _add_theme_colours_to_roles(mw.THEMES)
    import matplotlib.colors as mc
    from ..export_theme import luminance
    roles = {"bg": mw.C_BG.name(), "panel": mw.C_PANEL.name(), "border": mw.C_BORDER.name(),
             "text": mw.C_TEXT.name(), "dim": mw.C_DIM.name()}
    light = luminance(mc.to_rgb(roles["bg"])) > 0.5
    return roles, light


def _legible(hex_colour: str, bg_hex: str, minimum: float) -> str:
    import matplotlib.colors as mc
    from ..export_theme import ensure_contrast
    return mc.to_hex(ensure_contrast(mc.to_rgb(hex_colour), mc.to_rgb(bg_hex), minimum))


def map_colour(hex_colour: str, *, text: bool = False, roles: Optional[dict] = None,
               light: Optional[bool] = None) -> str:
    """Map one colour literal onto the active theme (role colours exactly, chromatic text kept legible)."""
    if roles is None or light is None:
        roles, light = _active()
    h = hex_colour.lower()
    role = _ROLE.get(h)
    if role is None and h in _CLASH:
        role = _CLASH[h]["text" if text else "fill"] or None
    if role is not None:
        out = roles[role]
        if role == "dim":     # faint theme dim inks (Dracula, Solarized) are lifted to a readable contrast
            out = _legible(out, roles["bg"] if light else roles["panel"], 4.0)
        elif role == "border" and text and light:
            # W41a: a "rule" colour used as INK (details section labels were #3d5570) would map to the pale rule
            # colour and vanish on a light page: lift it to a readable contrast (dark themes keep the old identity)
            out = _legible(out, roles["panel"], 4.0)
        return out
    if text and light and h not in ("#ffffff", "#000000"):   # pure white/black pair with an explicit chip background
        return _legible(h, roles["panel"], 3.5)
    return hex_colour


# Declaration groups that paint an accent-blue background (buttons, call-out boxes) are self-contained dark
# "chips" with light text: they are left exactly as written so the text/background pairing stays legible.
_ACCENT_BG = {"#1d3550", "#183049", "#1c3050", "#224060", "#27496d", "#10283d", "#2a4060", "#1e3048", "#4a3a10",
              "#5a4818", "#1a3020", "#1a3a3a", "#5c4000"}
_ACCENT_RE = re.compile(r"background(?:-color)?\s*:\s*(#[0-9a-fA-F]{6}\b|rgba?\(\s*\d+\s*,\s*\d+\s*,\s*\d+)")
_GROUP_RE = re.compile(r"\{[^{}]*\}|\"[^\"]*\"|'[^']*'")


def _is_dark_chip_bg(value: str) -> bool:
    """A non-role, dark background (accent-blue button / call-out / translucent dark panel) = a 'chip'."""
    try:
        if value.startswith("#"):
            if value.lower() in _ROLE or value.lower() in _CLASH:
                return False
            r, g, b = (int(value[i:i + 2], 16) / 255.0 for i in (1, 3, 5))
        else:
            r, g, b = (int(x) / 255.0 for x in re.findall(r"\d+", value)[:3])
    except Exception:
        return False
    from ..export_theme import luminance
    return luminance((r, g, b)) < 0.12


def _remap_group(chunk: str, roles: dict, light: bool) -> str:
    for m in _ACCENT_RE.finditer(chunk):
        if m.group(1).lower() in _ACCENT_BG or _is_dark_chip_bg(m.group(1)):
            return chunk
    text_spans = {m.start(1) for m in _COLOR_PROP.finditer(chunk)}

    def _sub(m):
        return map_colour(m.group(0), text=(m.start() in text_spans), roles=roles, light=light)

    return _HEX.sub(_sub, chunk)


def remap_stylesheet(ss: str) -> str:
    """Return ``ss`` with the dark-navy role literals replaced by the active theme's colours."""
    if not ss or "#" not in ss:
        return ss
    roles, light = _active()
    out, pos = [], 0
    for m in _GROUP_RE.finditer(ss):          # braces / quoted style="..." groups are remapped one by one
        out.append(_remap_group(ss[pos:m.start()], roles, light))
        out.append(_remap_group(m.group(0), roles, light))
        pos = m.end()
    out.append(_remap_group(ss[pos:], roles, light))
    return "".join(out)


# ── widget style sheets ─────────────────────────────────────────────────────────

_ORIG = "_w33_orig_ss"
_APPLIED = "_w33_applied_ss"


def sync_widget(w) -> bool:
    """Re-map ``w``'s own style sheet onto the active theme (remembering the original). True if it changed."""
    try:
        ss = w.styleSheet()
    except Exception:
        return False
    if not ss:
        return False
    orig = w.property(_ORIG)
    last = w.property(_APPLIED)
    if orig is None or ss != last:           # first sight, or the code set a fresh style sheet
        orig = ss
        w.setProperty(_ORIG, ss)
    new = remap_stylesheet(orig)
    w.setProperty(_APPLIED, new)
    if new != ss:
        w.setStyleSheet(new)
        return True
    return False


def resync_all() -> int:
    """Live theme switch: re-map every widget's style sheet and re-polish the tree. Returns widgets changed."""
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance()
    if app is None:
        return 0
    n = 0
    widgets = list(app.allWidgets())
    for w in widgets:
        if sync_widget(w):
            n += 1
    for w in widgets:      # re-polish so style-sheet-styled widgets pick up the new application palette
        try:
            if w.styleSheet():
                w.style().unpolish(w)
                w.style().polish(w)
            w.update()
        except Exception:
            pass
    try:
        redraw_canvases()
    except Exception:
        pass
    try:
        refresh_explainers(widgets)      # W41a: explainer popup + "?" row labels / Learn-more links follow the theme
    except Exception:
        pass
    return n


def refresh_explainers(widgets=None) -> int:
    """Re-render the shared explainer popup and every explainer label / link (their rich text embeds a colour)."""
    import sys
    mod = sys.modules.get("fillet.gui.explainer_widgets")
    if mod is None:
        return 0                       # never used in this process: nothing on screen to refresh
    n = 0
    mw = sys.modules.get("fillet.gui.manual_window")        # W191: the Fillet Manual window follows the palette
    if mw is not None and getattr(mw, "_WINDOW", None) is not None:
        try:
            mw._WINDOW.refresh_theme()
            n += 1
        except RuntimeError:
            pass
    hub = mod.ExplainerHub._instance
    if hub is not None and hub._popup is not None:
        try:
            hub._popup.refresh_theme()
            n += 1
        except RuntimeError:           # stale popup whose C++ object died with an earlier QApplication: forget it
            hub._popup = None
    if widgets is None:
        from qtpy.QtWidgets import QApplication
        app = QApplication.instance()
        widgets = list(app.allWidgets()) if app is not None else []
    for w in widgets:
        fn = getattr(w, "render_help_link", None) or getattr(w, "render_link", None)
        if callable(fn):
            try:
                fn()
                n += 1
            except RuntimeError:
                pass
    return n


def _tooltip_text_for(obj, ev) -> str:
    """The tool-tip Qt would show for ``obj`` at the event position (widget tip, or the graphics item under a
    QGraphicsView viewport)."""
    from qtpy.QtWidgets import QGraphicsView
    txt = obj.toolTip() if hasattr(obj, "toolTip") else ""
    if txt:
        return txt
    view = obj.parent() if isinstance(obj.parent(), QGraphicsView) else None
    if view is not None and view.viewport() is obj:
        it = view.itemAt(ev.pos())
        while it is not None:
            tip = it.toolTip()
            if tip:
                return tip
            it = it.parentItem()
    return ""


def _themed_tooltip(obj, ev) -> bool:
    """Tool tips carry inline colours written for the navy palette (light text on the tip colour); on any other
    theme re-map them so they stay readable, then show them ourselves. False = let Qt show the default."""
    from qtpy.QtWidgets import QToolTip
    txt = _tooltip_text_for(obj, ev)
    if not txt or "#" not in txt:
        return False
    new = remap_stylesheet(txt)
    if new == txt:
        return False
    QToolTip.showText(ev.globalPos(), new, obj)
    return True


_FILTER = None


def install_style_sync(app=None):
    """Install the application-wide event filter (idempotent)."""
    global _FILTER
    from qtpy.QtCore import QObject, QEvent
    from qtpy.QtWidgets import QApplication, QWidget
    app = app or QApplication.instance()
    if app is not None:
        try:        # W191: application-wide tooltip popup + on-screen guard for dialog windows (both idempotent)
            from .tooltip_manager import install_tooltip_manager
            from .placement import install_window_guard
            install_tooltip_manager(app)
            install_window_guard(app)
            from .combo_popup import install_combo_popup_fit     # combo popups widen to their widest item
            install_combo_popup_fit(app)
            from .manual_window import install_manual_hotkey
            install_manual_hotkey(app)
        except Exception:
            pass
    if app is None or _FILTER is not None:
        return _FILTER

    class _StyleSync(QObject):
        def eventFilter(self, obj, ev):          # noqa: N802
            try:
                t = ev.type()
                if t == QEvent.Show and isinstance(obj, QWidget):
                    sync_widget(obj)
                elif t == QEvent.ToolTip and isinstance(obj, QWidget):
                    return _themed_tooltip(obj, ev)
            except Exception:
                pass
            return False

    _FILTER = _StyleSync(app)
    app.installEventFilter(_FILTER)
    patch_qt_canvas_class()
    return _FILTER


# ── matplotlib figures ───────────────────────────────────────────────────────────

def _hex_of(c) -> Optional[str]:
    import matplotlib.colors as mc
    try:
        return mc.to_hex(c).lower()
    except Exception:
        return None


def _norm(value):
    """Comparable form of a colour or a list of colours."""
    if isinstance(value, (list, tuple)) and value and not isinstance(value[0], (int, float)):
        return tuple(_hex_of(v) for v in value)
    if hasattr(value, "tolist") and getattr(value, "ndim", 1) == 2:
        return tuple(_hex_of(v) for v in value)
    return _hex_of(value)


def _recolour_prop(artist, key, getter, setter, mapper) -> None:
    """Re-colour one property. The original is stored ON the artist (so it lives and dies with it); if the current
    value is neither the stored original nor what we applied last, the code changed it deliberately and the
    current value becomes the new original."""
    store = artist.__dict__.setdefault("_w33_o", {})
    cur = getter()
    cur_n = _norm(cur)
    ent = store.get(key)
    if ent is not None and cur_n in (ent[1], ent[0]):
        orig_raw, orig_n = ent[2], ent[0]
    else:
        orig_raw, orig_n = cur, cur_n
    mapped = mapper(orig_raw)
    if mapped is None:                      # this theme leaves the colour alone: put the original back if we changed it
        if cur_n != orig_n:
            setter(orig_raw)
            cur_n = _norm(getter())
        store[key] = (orig_n, cur_n, orig_raw)
        return
    setter(mapped)
    store[key] = (orig_n, _norm(getter()), orig_raw)


def recolour_figure(fig) -> None:
    """Re-colour a (screen) Figure onto the active theme in place (see module docstring)."""
    roles, light = _active()

    def _one(c, text=False):
        h = _hex_of(c)
        if h is None:
            return None
        out = map_colour(h, text=text, roles=roles, light=light)
        return None if out.lower() == h else out

    def _many(cs, text=False):
        res, changed = [], False
        for c in cs:
            o = _one(c, text)
            changed = changed or o is not None
            res.append(o if o is not None else c)
        return res if changed else None

    def prop(artist, key, getter, setter, text=False):
        _recolour_prop(artist, key, getter, setter, lambda raw: _one(raw, text))

    def face(artist):
        prop(artist, "fc", artist.get_facecolor, artist.set_facecolor)

    face(fig.patch)
    axes = list(fig.axes) + [c for a in fig.axes for c in getattr(a, "child_axes", ())]
    for ax in axes:
        face(ax.patch)
        for sp in ax.spines.values():
            prop(sp, "ec", sp.get_edgecolor, sp.set_edgecolor)
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                for ln in (tick.tick1line, tick.tick2line, tick.gridline):
                    prop(ln, "c", ln.get_color, ln.set_color)
                for lab in (tick.label1, tick.label2):
                    prop(lab, "c", lab.get_color, lab.set_color, text=True)
            prop(axis.label, "c", axis.label.get_color, axis.label.set_color, text=True)
        for t in (ax.title, ax._left_title, ax._right_title):
            prop(t, "c", t.get_color, t.set_color, text=True)
        for t in ax.texts:
            prop(t, "c", t.get_color, t.set_color, text=True)
            bb = t.get_bbox_patch()
            if bb is not None:
                face(bb)
        for ln in ax.lines:
            prop(ln, "c", ln.get_color, ln.set_color)
        for coll in ax.collections:
            try:
                ecs = coll.get_edgecolor()
                if len(ecs):
                    _recolour_prop(coll, "ec", lambda c=coll: [tuple(x) for x in c.get_edgecolor()],
                                   coll.set_edgecolor, lambda raw: _many(raw))
            except Exception:
                pass
        lg = ax.get_legend()
        if lg is not None:
            fr = lg.get_frame()
            face(fr)
            prop(fr, "ec", fr.get_edgecolor, fr.set_edgecolor)
            for t in lg.get_texts():
                prop(t, "c", t.get_color, t.set_color, text=True)
    for t in fig.texts:
        prop(t, "c", t.get_color, t.set_color, text=True)


_CLASS_PATCHED = False


def patch_qt_canvas_class() -> bool:
    """Make EVERY on-screen matplotlib Qt canvas follow the theme (class-level wrap of ``draw``). Exports render on
    Agg canvases / throw-away figures and never pass through here."""
    global _CLASS_PATCHED
    if _CLASS_PATCHED:
        return True
    try:
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    except Exception:
        return False
    original = FigureCanvasQTAgg.draw

    def _draw(self, *a, **k):
        try:
            recolour_figure(self.figure)
        except Exception:
            pass
        return original(self, *a, **k)

    FigureCanvasQTAgg.draw = _draw
    _CLASS_PATCHED = True
    return True


def redraw_canvases() -> int:
    """Ask every live Qt matplotlib canvas to redraw (after a theme change)."""
    from qtpy.QtWidgets import QApplication
    app = QApplication.instance()
    n = 0
    if app is None:
        return 0
    try:
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    except Exception:
        return 0
    for w in app.allWidgets():
        if isinstance(w, FigureCanvasQTAgg):
            try:
                w.draw_idle()
                n += 1
            except Exception:
                pass
    return n


def install_canvas_theming(canvas) -> None:
    """Wrap ``canvas.draw`` so the figure follows the active theme on every draw (idempotent)."""
    if getattr(canvas, "_w33_wrapped", False):
        return
    original = canvas.draw

    def _draw(*a, **k):
        try:
            recolour_figure(canvas.figure)
        except Exception:
            pass
        return original(*a, **k)

    canvas.draw = _draw
    canvas._w33_wrapped = True
