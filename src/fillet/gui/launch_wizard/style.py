"""Visual tokens and style sheet of the launch wizard.

Colours come from the main window's theme table (``fillet.gui.main_window.THEMES`` and the ``C_*``
accent colours) so the wizard follows the theme chosen in Fillet (``QSettings`` key ``display/theme``).
Nothing here hard-codes a palette beyond the logo accents.

Object names and dynamic properties used by the QSS (pages and widgets set them):

* ``QLabel#pageTitle`` / ``QLabel#pageSubtitle``: page header.
* ``QLabel[role="dim"]`` (secondary text), ``QLabel[role="error"]`` (inline error text under a field),
  ``QLabel[role="warn"]``, ``QLabel[role="why"]`` (italic why-it-matters line), ``QLabel[role="changed"]`` (the dot that
  marks a changed value), ``QLabel[role="rowLabel"|"rowLabelKey"|"cardTitle"]``; ``QFrame[settingRow="true"]``,
  ``QFrame#keyCard``.
* ``QLineEdit`` / ``QComboBox`` / ``QAbstractSpinBox`` carry an explicit fill (``field``), a 1 px border (``field_border``,
  at least 3:1 against the page, the card and the zebra band) and a 2 px focus ring; ``QToolButton#rowHelp`` is the round
  ``?`` of a setting row; ``SettingGrid`` takes its band colour from ``qproperty-zebraColor`` (``zebra``); ``QFrame#keyCard``
  is a card (``card`` fill, ``card_border``). :func:`contrast_ratio` is the WCAG formula the contrast tests use.
* ``QFrame#warningBox`` (amber box; labels inside inherit the colour).
* ``QGroupBox#keyBlock`` (orange 2 px border and title), ``QGroupBox#dbBlock`` (blue border and title).
* ``QToolButton#sectionHeader`` (collapsible section header, arrow shown by the widget itself).
* ``QLabel[pill="<status>"]`` with status in ``PILL_COLOURS`` (see :func:`make_pill`).
* ``QWidget#stepper``, ``QPushButton[stepItem="true"]`` with ``[current="true"]`` and ``[stepState="..."]``.
* ``QFrame#validationBar``, ``QLabel#sideLog``, ``QTextBrowser#helpBody``.

Fully-qualified Qt enums are used throughout so the code runs on PyQt5 and PyQt6.
"""
from __future__ import annotations

import os
import tempfile
from typing import Any, Dict, Optional, Sequence, Tuple

SPACING = (4, 8, 12, 16, 24)
SPACE_XS, SPACE_S, SPACE_M, SPACE_L, SPACE_XL = SPACING
RADIUS = 4
FONT_SMALL = 11
FONT_BODY = 13
FONT_SUBTITLE = 13
FONT_TITLE = 20

DEFAULT_THEME = "Dark Navy"

# Fallback accents (the logo colours defined in the main window) used only when that module cannot be imported.
_ACCENT_FALLBACK = {
    "orange": "#e08028", "blue": "#3498e0", "green": "#50b840",
    "yellow": "#c8a010", "red": "#e03838", "teal": "#20c0b0",
}

PILL_COLOURS: Dict[str, str] = {
    "validated-default": "#50b840",
    "opt-in": "#20c0b0",
    "experimental": "#c8a010",
    "provisional": "#c8a010",
    "unwired": "#7890a0",
    "deprecated": "#e03838",
}
PILL_LABELS: Dict[str, str] = {
    "validated-default": "validated default",
    "opt-in": "opt-in",
    "experimental": "experimental",
    "provisional": "provisional",
    "unwired": "not wired",
    "deprecated": "deprecated",
}

WARNING_BG = "#3a2a00"
WARNING_FG = "#f0c060"
WARNING_BORDER = "#7a5a00"

# State glyphs (allowed UI glyphs): complete, warnings, errors, not visited.
GLYPH_OK = "✓"
GLYPH_WARNING = "!"
GLYPH_ERROR = "✕"
GLYPH_NONE = "·"


def escape_amp(text: Any) -> str:
    """Escape ``&`` so Qt does not turn it into a keyboard mnemonic (buttons, menu entries, tab text)."""
    return str(text).replace("&", "&&")


def theme_names() -> Tuple[str, ...]:
    from fillet.gui.main_window import THEMES
    return tuple(THEMES)


def current_theme_name() -> str:
    """Theme name stored by the main GUI (``display/theme``); the default when unset or unknown."""
    try:
        from qtpy.QtCore import QSettings
        name = str(QSettings("TackleBox", "Fillet").value("display/theme", DEFAULT_THEME))
    except Exception:
        return DEFAULT_THEME
    return name if name in theme_names() else DEFAULT_THEME


def _accents() -> Dict[str, str]:
    try:
        from fillet.gui import main_window as mw
        return {
            "orange": mw.C_ORANGE.name(), "blue": mw.C_BLUE.name(), "green": mw.C_GREEN.name(),
            "yellow": mw.C_YELLOW.name(), "red": mw.C_RED.name(), "teal": mw.C_PURPLE.name(),
        }
    except Exception:
        return dict(_ACCENT_FALLBACK)


def tokens(theme: Optional[str] = None) -> Dict[str, Any]:
    """Every colour and size the QSS needs, resolved for *theme*."""
    from fillet.gui.main_window import THEMES
    name = theme if theme in THEMES else DEFAULT_THEME
    t = THEMES[name]
    acc = _accents()
    out: Dict[str, Any] = {
        "theme": name,
        "bg": t["C_BG"], "panel": t["C_PANEL"], "border": t["C_BORDER"], "text": t["C_TEXT"], "dim": t["C_DIM"],
        "window": t["qt_window"], "base": t["qt_base"], "alt": t["qt_alt"], "tip": t["qt_tip"],
        "button": t["qt_btn"], "accent": t["qt_high"], "body_text": t["qt_text"],
        "key": acc["orange"], "databases": acc["blue"],
        "ok": acc["green"], "warning": acc["yellow"], "error": acc["red"], "info": acc["blue"],
        "orange": acc["orange"], "blue": acc["blue"], "green": acc["green"], "yellow": acc["yellow"],
        "red": acc["red"], "teal": acc["teal"],
        "warning_bg": WARNING_BG, "warning_fg": WARNING_FG, "warning_border": WARNING_BORDER,
        "spacing": SPACING, "radius": RADIUS,
        "font_small": FONT_SMALL, "font_body": FONT_BODY, "font_title": FONT_TITLE,
        "pills": dict(PILL_COLOURS),
    }
    out["light"] = _is_light(out["bg"])
    out["link"] = "#0b5cad" if out["light"] else "#4fc3f7"
    if out["light"]:
        # Text in the logo accents is too pale on a light background; darken it (borders keep the accent).
        for key in ("ok", "warning", "error"):
            out[key] = _readable(out[key])
    _derive_surfaces(out)
    return out


def _channel(c: float) -> float:
    return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4


def relative_luminance(hex_colour: str) -> float:
    """WCAG relative luminance of ``#rrggbb``."""
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))
    return 0.2126 * _channel(r) + 0.7152 * _channel(g) + 0.0722 * _channel(b)


def contrast_ratio(a: str, b: str) -> float:
    """WCAG contrast ratio of two ``#rrggbb`` colours (1.0 to 21.0)."""
    la, lb = sorted((relative_luminance(a), relative_luminance(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


def _mix(a: str, b: str, t: float) -> str:
    """``a`` moved the fraction *t* of the way to ``b`` (both ``#rrggbb``)."""
    ha, hb = a.lstrip("#"), b.lstrip("#")
    out = []
    for i in (0, 2, 4):
        va, vb = int(ha[i:i + 2], 16), int(hb[i:i + 2], 16)
        out.append(max(0, min(255, int(round(va + (vb - va) * t)))))
    return "#%02x%02x%02x" % tuple(out)


def _field_border(start: str, toward: str, against: Sequence[str], minimum: float = 3.2) -> str:
    """The first colour on the way from *start* to *toward* that reaches *minimum* contrast against every colour in
    *against* (the field's border must stay visible on the page, the card and the zebra band)."""
    colour = start
    for step in range(0, 21):
        colour = _mix(start, toward, step / 20.0)
        if all(contrast_ratio(colour, other) >= minimum for other in against):
            return colour
    return colour


def _derive_surfaces(tk: Dict[str, Any]) -> None:
    """Add ``card``, ``zebra``, ``field``, ``field_border`` and ``focus`` to *tk* (see section 3.9 of the UX plan).

    Dark themes: card = page lightened 15 %, zebra = card lightened 12 %, field = page lightened 40 %. Light themes: the
    card is the theme's panel colour, the zebra a touch darker, the field the theme's white-ish base. The field border is
    mixed from the theme's own border colour towards the text colour until it reaches 3.2:1 against the page, card and
    zebra, so a field is visibly a field on every theme."""
    from qtpy.QtGui import QColor
    bg = QColor(tk["bg"])
    if tk["light"]:
        card = QColor(tk["panel"]).name()
        zebra = QColor(card).darker(104).name()
        field = QColor(tk["base"]).name()
    else:
        card = bg.lighter(115).name()
        zebra = QColor(card).lighter(112).name()
        field = bg.lighter(140).name()
    border = _field_border(tk["border"], tk["text"], (tk["bg"], card, zebra, field))
    tk.update(card=card, zebra=zebra, field=field, field_border=border, focus=tk["accent"],
              card_border=_mix(card, tk["text"], 0.18))
    # Marker colours for the three row states: changed (orange dot) and needs attention (amber text); readable on the card.
    changed, attention = tk["orange"], tk["yellow"]
    for key, colour in (("changed", changed), ("attention", attention)):
        target = colour
        step = 0
        while contrast_ratio(target, card) < 3.0 and step < 12:
            target = _mix(target, tk["text"], 0.12)
            step += 1
        tk[key] = target


def _is_light(hex_colour: str) -> bool:
    from qtpy.QtGui import QColor
    return QColor(hex_colour).lightnessF() > 0.6


def _readable(hex_colour: str, factor: int = 170) -> str:
    from qtpy.QtGui import QColor
    return QColor(hex_colour).darker(factor).name()


def _glyph_colour(fill_hex: str) -> str:
    from qtpy.QtGui import QColor
    c = QColor(fill_hex)
    lum = 0.2126 * c.redF() + 0.7152 * c.greenF() + 0.0722 * c.blueF()
    return "#ffffff" if lum < 0.6 else "#1a1a1a"


def indicator_images(fill_hex: str, size: int = 14) -> Tuple[str, str]:
    """Paths of a tick image and a dash image for check boxes on *fill_hex* (drawn with QPainter into a
    per-user temporary folder). ``("", "")`` when they cannot be produced; the QSS then keeps a plain fill."""
    try:
        from qtpy.QtCore import QPointF, Qt
        from qtpy.QtGui import QColor, QImage, QPainter, QPen
        ink = _glyph_colour(fill_hex)
        uid = os.getuid() if hasattr(os, "getuid") else 0
        folder = os.path.join(tempfile.gettempdir(), "fillet_wizard_icons_%s" % uid)
        os.makedirs(folder, exist_ok=True)
        paths = []
        for kind in ("tick", "dash"):
            path = os.path.join(folder, "%s_%s_%d.png" % (kind, ink.lstrip("#"), size))
            if not os.path.exists(path):
                img = QImage(size, size, QImage.Format.Format_ARGB32)
                img.fill(Qt.GlobalColor.transparent)
                painter = QPainter(img)
                painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
                pen = QPen(QColor(ink))
                pen.setWidthF(max(1.8, size / 7.0))
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
                painter.setPen(pen)
                s = float(size)
                if kind == "tick":
                    painter.drawPolyline([QPointF(s * 0.24, s * 0.53), QPointF(s * 0.43, s * 0.72), QPointF(s * 0.78, s * 0.29)])
                else:
                    painter.drawLine(QPointF(s * 0.25, s * 0.5), QPointF(s * 0.75, s * 0.5))
                painter.end()
                if not img.save(path, "PNG"):
                    return "", ""
            paths.append(path.replace("\\", "/"))
        return paths[0], paths[1]
    except Exception:
        return "", ""


def indicator_qss(tk: Dict[str, Any], with_images: bool = True) -> str:
    """Check box, radio button and item-view indicator contrast fix (explicit border and fill so the
    unchecked box stays visible on every theme)."""
    tick, dash = indicator_images(tk["accent"]) if with_images else ("", "")
    tick_qss = "image: url(%s);" % tick if tick else ""
    dash_qss = "image: url(%s);" % dash if dash else ""
    return """
QCheckBox::indicator, QTreeView::indicator, QTableView::indicator, QListView::indicator {{
    width: 14px; height: 14px; border: 1px solid {border}; border-radius: 2px; background: {base};
}}
QCheckBox::indicator:checked, QTreeView::indicator:checked, QTableView::indicator:checked, QListView::indicator:checked {{
    background: {accent}; border: 1px solid {accent}; {tick}
}}
QCheckBox::indicator:indeterminate, QTreeView::indicator:indeterminate, QTableView::indicator:indeterminate,
QListView::indicator:indeterminate {{
    background: {accent}; border: 1px solid {accent}; {dash}
}}
QCheckBox::indicator:disabled, QTreeView::indicator:disabled, QTableView::indicator:disabled {{
    border: 1px solid {border};
}}
QRadioButton::indicator {{
    width: 14px; height: 14px; border: 1px solid {border}; border-radius: 8px; background: {base};
}}
QRadioButton::indicator:checked {{
    border: 2px solid {accent};
    background: qradialgradient(cx:0.5, cy:0.5, radius:0.5, fx:0.5, fy:0.5,
        stop:0 {accent}, stop:0.55 {accent}, stop:0.6 {base}, stop:1 {base});
}}
""".format(border=tk.get("field_border", tk["border"]), base=tk.get("field", tk["base"]), accent=tk["accent"],
           tick=tick_qss, dash=dash_qss)


def pill_qss(tk: Dict[str, Any]) -> str:
    rules = []
    for status, colour in PILL_COLOURS.items():
        rules.append(
            'QLabel[pill="%s"] { color: %s; border: 1px solid %s; border-radius: %dpx; padding: 0px %dpx; '
            'font-size: %dpx; }' % (status, _readable(colour) if tk.get("light") else colour, colour, tk["radius"],
                                    SPACE_S - 2, tk["font_small"]))
    return "\n".join(rules)


COMBO_MAX_VISIBLE_ITEMS = 8
COMBO_SCROLLBAR_WIDTH = 12


def combo_popup_qss(tk: Dict[str, Any]) -> str:
    """Drop-down popups of every QComboBox under the style sheet: a list that really is limited to
    ``COMBO_MAX_VISIBLE_ITEMS`` rows with a visible, themed vertical scroll bar when there are more items.

    ``combobox-popup: 0`` matters: under the Fusion style the default popup is the 'menu-like' one whose view has
    its scroll bar switched off (only hover scroll arrows), which hid every item past the visible ones. It also
    makes ``maxVisibleItems`` effective. The rules are descendant selectors, so they reach combos created later
    and combos inside item-view delegates / table cells without any per-combo code."""
    w = COMBO_SCROLLBAR_WIDTH
    handle = tk["field_border"]
    return (
        f"QComboBox {{ combobox-popup: 0; qproperty-maxVisibleItems: {COMBO_MAX_VISIBLE_ITEMS}; }}\n"
        f"QComboBox QAbstractItemView QScrollBar:vertical {{ background: {tk['alt']}; width: {w}px; margin: 0px; "
        f"border: none; }}\n"
        f"QComboBox QAbstractItemView QScrollBar::handle:vertical {{ background: {handle}; min-height: 28px; "
        f"border-radius: 4px; margin: 1px; }}\n"
        f"QComboBox QAbstractItemView QScrollBar::handle:vertical:hover {{ background: {tk['accent']}; }}\n"
        "QComboBox QAbstractItemView QScrollBar::add-line:vertical, "
        "QComboBox QAbstractItemView QScrollBar::sub-line:vertical { height: 0px; border: none; background: none; }\n"
        "QComboBox QAbstractItemView QScrollBar::add-page:vertical, "
        "QComboBox QAbstractItemView QScrollBar::sub-page:vertical { background: none; }"
    )


def build_qss(theme: Optional[str] = None, *, with_images: bool = True) -> str:
    """The complete style sheet of the wizard window for *theme*."""
    tk = tokens(theme)
    r = tk["radius"]
    return indicator_qss(tk, with_images) + """
QWizard, QWizardPage {{ background: {bg}; color: {body_text}; }}
QWizardPage QLabel, QWizardPage QCheckBox, QWizardPage QRadioButton, QWizardPage QGroupBox {{ color: {body_text}; }}
QWizardPage QScrollArea {{ background: transparent; border: none; }}
QWidget#pageContent, QWidget#pageFooter {{ background: transparent; }}
QLabel#pageTitle {{ font-size: {font_title}px; font-weight: 600; color: {text}; }}
QLabel#pageSubtitle {{ font-size: {font_body}px; color: {dim}; }}
QLabel[role="dim"] {{ color: {dim}; }}
QLabel[role="error"] {{ color: {error}; }}
QLabel[role="warn"] {{ color: {warning}; }}
QLabel[role="ok"] {{ color: {ok}; }}
QLabel[role="why"] {{ color: {dim}; font-style: italic; }}
QLabel[role="changed"] {{ color: {changed}; font-weight: 600; }}
QLabel[role="rowLabel"] {{ color: {text}; }}
QLabel[role="rowLabelKey"] {{ color: {text}; font-weight: 600; }}
QFrame[settingRow="true"] {{ background: transparent; border: none; }}
SettingGrid {{ background: transparent; border: none; qproperty-zebraColor: {zebra}; }}
QFrame#keyCard {{ background: {card}; border: 1px solid {card_border}; border-radius: 6px; }}
QLineEdit, QComboBox, QAbstractSpinBox {{ background: {field}; color: {body_text}; border: 1px solid {field_border};
    border-radius: {r}px; padding: 3px 6px; selection-background-color: {accent}; selection-color: #ffffff; }}
QLineEdit:hover, QComboBox:hover, QAbstractSpinBox:hover {{ border: 1px solid {text}; }}
QLineEdit:focus, QComboBox:focus, QAbstractSpinBox:focus {{ border: 2px solid {focus}; padding: 2px 5px; }}
QLineEdit:disabled, QComboBox:disabled, QAbstractSpinBox:disabled {{ background: transparent; color: {dim};
    border: 1px dashed {field_border}; }}
QLineEdit:read-only {{ background: {card}; }}
QComboBox QAbstractItemView {{ background: {field}; color: {body_text}; selection-background-color: {accent};
    selection-color: #ffffff; border: 1px solid {field_border}; }}
{combo_popup}
QLabel[role="rowLabel"][changed="true"], QLabel[role="rowLabelKey"][changed="true"] {{ font-weight: 700; }}
QLabel[role="dim"][status="true"] {{ font-style: italic; }}
QToolButton#rowHelp {{ background: transparent; color: {dim}; border: 1px solid {field_border}; border-radius: 9px;
    padding: 0px; font-size: {font_small}px; font-weight: 600; min-width: 18px; max-width: 18px; min-height: 18px; max-height: 18px; }}
QToolButton#rowHelp:hover, QToolButton#rowHelp:focus {{ color: {text}; border: 1px solid {focus}; }}
QLabel[role="cardTitle"] {{ color: {text}; font-weight: 600; }}
QFrame#warningBox {{ background: {warning_bg}; border: 1px solid {warning_border}; border-radius: {r}px; }}
QFrame#warningBox QLabel {{ color: {warning_fg}; background: transparent; }}
QGroupBox#keyBlock {{ border: 2px solid {key}; border-radius: {r}px; margin-top: 14px; padding: {s}px; }}
QGroupBox#keyBlock::title {{ subcontrol-origin: margin; left: {m}px; padding: 0 {xs}px; color: {key}; font-weight: 600; }}
QGroupBox#dbBlock {{ border: 1px solid {databases}; border-radius: {r}px; margin-top: 14px; padding: {s}px; }}
QGroupBox#dbBlock::title {{ subcontrol-origin: margin; left: {m}px; padding: 0 {xs}px; color: {databases}; font-weight: 600; }}
QToolButton#sectionHeader {{ border: none; background: transparent; color: {text}; font-weight: 600; text-align: left;
    padding: {xs}px {s}px; }}
QToolButton#sectionHeader:hover {{ background: {alt}; }}
QToolButton#helpToggle {{ background: palette(highlight); color: palette(highlighted-text); border: 1px solid palette(highlighted-text);
    border-radius: 4px; padding: 3px 8px; font-weight: 600; }}
QToolButton#helpToggle[overlay="true"] {{ border: 3px solid palette(highlighted-text); }}
{pills}
QWidget#stepper {{ background: {bg}; }}
QScrollArea#stepperSteps, QScrollArea#stepperSteps > QWidget > QWidget, QWidget#stepperStepsBody {{ background: transparent; border: none; }}
QPushButton[stepItem="true"] {{ text-align: left; border: none; background: transparent; padding: {xs}px {s}px;
    border-radius: {r}px; color: {body_text}; }}
QPushButton[stepItem="true"]:hover {{ background: {alt}; }}
QPushButton[stepItem="true"][current="true"] {{ background: {accent}; color: #ffffff; font-weight: 600; }}
QPushButton[stepItem="true"][stepState="error"] {{ color: {error}; }}
QPushButton[stepItem="true"][stepState="warning"] {{ color: {warning}; }}
QPushButton[stepItem="true"][stepState="ok"] {{ color: {ok}; }}
QPushButton[stepItem="true"][stepState="unvisited"] {{ color: {dim}; }}
QPushButton[stepItem="true"][current="true"][stepState] {{ color: #ffffff; }}
QFrame#validationBar {{ border: 1px solid {border}; border-radius: {r}px; background: {panel}; }}
QFrame#validationBar QScrollArea, QFrame#validationBar QScrollArea > QWidget > QWidget {{ background: transparent; border: none; }}
QLabel#sideLog {{ color: {dim}; font-size: {font_small}px; }}
QTextBrowser#helpBody {{ background: {panel}; border: 1px solid {border}; border-radius: {r}px; padding: {s}px; }}
QLabel#loadingText {{ color: #ffffff; font-size: 15px; font-weight: 600; }}
QPushButton[linkButton="true"] {{ border: none; background: transparent; color: {link}; text-decoration: underline;
    padding: {xs}px {xs}px; }}
QPushButton[linkButton="true"]:hover {{ color: {text}; }}
QPushButton[primary="true"] {{ background: {accent}; color: #ffffff; font-weight: 600; border: 1px solid {accent};
    border-radius: {r}px; padding: {xs}px {m}px; }}
QPushButton[primary="true"]:disabled {{ background: transparent; color: {dim}; border: 1px solid {border}; }}
QPushButton:disabled, QToolButton:disabled {{ color: {dim}; border: 1px dashed {field_border}; background: transparent; }}
QPlainTextEdit {{ background: {panel}; border: 1px solid {border}; border-radius: {r}px; }}
QLabel[badge="recommended"] {{ background: {accent}; color: #ffffff; font-weight: 600; font-size: {font_small}px;
    border: 1px solid {accent}; border-radius: 9px; padding: 1px {m}px; }}
QLabel[badge="card"] {{ background: transparent; color: {text}; font-size: {font_small}px;
    border: 1px solid {accent}; border-radius: 9px; padding: 1px {m}px; }}
QLabel[badge="card"][changed="true"] {{ color: {changed}; border: 1px solid {changed}; font-weight: 600; }}
QRadioButton[recommended="true"] {{ font-weight: 600; }}
QLineEdit#settingsSearch {{ padding: {xs}px {s}px; }}
QPushButton#stepperReturn {{ text-align: left; border: 1px solid {accent}; border-radius: {r}px; padding: {s}px {m}px;
    background: {panel}; color: {text}; font-weight: 600; }}
QPushButton#stepperReturn:hover {{ background: {alt}; }}
QTableView, QTableWidget {{ gridline-color: {border}; }}
QTableView::item, QTableWidget::item {{ padding: {xs}px {m}px; }}
QHeaderView::section {{ padding: {s}px {m}px; font-weight: 600; }}
""".format(
        r=r, s=SPACE_S, m=SPACE_M, xs=SPACE_XS, pills=pill_qss(tk), combo_popup=combo_popup_qss(tk),
        **{k: tk[k] for k in ("bg", "font_title", "font_body", "font_small", "text", "dim", "error", "warning", "ok", "key", "link",
                              "databases", "alt", "accent", "border", "panel", "body_text", "warning_bg",
                              "warning_fg", "warning_border", "card", "card_border", "zebra", "field", "field_border",
                              "focus", "changed")})


def apply_to(widget: Any, theme: Optional[str] = None) -> str:
    """Install the style sheet and base palette for *theme* on *widget* (not application-wide, so a wizard
    opened inside the main GUI does not restyle the main window). Returns the theme name used."""
    from qtpy.QtGui import QColor, QPalette
    tk = tokens(theme or current_theme_name())
    pal = QPalette()
    for role, key in (
        (QPalette.ColorRole.Window, "window"), (QPalette.ColorRole.WindowText, "body_text"),
        (QPalette.ColorRole.Base, "base"), (QPalette.ColorRole.AlternateBase, "alt"),
        (QPalette.ColorRole.ToolTipBase, "tip"), (QPalette.ColorRole.ToolTipText, "body_text"),
        (QPalette.ColorRole.Text, "body_text"), (QPalette.ColorRole.Button, "button"),
        (QPalette.ColorRole.ButtonText, "body_text"), (QPalette.ColorRole.Highlight, "accent"),
    ):
        pal.setColor(role, QColor(tk[key]))
    # setColor(role, ...) above sets every colour group, so without this a disabled control is drawn exactly like an
    # enabled one. Dim the Disabled group explicitly.
    for role in (QPalette.ColorRole.ButtonText, QPalette.ColorRole.WindowText, QPalette.ColorRole.Text):
        pal.setColor(QPalette.ColorGroup.Disabled, role, QColor(tk["dim"]))
    pal.setColor(QPalette.ColorRole.HighlightedText, QColor("#ffffff"))
    pal.setColor(QPalette.ColorRole.Link, QColor("#4fc3f7"))
    widget.setPalette(pal)
    widget.setStyleSheet(build_qss(tk["theme"]))
    return tk["theme"]


TABLE_ROW_HEIGHT = 34
TABLE_HEADER_HEIGHT = 36


def style_table(view: Any, *, row_height: int = TABLE_ROW_HEIGHT, min_section: int = 90, help_header: bool = False) -> None:
    """The one look of every table in the wizard: roomy rows, padded cells (from the style sheet), a taller header,
    banded rows and a header that is left-aligned like the text below it. Behaviour is not touched.

    With *help_header* the header gets a ``?`` help button and an essential/feature cue band per column
    (see :mod:`widgets.help_header`; the model supplies the text through ``ROLE_HELP`` and ``ROLE_CUE``)."""
    from qtpy.QtCore import Qt
    from qtpy.QtWidgets import QAbstractItemView
    if help_header:
        from .widgets.help_header import install_help_header
        install_help_header(view)
    view.setAlternatingRowColors(True)
    view.verticalHeader().setDefaultSectionSize(row_height)
    view.verticalHeader().setMinimumSectionSize(row_height)
    header = view.horizontalHeader()
    header.setMinimumSectionSize(min_section)
    header.setFixedHeight(TABLE_HEADER_HEIGHT)
    header.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    view.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)


def fit_columns(view: Any, *, stretch_last: bool = True, padding: int = 28, cap: int = 280) -> None:
    """Size each column to its content plus *padding* (at most *cap*, longer text is elided); the last column
    takes any spare width when *stretch_last*."""
    header = view.horizontalHeader()
    view.resizeColumnsToContents()
    for c in range(header.count()):
        header.resizeSection(c, min(cap, max(header.sectionSize(c) + padding, header.minimumSectionSize())))
    header.setStretchLastSection(bool(stretch_last))


def auto_fit_columns(view: Any, *, cap: int = 360, min_width: int = 70, padding: int = 28, stretch_last: bool = False,
                     path_cap: int = 420) -> None:
    """Size every column to the widest of its header (with the help button), its content (first 400 rows) and, for a
    dropdown column, its longest choice plus room for the arrow - so a choice is never cut off. Columns the user dragged
    to a width are left alone. *cap* limits ordinary columns, *path_cap* path columns."""
    from qtpy.QtCore import Qt
    from qtpy.QtGui import QFontMetrics
    header = view.horizontalHeader()
    model = view.model()
    if model is None:
        return
    fm = QFontMetrics(view.font())
    if getattr(view, "_user_sized", None) is None:
        view._user_sized = set()
        view._auto_sizing = False

        def _resized(logical: int, _old: int, _new: int, v: Any = view) -> None:
            m = v.model()
            if not v._auto_sizing and m is not None:
                name = m.headerData(logical, Qt.Orientation.Horizontal, Qt.ItemDataRole.DisplayRole)
                if name is not None:
                    v._user_sized.add(str(name))
        header.sectionResized.connect(_resized)
    user = view._user_sized
    view._auto_sizing = True
    try:
        n_rows = min(model.rowCount(), 400)
        for c in range(model.columnCount()):
            name = model.headerData(c, Qt.Orientation.Horizontal, Qt.ItemDataRole.DisplayRole)
            if str(name) in user:
                continue
            head = fm.horizontalAdvance(str(name or "")) + padding + 28           # 28: the ? button
            width = head
            for r in range(n_rows):
                text = model.data(model.index(r, c), Qt.ItemDataRole.DisplayRole)
                if text:
                    width = max(width, fm.horizontalAdvance(str(text)) + padding)
            choices: Any = ()
            if hasattr(model, "column_choices"):
                try:
                    choices = model.column_choices(c)
                except Exception:
                    choices = ()
            widest = max([fm.horizontalAdvance(str(ch)) for ch in choices] or [0])
            if choices:
                width = max(width, widest + padding + 22)                          # 22: the drop-down arrow
            is_path = hasattr(model, "column_kind") and model.column_kind(c) == "path"
            limit = path_cap if is_path else cap
            if choices:
                limit = max(limit, widest + padding + 22, head)
            header.resizeSection(c, max(min_width, min(limit, width)))
    finally:
        view._auto_sizing = False
    header.setStretchLastSection(bool(stretch_last))


def repolish(widget: Any) -> None:
    """Re-evaluate the style sheet after a dynamic property changed."""
    style = widget.style()
    style.unpolish(widget)
    style.polish(widget)
    widget.update()


def set_property(widget: Any, name: str, value: Any) -> None:
    if widget.property(name) != value:
        widget.setProperty(name, value)
        repolish(widget)


def make_pill(status: str, parent: Any = None, text: Optional[str] = None) -> Any:
    """A small outlined status label for a catalogue status. The text always names the status (not colour alone)."""
    from qtpy.QtWidgets import QLabel
    label = QLabel(text if text is not None else PILL_LABELS.get(status, status), parent)
    label.setProperty("pill", status if status in PILL_COLOURS else "unwired")
    label.setToolTip("Status: %s" % PILL_LABELS.get(status, status))
    from qtpy.QtWidgets import QSizePolicy
    label.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)     # never stretch to the height of its row
    return label


def warning_box(text: str, parent: Any = None) -> Any:
    """An amber warning box (existing Fillet idiom) holding a word-wrapped label."""
    from qtpy.QtWidgets import QFrame, QLabel, QVBoxLayout
    box = QFrame(parent)
    box.setObjectName("warningBox")
    lay = QVBoxLayout(box)
    lay.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
    label = QLabel(text)
    label.setWordWrap(True)
    lay.addWidget(label)
    box.label = label
    return box
