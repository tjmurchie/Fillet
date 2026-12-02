"""Fillet Colours dialog — full colour customisation for GUI and charts.

Opens via Colours... button in the main toolbar.  All changes are applied
live to the running application.  Settings are persisted in QSettings under
the key-space "colours/".

Architecture:
  • Left sidebar: category list
  • Right area: rows of (label + swatch button) — click swatch opens QColorDialog
  • QColorDialog is shown with DontUseNativeDialog so the Qt-native picker is
    always available (wheel, HSV/RGB sliders, hex input, alpha channel).
  • Changes are applied immediately (live preview via apply_theme machinery).
  • "Reset Category" restores defaults for the visible category only.
  • "Reset All" restores all colour settings to the active theme defaults.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from qtpy.QtWidgets import (
    QDialog, QHBoxLayout, QVBoxLayout, QLabel, QPushButton,
    QListWidget, QListWidgetItem, QWidget, QScrollArea,
    QDialogButtonBox, QFrame, QSplitter,
    QColorDialog, QComboBox,
)
from qtpy.QtCore import Qt, QSettings, Signal
from qtpy.QtGui import QColor, QPixmap, QIcon, QPainter, QPen


# ── Color categories and keys ──────────────────────────────────────────────────

# Each entry: (key, label, tooltip)
_GUI_COLORS: List[Tuple[str, str, str]] = [
    ("C_BG",      "Background",        "Main window and panel background colour"),
    ("C_PANEL",   "Panel",             "Secondary panel / sidebar background colour"),
    ("C_BORDER",  "Border",            "Divider lines, borders, and separators"),
    ("C_TEXT",    "Text",              "Primary text colour"),
    ("C_DIM",     "Dim text",          "Secondary / subdued text colour"),
    ("qt_high",   "Highlight",         "Selection highlight / active button colour"),
    ("qt_btn",    "Button",            "Button and input-field background colour"),
    ("qt_tip",    "Tooltip background","Background colour for tooltips"),
]

_TREE_COLORS: List[Tuple[str, str, str]] = [
    ("C_TREE_BG",   "Tree background", "Background of the phylogenetic tree panel"),
    ("C_TREE_TEXT", "Tree text",       "Node label text colour in the tree"),
    ("C_TREE_DIM",  "Tree dim",        "Subdued / secondary text in the tree panel"),
]

_TIER_COLORS: List[Tuple[str, str, str]] = [
    ("tier_1", "Tier 1 — High confidence",  "Highest authenticity; DNA damage + unique mapping"),
    ("tier_2", "Tier 2 — Good",             "Strong evidence, minor caveats"),
    ("tier_3", "Tier 3 — Moderate",         "Moderate evidence; some ambiguity"),
    ("tier_4", "Tier 4 — Low",              "Weak evidence; treat with caution"),
    ("tier_5", "Tier 5 — Minimal",          "Minimal evidence; likely contaminant"),
    ("tier_6", "Tier 6 — Flagged",          "Explicitly flagged / blank-enriched (scheme c6)"),
    ("tier_0", "Tier 0 — Flagged (older files)", "Flagged in files made with the c5 / legacy tier schemes"),
]

_CHART_COLORS: List[Tuple[str, str, str]] = [
    ("chart_bg",       "Chart background",  "Figure / axes background colour in charts"),
    ("chart_axes_bg",  "Axes area",         "Axes inner background colour"),
    ("chart_edge",     "Axes edge",         "Axes spines and tick colour"),
    ("chart_grid",     "Grid lines",        "Chart grid line colour"),
    ("chart_text",     "Chart text",        "Axis labels, titles, tick labels"),
]

_SAMPLE_PALETTE_KEYS = [f"sample_{i}" for i in range(12)]
_SAMPLE_PALETTE_LABELS = [
    ("sample_0",  "Sample 1",  "Colour for the first sample"),
    ("sample_1",  "Sample 2",  "Colour for the second sample"),
    ("sample_2",  "Sample 3",  ""),
    ("sample_3",  "Sample 4",  ""),
    ("sample_4",  "Sample 5",  ""),
    ("sample_5",  "Sample 6",  ""),
    ("sample_6",  "Sample 7",  ""),
    ("sample_7",  "Sample 8",  ""),
    ("sample_8",  "Sample 9",  ""),
    ("sample_9",  "Sample 10", ""),
    ("sample_10", "Sample 11", ""),
    ("sample_11", "Sample 12", ""),
]

_CATEGORIES = [
    ("GUI Colors",     _GUI_COLORS),
    ("Tree Colors",    _TREE_COLORS),
    ("Chart Style",    _CHART_COLORS),
    ("Sample Palette", _SAMPLE_PALETTE_LABELS),
    ("Tier Colors",    _TIER_COLORS),
]


# ── Default values (drawn from module-level singletons on first open) ──────────

def _current_defaults() -> Dict[str, str]:
    """Read current QColor singletons and return a hex dict."""
    try:
        from fillet.gui.main_window import (
            C_BG, C_PANEL, C_BORDER, C_TEXT, C_DIM,
            C_TREE_BG, C_TREE_TEXT, C_TREE_DIM,
            SAMPLE_PALETTE, THEMES, DEFAULT_THEME,
        )
        # Read active theme qt_high / qt_btn / qt_tip from settings
        s = QSettings("TackleBox", "Fillet")
        theme_name = s.value("colours/base_theme", s.value("display/theme", DEFAULT_THEME))
        t = THEMES.get(theme_name, THEMES[DEFAULT_THEME])

        out: Dict[str, str] = {
            "C_BG":      C_BG.name(),
            "C_PANEL":   C_PANEL.name(),
            "C_BORDER":  C_BORDER.name(),
            "C_TEXT":    C_TEXT.name(),
            "C_DIM":     C_DIM.name(),
            "qt_high":   t["qt_high"],
            "qt_btn":    t["qt_btn"],
            "qt_tip":    t["qt_tip"],
            "C_TREE_BG":   C_TREE_BG.name(),
            "C_TREE_TEXT": C_TREE_TEXT.name(),
            "C_TREE_DIM":  C_TREE_DIM.name(),
        }
        for i, c in enumerate(SAMPLE_PALETTE):
            out[f"sample_{i}"] = c.name()
    except Exception:
        out = {}

    # Tree tier defaults
    from fillet import tier_symbols as _ts   # defaults = the tier symbol palette (tree fill == symbol)
    _tier_defaults = {
        "tier_1": _ts.fill_colour(1).lower(),
        "tier_2": _ts.fill_colour(2).lower(),
        "tier_3": _ts.fill_colour(3).lower(),
        "tier_4": _ts.fill_colour(4).lower(),
        "tier_5": _ts.fill_colour(5).lower(),
        "tier_0": _ts.FLAG_RED.lower(),
        "tier_6": _ts.FLAG_RED.lower(),
    }
    out.update(_tier_defaults)

    # Chart style defaults (from _DARK_STYLE in analysis_panel)
    out.update({
        "chart_bg":      "#0d1220",
        "chart_axes_bg": "#131a28",
        "chart_edge":    "#2c3a4a",
        "chart_grid":    "#2c3a4a",
        "chart_text":    "#e6edf3",
    })

    return out


# The pre-1.1 per-tier node colours (green/blue/amber/orange/slate/red). Every "OK" in the Colours dialog used to
# persist ALL colours, so an upgraded install silently kept painting tree nodes with these while the legend and
# badges moved to the unified T1-T6 symbol palette (tier_symbols.py). A saved value equal to one of these is stale
# and is dropped on load (a deliberately customised colour is kept).
_LEGACY_TIER_COLOURS: Dict[str, str] = {
    "tier_1": "#50b840", "tier_2": "#3498e0", "tier_3": "#c8a010", "tier_4": "#e08028",
    "tier_5": "#7890a0", "tier_0": "#e03838", "tier_6": "#e03838",
}


def _load_saved() -> Dict[str, str]:
    """Load persisted custom colours from QSettings (keys under 'colours/')."""
    s = QSettings("TackleBox", "Fillet")
    saved: Dict[str, str] = {}
    s.beginGroup("colours")
    stale: List[str] = []
    for k in s.childKeys():
        v = s.value(k)
        if isinstance(v, str) and v.startswith("#"):
            if k in _LEGACY_TIER_COLOURS and v.lower() == _LEGACY_TIER_COLOURS[k]:
                stale.append(k)     # a pre-unification default that an earlier Colours > OK persisted
                continue
            saved[k] = v
    for k in stale:
        s.remove(k)                 # migrate: the tier symbol palette (tier_symbols.py) is the default again
    s.endGroup()
    return saved


def _save_colours(colours: Dict[str, str]) -> None:
    s = QSettings("TackleBox", "Fillet")
    s.beginGroup("colours")
    for k, v in colours.items():
        s.setValue(k, v)
    s.endGroup()


# ── Swatch button ─────────────────────────────────────────────────────────────

class _SwatchButton(QPushButton):
    """Coloured square button; click opens QColorDialog."""

    colorChanged = Signal(str, str)  # key, new_hex

    def __init__(self, key: str, hex_color: str, label: str, tooltip: str = "") -> None:
        super().__init__()
        self._key = key
        self._hex = hex_color
        self.setFixedSize(32, 24)
        if tooltip:
            self.setToolTip(tooltip)
        self._update_icon()
        self.clicked.connect(self._pick)

    def set_hex(self, hex_color: str) -> None:
        self._hex = hex_color
        self._update_icon()

    def get_hex(self) -> str:
        return self._hex

    def _update_icon(self) -> None:
        pm = QPixmap(28, 20)
        pm.fill(QColor(self._hex))
        p = QPainter(pm)
        p.setPen(QPen(QColor("#ffffff40"), 1))
        p.drawRect(0, 0, 27, 19)
        p.end()
        self.setIcon(QIcon(pm))
        self.setIconSize(pm.size())
        self.setText("")

    def _pick(self) -> None:
        initial = QColor(self._hex)
        dlg = QColorDialog(initial, self)
        dlg.setOptions(
            QColorDialog.ShowAlphaChannel
            | QColorDialog.DontUseNativeDialog
        )
        dlg.setWindowTitle(f"Choose colour — {self._key}")
        if dlg.exec() == QColorDialog.Accepted:
            c = dlg.selectedColor()
            if c.isValid():
                self._hex = c.name()
                self._update_icon()
                self.colorChanged.emit(self._key, self._hex)


# ── Single color row ──────────────────────────────────────────────────────────

class _ColorRow(QWidget):
    colorChanged = Signal(str, str)  # key, new_hex

    def __init__(self, key: str, label: str, hex_color: str, tooltip: str = "") -> None:
        super().__init__()
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(8)

        self._swatch = _SwatchButton(key, hex_color, label, tooltip)
        self._swatch.colorChanged.connect(self.colorChanged)
        lay.addWidget(self._swatch)

        lbl = QLabel(label)
        lbl.setMinimumWidth(160)
        if tooltip:
            lbl.setToolTip(tooltip)
        lay.addWidget(lbl, 1)

        self._hex_lbl = QLabel(hex_color)
        self._hex_lbl.setStyleSheet("color: #7890a0; font-family: monospace; font-size: 11px;")
        self._hex_lbl.setMinimumWidth(70)
        lay.addWidget(self._hex_lbl)

        self._swatch.colorChanged.connect(lambda k, h: self._hex_lbl.setText(h))

    def set_hex(self, hex_color: str) -> None:
        self._swatch.set_hex(hex_color)
        self._hex_lbl.setText(hex_color)

    def get_hex(self) -> str:
        return self._swatch.get_hex()


# ── Category page ─────────────────────────────────────────────────────────────

class _CategoryPage(QScrollArea):
    """Scrollable list of color rows for one category."""

    colorChanged = Signal(str, str)  # key, new_hex

    def __init__(
        self,
        entries: List[Tuple[str, str, str]],
        current: Dict[str, str],
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.NoFrame)

        inner = QWidget()
        lay = QVBoxLayout(inner)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.setSpacing(2)

        self._rows: Dict[str, _ColorRow] = {}
        for key, label, tooltip in entries:
            hex_c = current.get(key, "#888888")
            row = _ColorRow(key, label, hex_c, tooltip)
            row.colorChanged.connect(self.colorChanged)
            lay.addWidget(row)
            self._rows[key] = row

        lay.addStretch()
        self.setWidget(inner)

    def set_colors(self, colors: Dict[str, str]) -> None:
        for key, row in self._rows.items():
            if key in colors:
                row.set_hex(colors[key])

    def get_colors(self) -> Dict[str, str]:
        return {k: r.get_hex() for k, r in self._rows.items()}


# ── Main dialog ───────────────────────────────────────────────────────────────

class ColoursDialog(QDialog):
    """Comprehensive colour customisation dialog.

    Signals
    -------
    applied : emitted whenever any colour changes and is applied live
    """

    applied = Signal()

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Colours — Customise Fillet Appearance")
        self.setMinimumSize(620, 520)
        self.resize(700, 580)

        self._defaults = _current_defaults()
        saved = _load_saved()
        self._current: Dict[str, str] = {**self._defaults, **saved}
        self._original = dict(self._current)  # for Cancel rollback

        self._build_ui()
        self._populate()

    def _build_ui(self) -> None:
        root = QVBoxLayout(self)
        root.setContentsMargins(8, 8, 8, 8)
        root.setSpacing(6)

        # Title
        title = QLabel("Colour Customisation")
        tf = title.font()
        tf.setPointSize(13)
        tf.setBold(True)
        title.setFont(tf)
        root.addWidget(title)

        desc = QLabel(
            "Click any colour swatch to open the full colour picker (wheel, HSV/RGB sliders, "
            "hex input, alpha). Changes are applied live immediately."
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #7890a0; font-size: 11px;")
        root.addWidget(desc)

        # Preset Theme row
        preset_row = QHBoxLayout()
        preset_lbl = QLabel("Preset Theme:")
        preset_lbl.setToolTip("Apply a full colour theme preset — you can then tweak individual colours")
        preset_row.addWidget(preset_lbl)
        self._theme_combo = QComboBox()
        self._theme_combo.setToolTip(
            "Load a preset colour theme.  All category colours update immediately.\n"
            "You can then adjust individual swatches as needed."
        )
        self._theme_combo.addItem("— pick a preset —", None)
        try:
            from fillet.gui.main_window import THEMES
            for theme_name in THEMES:
                self._theme_combo.addItem(theme_name, theme_name)
        except Exception:
            pass
        self._theme_combo.currentIndexChanged.connect(self._on_theme_preset)
        preset_row.addWidget(self._theme_combo, 1)
        root.addLayout(preset_row)

        # Splitter: left category list | right color rows
        splitter = QSplitter(Qt.Horizontal)
        root.addWidget(splitter, 1)

        # Left: category list
        cat_w = QWidget()
        cat_w.setMaximumWidth(160)
        cat_lay = QVBoxLayout(cat_w)
        cat_lay.setContentsMargins(0, 0, 0, 0)
        cat_lay.setSpacing(2)

        cat_lbl = QLabel("Category")
        f = cat_lbl.font(); f.setBold(True); cat_lbl.setFont(f)
        cat_lay.addWidget(cat_lbl)

        self._cat_list = QListWidget()
        self._cat_list.setFrameShape(QFrame.NoFrame)
        for cat_name, _ in _CATEGORIES:
            item = QListWidgetItem(cat_name)
            self._cat_list.addItem(item)
        self._cat_list.currentRowChanged.connect(self._on_cat_changed)
        cat_lay.addWidget(self._cat_list, 1)

        splitter.addWidget(cat_w)

        # Right: stacked pages per category
        self._pages: List[_CategoryPage] = []
        right_w = QWidget()
        self._right_lay = QVBoxLayout(right_w)
        self._right_lay.setContentsMargins(0, 0, 0, 0)
        self._right_lay.setSpacing(0)

        for cat_name, entries in _CATEGORIES:
            page = _CategoryPage(entries, self._current)
            page.colorChanged.connect(self._on_color_changed)
            self._right_lay.addWidget(page)
            page.hide()
            self._pages.append(page)

        splitter.addWidget(right_w)
        splitter.setSizes([155, 520])

        # Buttons row
        btn_row = QHBoxLayout()
        btn_row.setSpacing(8)

        self._reset_cat_btn = QPushButton("Reset Category")
        self._reset_cat_btn.setToolTip("Reset the currently visible category to theme defaults")
        self._reset_cat_btn.clicked.connect(self._reset_category)
        btn_row.addWidget(self._reset_cat_btn)

        btn_reset_all = QPushButton("Reset All")
        btn_reset_all.setToolTip("Reset all colour settings to the current theme defaults")
        btn_reset_all.clicked.connect(self._reset_all)
        btn_row.addWidget(btn_reset_all)

        btn_row.addStretch()

        self._buttons = QDialogButtonBox(
            QDialogButtonBox.Ok | QDialogButtonBox.Cancel
        )
        self._buttons.accepted.connect(self._on_ok)
        self._buttons.rejected.connect(self._on_cancel)
        btn_row.addWidget(self._buttons)

        root.addLayout(btn_row)

    def _populate(self) -> None:
        self._cat_list.setCurrentRow(0)

    def _on_theme_preset(self, _index: int) -> None:
        """Apply a full THEMES preset to all colour swatches."""
        theme_name = self._theme_combo.currentData()
        if not theme_name:
            return
        try:
            from fillet.gui.main_window import THEMES
            t = THEMES.get(theme_name, {})
            # Map theme keys → internal colour keys
            mapping = {
                "C_BG": "C_BG", "C_PANEL": "C_PANEL", "C_BORDER": "C_BORDER",
                "C_TEXT": "C_TEXT", "C_DIM": "C_DIM",
                "qt_high": "qt_high", "qt_btn": "qt_btn", "qt_tip": "qt_tip",
            }
            for src, dst in mapping.items():
                if src in t:
                    self._current[dst] = t[src]
            # Tree colours default to main theme values when not separately set
            self._current["C_TREE_BG"]   = t.get("C_BG",    self._current.get("C_TREE_BG", "#0d1220"))
            self._current["C_TREE_TEXT"] = t.get("C_TEXT",  self._current.get("C_TREE_TEXT", "#e6edf3"))
            self._current["C_TREE_DIM"]  = t.get("C_DIM",   self._current.get("C_TREE_DIM", "#7890a0"))

            # Save as the active base theme in QSettings too
            s = QSettings("TackleBox", "Fillet")
            s.setValue("colours/base_theme", theme_name)
            s.setValue("display/theme", theme_name)

            # Refresh all swatches
            for page in self._pages:
                page.set_colors(self._current)
            self._apply_live()

            # Reset combo to placeholder so user can pick again
            self._theme_combo.blockSignals(True)
            self._theme_combo.setCurrentIndex(0)
            self._theme_combo.blockSignals(False)
        except Exception:
            pass

    def _on_cat_changed(self, row: int) -> None:
        for i, page in enumerate(self._pages):
            if i == row:
                page.show()
            else:
                page.hide()

    def _on_color_changed(self, key: str, hex_color: str) -> None:
        self._current[key] = hex_color
        self._apply_live()

    def _apply_live(self) -> None:
        """Push current colour dict to all live singletons and refresh the app."""
        try:
            _apply_custom_colours(self._current)
            self.applied.emit()
        except Exception:
            pass

    def _reset_category(self) -> None:
        row = self._cat_list.currentRow()
        if row < 0 or row >= len(self._pages):
            return
        page = self._pages[row]
        cat_keys = {k for k, _, _ in _CATEGORIES[row][1]}
        restored = {k: self._defaults[k] for k in cat_keys if k in self._defaults}
        self._current.update(restored)
        page.set_colors(restored)
        self._apply_live()

    def _reset_all(self) -> None:
        self._current = dict(self._defaults)
        for page in self._pages:
            page.set_colors(self._current)
        self._apply_live()

    def _on_ok(self) -> None:
        _save_colours(self._current)
        self._apply_live()
        self.accept()

    def _on_cancel(self) -> None:
        # Rollback live changes
        self._current = dict(self._original)
        self._apply_live()
        self.reject()

    def get_chart_style(self) -> Dict[str, str]:
        """Return the current chart matplotlib style dict."""
        return {
            "chart_bg":      self._current.get("chart_bg",      "#0d1220"),
            "chart_axes_bg": self._current.get("chart_axes_bg", "#131a28"),
            "chart_edge":    self._current.get("chart_edge",    "#2c3a4a"),
            "chart_grid":    self._current.get("chart_grid",    "#2c3a4a"),
            "chart_text":    self._current.get("chart_text",    "#e6edf3"),
        }


# ── Live application logic ────────────────────────────────────────────────────

def alternate_base_for(base_hex: str, text_hex: str, amount: float = 0.07) -> QColor:
    """Alternating-row colour for a custom Base/Text pair: Base nudged ``amount`` of the way toward Text, so it
    is always a subtle step in the theme's own direction (darker-than-text rows on dark, tinted on light)."""
    b, t = QColor(base_hex), QColor(text_hex)
    mix = lambda x, y: int(round(x + (y - x) * amount))
    return QColor(mix(b.red(), t.red()), mix(b.green(), t.green()), mix(b.blue(), t.blue()))


def _apply_custom_colours(colours: Dict[str, str]) -> None:
    """Apply a colour dict to all live singletons and update the Qt palette."""
    try:
        import fillet.gui.main_window as mw
        _set_if_present = lambda attr, key: (
            getattr(mw, attr).setNamedColor(colours[key])
            if key in colours else None
        )
        _set_if_present("C_BG",         "C_BG")
        _set_if_present("C_PANEL",       "C_PANEL")
        _set_if_present("C_BORDER",      "C_BORDER")
        _set_if_present("C_TEXT",        "C_TEXT")
        _set_if_present("C_DIM",         "C_DIM")
        _set_if_present("C_TREE_BG",     "C_TREE_BG")
        _set_if_present("C_TREE_TEXT",   "C_TREE_TEXT")
        _set_if_present("C_TREE_DIM",    "C_TREE_DIM")

        # Sample palette
        for i, c in enumerate(mw.SAMPLE_PALETTE):
            k = f"sample_{i}"
            if k in colours:
                c.setNamedColor(colours[k])

        # Tier colors in tree_graphics
        try:
            import fillet.gui.tree_graphics as tg
            tier_map = {
                "tier_1": 1, "tier_2": 2, "tier_3": 3,
                "tier_4": 4, "tier_5": 5, "tier_0": 0, "tier_6": 6,
            }
            for key, idx in tier_map.items():
                if key in colours and idx in tg._AUTH_TIER_COLORS:
                    tg._AUTH_TIER_COLORS[idx].setNamedColor(colours[key])
        except (AttributeError, KeyError) as exc:
            print(f"[colours_dialog] failed to apply tier colours: {exc!r}")

        # Update Qt application palette with qt_high, qt_btn, qt_tip, qt_text
        from qtpy.QtWidgets import QApplication
        from qtpy.QtGui import QPalette
        app = QApplication.instance()
        if app:
            pal = app.palette()
            def _update(role, key):
                if key in colours:
                    pal.setColor(role, QColor(colours[key]))
            _update(QPalette.Highlight,     "qt_high")
            _update(QPalette.Button,        "qt_btn")
            _update(QPalette.Mid,           "qt_btn")
            _update(QPalette.ToolTipBase,   "qt_tip")
            _update(QPalette.Base,          "C_BG")
            _update(QPalette.Window,        "C_PANEL")
            _update(QPalette.WindowText,    "C_TEXT")
            _update(QPalette.Text,          "C_TEXT")
            _update(QPalette.ButtonText,    "C_TEXT")
            _update(QPalette.ToolTipText,   "C_TEXT")
            # W55: AlternateBase was never touched here, so after Base/Text were overridden it kept the
            # PREVIOUS theme's value (a near-white from "Light Classic") -> white alternating rows with pale
            # text in every table/tree.  Derive it from the colours that were just applied.
            if "qt_alt" in colours:
                pal.setColor(QPalette.AlternateBase, QColor(colours["qt_alt"]))
            elif "C_BG" in colours and "C_TEXT" in colours:
                pal.setColor(QPalette.AlternateBase, alternate_base_for(colours["C_BG"], colours["C_TEXT"]))
            app.setPalette(pal)

    except Exception:
        pass


def load_and_apply_saved_colours() -> None:
    """Called at startup to restore any previously saved custom colours."""
    saved = _load_saved()
    if saved:
        defaults = _current_defaults()
        _apply_custom_colours({**defaults, **saved})


def get_chart_rcparams() -> Dict[str, object]:
    """Return matplotlib rcParams dict incorporating any saved chart colour overrides."""
    saved = _load_saved()
    return {
        "figure.facecolor": saved.get("chart_bg",      "#0d1220"),
        "axes.facecolor":   saved.get("chart_axes_bg", "#131a28"),
        "axes.edgecolor":   saved.get("chart_edge",    "#2c3a4a"),
        "axes.labelcolor":  saved.get("chart_text",    "#e6edf3"),
        "axes.titlecolor":  saved.get("chart_text",    "#e6edf3"),
        "xtick.color":      saved.get("chart_text",    "#e6edf3"),
        "ytick.color":      saved.get("chart_text",    "#e6edf3"),
        "text.color":       saved.get("chart_text",    "#e6edf3"),
        "grid.color":       saved.get("chart_grid",    "#2c3a4a"),
        "grid.linewidth":   0.5,
        "figure.dpi":       96,
    }
