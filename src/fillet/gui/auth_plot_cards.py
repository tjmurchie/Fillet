"""Authenticity PLOT cards (W62, reworked in W67) for the Authentication tab.

One card = a title, a ``?`` help icon, a small settings menu (colour by, density layer, labels, N, layout, dot size,
x axis) and export buttons (PNG / PDF / SVG, white page by default per the export theme).  The Authentication tab shows
exactly two cards ("slots") side by side, each chosen from a drop-down; the same cards also form the optional
scrolling gallery (:class:`AuthPlotStrip`, opened from "More plots...").

Scatter cards are interactive: hovering a dot shows that taxon's C / A / tier tooltip and a click emits
``taxonSelected(taxid)``.  A single tooltip owner (:class:`CanvasTipOwner`) decides what the canvas shows: the dot
tooltip while the pointer is on a dot, the plot-level help only on empty parts of the plot.  All numbers come from
``fillet.auth_plots`` (the spoke / C / A helpers); this module is only the Qt shell.
"""
from __future__ import annotations

import json
from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QObject, Qt, QTimer, Signal, QSettings
from qtpy.QtGui import QCursor
from qtpy.QtWidgets import (QAction, QFileDialog, QFrame, QHBoxLayout, QLabel, QMenu, QScrollArea,
                            QSizePolicy, QToolButton, QToolTip, QVBoxLayout, QWidget)
try:
    from qtpy.QtWidgets import QActionGroup
except ImportError:           # pragma: no cover - older qtpy keeps it in QtGui
    from qtpy.QtGui import QActionGroup

from .. import auth_plots as ap
from .tooltip_manager import hide_text as _hide_text

CARD_W = 440
CARD_H = 210
SLOT_MIN_W = 170
SLOT_MIN_H = 130
HIT_PX = 9.0
DOT_CHOICES = (2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 30, 40)


def hit_test(infos: Sequence[Optional[ap.RenderInfo]], event):
    """(taxid, tooltip) of the point nearest to a matplotlib mouse ``event`` (within HIT_PX pixels), else None."""
    if event is None or event.x is None or event.inaxes is None:
        return None
    best, best_d = None, HIT_PX
    for info in infos:
        if info is None:
            continue
        for layer in info.hover:
            if layer.ax is not event.inaxes or not len(layer.xy):
                continue
            disp = layer.ax.transData.transform(layer.xy)
            d = ((disp[:, 0] - event.x) ** 2 + (disp[:, 1] - event.y) ** 2) ** 0.5
            i = int(d.argmin())
            if d[i] < best_d:
                best, best_d = (layer.taxids[i], layer.tips[i]), d[i]
    return best


def _settings() -> QSettings:
    return QSettings("TackleBox", "Fillet")


def mpl_event_at(canvas, pos) -> SimpleNamespace:
    """A minimal matplotlib-like mouse event (``x``, ``y`` in figure pixels, ``inaxes``) for a Qt widget position
    ``pos`` (a QPoint in the canvas' logical coordinates); lets Qt tooltip events use :func:`hit_test`."""
    try:
        dpr = float(getattr(canvas, "device_pixel_ratio", None) or canvas.devicePixelRatioF())
    except Exception:
        dpr = 1.0
    fig = canvas.figure
    x = pos.x() * dpr
    y = fig.bbox.height - pos.y() * dpr
    inaxes = None
    for ax in fig.axes:
        try:
            if ax.get_visible() and ax.get_window_extent().contains(x, y):
                inaxes = ax
        except Exception:
            continue
    return SimpleNamespace(x=x, y=y, inaxes=inaxes, button=1)


class CanvasTipOwner(QObject):
    """The ONE owner of a plot canvas' tooltip (W67).

    Before, a canvas-wide ``setToolTip`` (plot help) replaced the per-dot tooltip a moment after it appeared.  Now the
    canvas has no widget tooltip at all; this object answers every Qt tooltip event itself: the dot tooltip when the
    pointer is within a few pixels of a dot, the plot-level help only over empty parts of the plot.  ``hit_fn(event)``
    -> (taxid, text) or None; ``help_fn()`` -> text."""

    def __init__(self, canvas, hit_fn, help_fn):
        super().__init__(canvas)
        self.canvas = canvas
        self.hit_fn = hit_fn
        self.help_fn = help_fn
        canvas.setToolTip("")                    # never a widget-level tooltip: this object is the single owner
        canvas.installEventFilter(self)

    def tip_at(self, pos) -> Tuple[str, str]:
        """('dot', text) over a dot, ('help', text) over empty plot area, ('', '') when there is nothing to show."""
        hit = self.hit_fn(mpl_event_at(self.canvas, pos))
        if hit is not None:
            return "dot", hit[1]
        text = self.help_fn()
        return ("help", text) if text else ("", "")

    def eventFilter(self, obj, ev):
        if obj is self.canvas and ev.type() == QEvent.ToolTip:
            _kind, text = self.tip_at(ev.pos())
            if text:
                from .tooltip_manager import show_text as _show_text
                _show_text(ev.globalPos(), text, self.canvas)
            else:
                _hide_text()
            return True                           # consumed: Qt does not also show a widget tooltip
        return False


def plot_help_text(spec: ap.CardSpec, cfg: ap.ViewConfig) -> str:
    """Plot-level help (the card's ``?`` icon and the empty-area tooltip)."""
    lines = [spec.title]
    key = spec.key
    if key == "posterior_reads":
        from ..posterior_zones import zones_text
        lines.append("Posterior probability (y) against the clade read count (x, log scale); dot size follows breadth. "
                     "Dot colours and the dashed lines are the RELIC Posterior spoke's zones (0.80 = 0, 1.00 = 1), drawn at raw posteriors: "
                     + zones_text() + ". The dotted line is the evidence tier's default 0.90 pass mark (a run that sets its own posterior threshold is not reflected here), a rule rather than a colour zone.")
    elif key == "damage_breadth":
        xm = ap.xmetric_for(cfg)
        lines += ["Terminal C→T damage (pooled over the first 5 aligned positions) against " + xm.short + ".",
                  xm.tip,
                  "Base-level breadth and evidence-based coverage differ: breadth is the fraction of bases hit "
                  "(small for a big genome at modest read counts, expectation 1 - e^-depth); the Coverage spoke asks "
                  "whether the reads are spread as random placement predicts and are not stacked.",
                  "Dot colour is the zone of the taxon's RELIC Damage spoke, the same value and colour as its Damage wedge in the "
                  "spider chart (grey = Damage spoke not judged or N/A, for example a library without damage). The dashed and "
                  "dotted horizontal lines are RAW terminal C→T rates (2%, 5%, 10%), not zones, so a dot can sit above a raw line "
                  "and still have a different zone colour.",
                  "Zones describe where a point falls; they are not a verdict that the DNA is ancient."]
    elif spec.group == "Profiles":
        lines.append("Every taxon of the file, one panel per kingdom.")
    elif key in ("heatstrip", "radars"):
        lines.append("The top taxa by reads, all seven spokes plus C and A, in the spider chart's colours.")
    else:
        lines.append("Each dot is a taxon (or one sample of the selected node); axes are spider-chart values from 0 to 1.")
    lines.append("Hover a dot for its numbers; click a dot to select that taxon.")
    return "\n\n".join(lines)


class AuthPlotCard(QFrame):
    taxonSelected = Signal(str)
    configChanged = Signal(str)

    def __init__(self, spec: ap.CardSpec, cfg: ap.ViewConfig, parent=None, slot: bool = False):
        super().__init__(parent)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        self.spec = spec
        self.cfg = cfg
        self.slot = slot                         # a main-area slot: expands, points arrive ready-filtered
        self.click_enabled = True
        self._points: List[ap.AuthPoint] = []
        self._highlight: List[str] = []
        self._info: Optional[ap.RenderInfo] = None
        self._rings: List[object] = []
        self._dirty = True
        self.setObjectName(f"authcard_{spec.key}")
        self.setFrameShape(QFrame.StyledPanel)
        if slot:
            self.setMinimumSize(SLOT_MIN_W, SLOT_MIN_H)
            self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        else:
            self.setFixedWidth(CARD_W)
            self.setMinimumHeight(SLOT_MIN_H)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 3, 4, 3)
        lay.setSpacing(2)
        head = QHBoxLayout()
        head.setSpacing(3)
        self._title = QLabel(spec.title)
        self._title.setStyleSheet("font-weight: bold; font-size: 8pt;")
        self._title.setToolTip(f"{spec.family} plot: {spec.title}")
        head.addWidget(self._title, 1)
        self._btn_help = QToolButton()
        self._btn_help.setText("?")
        self._btn_help.setAutoRaise(True)
        self._btn_help.setToolTip(plot_help_text(spec, cfg))
        head.addWidget(self._btn_help)
        self._btn_set = QToolButton()
        self._btn_set.setText("⚙")
        self._btn_set.setToolTip("Plot settings for this plot (colour, labels, dot size, x axis)")
        self._btn_set.setPopupMode(QToolButton.InstantPopup)
        self._btn_set.setMenu(self._build_settings_menu())
        head.addWidget(self._btn_set)
        self._btn_exp = QToolButton()
        self._btn_exp.setText("⤓")
        self._btn_exp.setToolTip("Export this plot (PNG / PDF / SVG; white page unless the Export theme says dark)")
        self._btn_exp.setPopupMode(QToolButton.InstantPopup)
        m = QMenu(self._btn_exp)
        for fmt in ("png", "pdf", "svg"):
            a = m.addAction(f"Export {fmt.upper()}...")
            a.triggered.connect(lambda _c=False, f=fmt: self._export_dialog(f))
        self._btn_exp.setMenu(m)
        head.addWidget(self._btn_exp)
        lay.addLayout(head)
        style = ap.gui_style()
        self._fig = ap.new_figure(CARD_W / 100.0, 3.0, style)
        self._canvas = FigureCanvasQTAgg(self._fig)
        self._canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self._canvas.mpl_connect("motion_notify_event", self._on_motion)
        self._canvas.mpl_connect("button_press_event", self._on_press)
        self.tip_owner = CanvasTipOwner(self._canvas, self._hit, lambda: plot_help_text(self.spec, self.cfg))
        lay.addWidget(self._canvas, 1)
        self._resize_timer = QTimer(self)
        self._resize_timer.setSingleShot(True)
        self._resize_timer.setInterval(180)
        self._resize_timer.timeout.connect(self.render)
        self._canvas.mpl_connect("resize_event", lambda _e: self._resize_timer.start())

    # ── spec / settings menu ─────────────────────────────────────────────────
    def set_spec(self, spec: ap.CardSpec) -> None:
        """Show a different plot in this card (the two main slots)."""
        if spec.key == self.spec.key:
            return
        self.spec = spec
        self.setObjectName(f"authcard_{spec.key}")
        self._title.setText(spec.title)
        self._title.setToolTip(f"{spec.family} plot: {spec.title}")
        self._sync_menu()
        self._dirty = True

    def _sync_menu(self) -> None:
        self._btn_set.setMenu(self._build_settings_menu())
        self._btn_help.setToolTip(plot_help_text(self.spec, self.cfg))

    def _build_settings_menu(self) -> QMenu:
        menu = QMenu(self)
        uses = self.spec.uses
        self._actions: Dict[str, List[QAction]] = {}

        def group(title: str, attr: str, choices, tips: Optional[Dict] = None):
            sub = menu.addMenu(title)
            grp = QActionGroup(sub)
            grp.setExclusive(True)
            acts = []
            for value, label in choices:
                a = QAction(label, sub, checkable=True)
                a.setChecked(getattr(self.cfg, attr) == value)
                if tips and tips.get(value):
                    a.setToolTip(tips[value])
                a.triggered.connect(lambda _c=False, at=attr, v=value: self._set(at, v))
                grp.addAction(a)
                sub.addAction(a)
                acts.append(a)
            self._actions[attr] = acts

        if "color_by" in uses:
            group("Colour by", "color_by", ap.COLOR_BY)
        if "x_metric" in uses:
            group("X axis (coverage measure)", "x_metric", tuple((k, x.label) for k, x in ap.XMETRICS.items()),
                  {k: x.tip for k, x in ap.XMETRICS.items()})
        if "post_scale" in uses:
            group("Posterior axis", "posterior_scale", ap.POSTERIOR_SCALES, {
                "linear": "Posterior from 0.78 to 1.03 on a linear axis.",
                "log_error": "1 - posterior on an inverted log axis: spreads out the 0.99-1.00 band where most taxa sit. "
                             "Zone edges and the tier pass mark are converted; posterior 1.000 is drawn at error 1e-4."})
        if "density" in uses:
            group("Density layer", "density", ap.DENSITY)
        if "layout" in uses:
            group("Layout", "layout", (("panels", "One panel per kingdom"), ("colour", "One panel, colour = kingdom")))
        if "label_k" in uses:
            group("Labels (largest taxa)", "label_k", tuple((k, str(k) if k else "none") for k in (0, 3, 5, 8, 12, 20)))
        if "n" in uses:
            group("Taxa shown (top N)", "n", tuple((k, str(k)) for k in (6, 12, 20, 30, 50)))
        if "dots" in uses:
            sizes = tuple(DOT_CHOICES)
            if int(self.cfg.dot_size) not in sizes:
                sizes = tuple(sorted(set(sizes) | {int(self.cfg.dot_size)}))
            group("Dot size (pt)", "dot_size", tuple((k, str(k)) for k in sizes))
            group("Size by", "dot_mode", (("reads", "Reads (varies; breadth on posterior plot)"), ("fixed", "Fixed size")))
        return menu

    def _set(self, attr: str, value) -> None:
        setattr(self.cfg, attr, value)
        self.configChanged.emit(self.spec.key)
        if attr == "x_metric":
            self._btn_help.setToolTip(plot_help_text(self.spec, self.cfg))
        self.render()

    def set_dots(self, size: int, mode: Optional[str] = None) -> None:
        """Global dot-size control: set this card's dot size (and mode) and redraw."""
        self.cfg.dot_size = int(max(2, min(40, size)))
        if mode in ("reads", "fixed"):
            self.cfg.dot_mode = mode
        if "dots" in self.spec.uses:
            self._sync_menu()
            self.render()

    def set_shared(self, base: ap.ViewConfig) -> None:
        """Adopt the filters that are shared by every card (view mode, clade, rank, min reads, N for non-top cards)."""
        for k in ("mode", "clade", "rank", "min_reads"):
            setattr(self.cfg, k, getattr(base, k))
        if "n" not in self.spec.uses:
            self.cfg.n = base.n
        self._dirty = True

    # ── data / drawing ───────────────────────────────────────────────────────
    def set_points(self, points: Sequence[ap.AuthPoint], highlight: Sequence[str] = ()) -> None:
        self._points = list(points)
        self._highlight = [str(h) for h in highlight]
        self._dirty = True

    def _plot_points(self) -> List[ap.AuthPoint]:
        return list(self._points) if self.slot else ap.filter_for_cards(self._points, self.cfg)

    def render(self) -> None:
        self._dirty = False
        self._rings = []
        style = ap.gui_style()
        w = max(120, self._canvas.width())
        h = max(100, self._canvas.height())
        self._fig.set_size_inches(w / self._fig.dpi, h / self._fig.dpi, forward=False)
        try:
            import dataclasses
            rcfg = dataclasses.replace(self.cfg, show_title=False)     # the card header already names the plot
            self._info = self.spec.render(self._fig, self._plot_points(), rcfg, style, tuple(self._highlight))
        except Exception as exc:          # never let one card break the tab
            self._fig.clear()
            self._fig.text(0.5, 0.5, f"plot unavailable: {exc}", ha="center", va="center", color=style.dim, fontsize=7)
            self._info = ap.RenderInfo()
        self._canvas.draw_idle()

    def set_highlight(self, taxids: Sequence[str]) -> None:
        """Move the selection ring without re-rendering the card."""
        self._highlight = [str(t) for t in taxids]
        info = self._info
        if info is None or self._dirty:
            return
        for art in self._rings:
            try:
                art.remove()
            except Exception:
                pass
        self._rings = []
        hl = set(self._highlight)
        style = ap.gui_style()
        for layer in info.hover:
            idx = [i for i, t in enumerate(layer.taxids) if t in hl]
            if idx:
                self._rings.append(layer.ax.scatter(layer.xy[idx, 0], layer.xy[idx, 1], s=110, facecolors="none",
                                                    edgecolors=style.fg, linewidths=1.4, zorder=7))
        self._canvas.draw_idle()

    # ── interaction ──────────────────────────────────────────────────────────
    @property
    def info(self) -> Optional[ap.RenderInfo]:
        return self._info

    @property
    def canvas(self):
        return self._canvas

    @property
    def figure(self):
        return self._fig

    def _hit(self, event):
        return hit_test([self._info], event)

    def _on_motion(self, event) -> None:
        hit = self._hit(event)
        if hit is None:
            _hide_text()
            self._canvas.setCursor(QCursor(Qt.ArrowCursor))
            return
        self._canvas.setCursor(QCursor(Qt.PointingHandCursor if self.click_enabled else Qt.ArrowCursor))
        from .tooltip_manager import show_text as _show_text
        _show_text(QCursor.pos(), hit[1] + ("\n(click to select this taxon)" if self.click_enabled else ""),
                   self._canvas)

    def _on_press(self, event) -> None:
        if getattr(event, "button", 1) != 1 or not self.click_enabled:
            return
        hit = self._hit(event)
        if hit is not None:
            self.taxonSelected.emit(hit[0])

    # ── export ───────────────────────────────────────────────────────────────
    def export_to(self, path: str, theme: Optional[str] = None) -> str:
        """Re-render this card on a throw-away figure in the export theme (white by default) and save it.  PDF/SVG keep
        real text (Type 42 / <text>) and no raster.  The dot size / x-metric settings of the card apply."""
        import os
        from ..export_theme import get_export_theme, normalise_theme, rc_for
        from ..figure_export import apply_vector_defaults
        import matplotlib.pyplot as plt
        apply_vector_defaults()
        theme = normalise_theme(theme or get_export_theme())
        style = ap.export_style(theme)
        import dataclasses
        fig = ap.new_figure(7.0, 5.0, style, dpi=100)
        ecfg = dataclasses.replace(self.cfg, show_title=True)
        with plt.rc_context(rc_for(theme)):
            self.spec.render(fig, self._plot_points(), ecfg, style, tuple(self._highlight))
            ext = os.path.splitext(path)[1].lower().lstrip(".") or "png"
            fig.savefig(path, format=ext, dpi=200, facecolor=style.fig_bg)
        return path

    def _export_dialog(self, fmt: str) -> None:
        path, _f = QFileDialog.getSaveFileName(self, f"Export {self.spec.title}", f"{self.spec.key}.{fmt}",
                                               f"{fmt.upper()} (*.{fmt})")
        if path:
            self.export_to(path)


class AuthPlotStrip(QScrollArea):
    """Horizontally scrollable gallery of :class:`AuthPlotCard` (the "More plots..." window)."""

    taxonSelected = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setFrameShape(QFrame.NoFrame)
        inner = QWidget()
        self._row = QHBoxLayout(inner)
        self._row.setContentsMargins(4, 2, 4, 2)
        self._row.setSpacing(6)
        self.setWidget(inner)
        self.cards: List[AuthPlotCard] = []
        saved = {}
        try:
            saved = json.loads(str(_settings().value("auth/card_cfg", "{}") or "{}"))
        except Exception:
            saved = {}
        for spec in ap.CARDS:
            cfg = ap.ViewConfig.from_dict(saved.get(spec.key))
            if spec.key not in saved:
                cfg.color_by = "tier" if spec.family != "Profile" else "kingdom"
                cfg.label_k = 5
                cfg.n = 12
            card = AuthPlotCard(spec, cfg)
            card.taxonSelected.connect(self.taxonSelected)
            card.configChanged.connect(lambda _k: self._save())
            self.cards.append(card)
            self._row.addWidget(card)
        self._row.addStretch(1)
        self._queue: List[AuthPlotCard] = []
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self._render_next)
        self._scroll_timer = QTimer(self)
        self._scroll_timer.setSingleShot(True)
        self._scroll_timer.setInterval(120)
        self._scroll_timer.timeout.connect(self.render_all)
        self.horizontalScrollBar().valueChanged.connect(self._on_scrolled)

    def _save(self) -> None:
        try:
            s = _settings()
            s.setValue("auth/card_cfg", json.dumps({c.spec.key: c.cfg.to_dict() for c in self.cards}))
        except Exception:
            pass

    def set_data(self, points: Sequence[ap.AuthPoint], highlight: Sequence[str], base: ap.ViewConfig) -> None:
        for c in self.cards:
            c.set_shared(base)
            c.set_points(points, highlight)
        self.render_all()

    def set_dots(self, size: int, mode: Optional[str] = None) -> None:
        for c in self.cards:
            c.set_dots(size, mode)
        self._save()

    def _is_visible(self, c: "AuthPlotCard") -> bool:
        """Card overlaps the scrolled viewport horizontally (cards far to the right render when scrolled to)."""
        bar = self.horizontalScrollBar()
        left = bar.value()
        right = left + max(self.viewport().width(), CARD_W)
        g = c.geometry()
        return g.right() >= left and g.left() <= right

    def render_all(self) -> None:
        """Render the VISIBLE dirty cards one event-loop turn at a time so the GUI never freezes; the others render
        when they are scrolled into view."""
        self._queue = list(self.cards)
        self._timer.start(0)

    def _render_next(self) -> None:
        while self._queue:
            c = self._queue.pop(0)
            if c._dirty and self._is_visible(c):
                c.render()
                self._timer.start(0)
                return

    def _fit_card_height(self) -> None:
        """Cards follow the viewport height (W67): never clipped at the bottom, no vertical scrolling."""
        h = max(SLOT_MIN_H, self.viewport().height() - 6)
        for c in self.cards:
            if c.height() != h:
                c.setFixedHeight(h)

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self._fit_card_height()
        self._on_scrolled()

    def _on_scrolled(self, _v: int = 0) -> None:
        if any(c._dirty for c in self.cards):
            self._scroll_timer.start()

    def set_highlight(self, taxids: Sequence[str]) -> None:
        for c in self.cards:
            c.set_highlight(taxids)

    def refresh_theme(self) -> None:
        for c in self.cards:
            c._dirty = True
        self.render_all()

    def export_all(self, folder: str, fmt: str = "pdf") -> List[str]:
        import os
        out = []
        for c in self.cards:
            out.append(c.export_to(os.path.join(folder, f"{c.spec.key}.{fmt}")))
        return out
