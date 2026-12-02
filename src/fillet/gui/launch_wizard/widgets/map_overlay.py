"""On-map overlays of :class:`~.site_map.SiteMap`: a legend with settable colours, a dynamic scale bar, a north arrow and
the word-wrapped name of the plausibility search area.

Everything is painted by the map itself (no child widgets), so none of it takes mouse events away from panning and placing
dots, and a ``grab()`` of the map includes it. Only a left click on the legend (swatch, header or reset row) or on the scale
bar (km/mi toggle) is consumed.

Projection: the map is equirectangular (plate carree), ``scale`` screen pixels per degree on both axes. The ground distance of
one screen pixel along a parallel is therefore ``111.195 km * cos(lat) / scale`` at the latitude of the view centre (the
scale bar is exact on that parallel and stretches towards the poles, as in any such map).
"""
from __future__ import annotations

import math
import weakref
from typing import Any, Dict, List, Optional, Tuple

from qtpy.QtCore import QPointF, QRectF, QSettings, Qt
from qtpy.QtGui import QColor, QFont, QPainter, QPen, QPolygonF
from qtpy.QtWidgets import QColorDialog

from fillet.wizard import regionshapes as rs

KM_PER_DEG = 111.195                  # mean Earth radius 6371 km
KM_PER_MILE = 1.609344
KM_PER_FOOT = 0.0003048
SCALE_MIN_PX = 80
SCALE_MAX_PX = 160
SCALE_UNITS_KEY = "launch_wizard/map_scale_units"
COLOUR_KEY = "launch_wizard/map_colours"

LABEL_MIN_WIDTH = 220                 # the search-area note never gets narrower than this, however small the region
LABEL_MAX_WIDTH = 340
OVERLAY_MARGIN = 8

#: legend rows: key, label, tooltip (<= 200 characters each)
LEGEND_ITEMS: Tuple[Tuple[str, str, str], ...] = (
    ("region", "Ecological plausibility search area",
     "Colour of the search area (outline, fill and handles). Click the swatch to change it."),
    ("site", "Sites / samples",
     "Colour of the sample dots and site discs. Click the swatch to change it."),
    ("selected", "Selected sample",
     "Colour of the highlighted sample. Click the swatch to change it."),
)
LEGEND_KEYS = tuple(k for k, _l, _t in LEGEND_ITEMS)

#: defaults per theme kind; chosen to differ from each other and from the land/ocean/graticule greys of the map
DEFAULT_COLOURS: Dict[str, Dict[str, str]] = {
    "light": {"region": "#e07b00", "site": "#5b3fd1", "selected": "#d81b7c"},
    "dark": {"region": "#ffa726", "site": "#9f8cff", "selected": "#ff5fb0"},
}

LEGEND_TIP = "Map legend. Click a swatch to choose its colour (kept between sessions); Reset colours restores the defaults; the header folds it."
SCALE_TIP = ("Scale bar: ground distance along the parallel at the view centre (the map stretches towards the poles). "
             "Click to switch between kilometres and miles.")
NORTH_TIP = "North is up: the map is always drawn north-up."

_INSTANCES: "weakref.WeakSet[Any]" = weakref.WeakSet()


# ---------------------------------------------------------------------------------------------------- pure helpers

def km_per_pixel(lat: float, scale: float) -> float:
    """Ground kilometres of one screen pixel along the parallel *lat* at *scale* pixels per degree."""
    return KM_PER_DEG * max(math.cos(math.radians(max(-89.0, min(89.0, lat)))), 0.02) / max(scale, 1e-9)


def _nice_below(x: float) -> float:
    """The largest 1/2/5 x 10^n not above *x* (x > 0)."""
    n = math.floor(math.log10(x))
    for m in (5, 2, 1):
        v = m * 10.0 ** n
        if v <= x * (1 + 1e-9):
            return v
    return 10.0 ** n


def _nice_above(v: float) -> float:
    n = math.floor(math.log10(v) + 1e-9)
    for m in (1, 2, 5, 10):
        w = m * 10.0 ** n
        if w > v * (1 + 1e-9):
            return w
    return 10.0 ** (n + 1)


def nice_scale(kmpp: float, miles: bool = False, min_px: int = SCALE_MIN_PX, max_px: int = SCALE_MAX_PX) -> Tuple[float, str, float]:
    """``(value, unit, bar_px)`` of the scale bar for *kmpp* km per pixel: a 1, 2 or 5 x 10^n length whose bar is about
    *min_px* to *max_px* wide. Units: km (m below 1 km) or mi (ft below 1 mi)."""
    big, small = (("mi", KM_PER_MILE), ("ft", KM_PER_FOOT)) if miles else (("km", 1.0), ("m", 0.001))
    kmpp = max(kmpp, 1e-12)
    max_km = max_px * kmpp
    unit, unit_km = big if max_km >= big[1] else small
    value = _nice_below(max_km / unit_km)
    px = value * unit_km / kmpp
    if px < min_px:                                   # the 2 -> 5 gap: take the next length up (never above 2.5 x max)
        nxt = _nice_above(value)
        if nxt * unit_km / kmpp <= max_px * 1.3:
            value, px = nxt, nxt * unit_km / kmpp
    return value, unit, px


def format_scale(value: float, unit: str) -> str:
    if value >= 1000:
        return "{:,} {}".format(int(round(value)), unit)
    return ("%d %s" % (int(round(value)), unit)) if value >= 1 else ("%g %s" % (value, unit))


def default_colour(key: str, dark: bool) -> QColor:
    return QColor(DEFAULT_COLOURS["dark" if dark else "light"][key])


def wrap_lines(fm: Any, text: str, width_px: int) -> List[str]:
    """Greedy word wrap of *text* into lines no wider than *width_px* (a single longer word keeps its own line)."""
    lines: List[str] = []
    cur = ""
    for word in text.split():
        trial = word if not cur else cur + " " + word
        if cur and fm.horizontalAdvance(trial) > width_px:
            lines.append(cur)
            cur = word
        else:
            cur = trial
    if cur:
        lines.append(cur)
    return lines


# ---------------------------------------------------------------------------------------------------- the mixin

class OverlayMixin:
    """Legend, scale bar, north arrow and search-area note of ``SiteMap`` (the signal ``overlayColoursChanged`` is declared
    on ``SiteMap`` itself)."""

    # ------------------------------------------------------------------ state
    def _overlay_init(self) -> None:
        self._colour_overrides: Dict[str, str] = {}
        self._legend_open = True
        self._miles = False
        self._overlay_down: Optional[str] = None
        _INSTANCES.add(self)
        self.load_overlay_settings()

    def load_overlay_settings(self) -> None:
        s = QSettings("TackleBox", "Fillet")
        self._colour_overrides = {}
        for key in LEGEND_KEYS:
            v = s.value("%s/%s" % (COLOUR_KEY, key))
            if v is not None and QColor(str(v)).isValid():
                self._colour_overrides[key] = QColor(str(v)).name()
        self._miles = str(s.value(SCALE_UNITS_KEY, "km")).lower() == "mi"

    # ------------------------------------------------------------------ colours
    def _is_dark(self) -> bool:
        from fillet.gui.launch_wizard import style
        theme = self._theme or getattr(self.window(), "theme", None) or style.current_theme_name()
        return QColor(style.tokens(theme)["base"]).lightness() < 128

    def overlay_colour(self, key: str) -> QColor:
        """The colour in use for ``region``, ``site`` or ``selected`` (the user's choice, else the theme default)."""
        if key not in LEGEND_KEYS:
            raise ValueError("unknown legend colour %r; choose from %s" % (key, ", ".join(LEGEND_KEYS)))
        if key in self._colour_overrides:
            return QColor(self._colour_overrides[key])
        return default_colour(key, self._is_dark())

    def overlay_colour_is_custom(self, key: str) -> bool:
        return key in self._colour_overrides

    def set_overlay_colour(self, key: str, colour: Any, persist: bool = True) -> bool:
        """Set one legend colour live (and remember it); returns False for an invalid colour."""
        if key not in LEGEND_KEYS:
            raise ValueError("unknown legend colour %r; choose from %s" % (key, ", ".join(LEGEND_KEYS)))
        q = QColor(colour)
        if not q.isValid():
            return False
        q.setAlpha(255)
        self._colour_overrides[key] = q.name()
        if persist:
            QSettings("TackleBox", "Fillet").setValue("%s/%s" % (COLOUR_KEY, key), q.name())
        self._overlay_colours_changed()
        return True

    def reset_overlay_colours(self) -> None:
        """Back to the theme defaults (the saved choices are removed)."""
        self._colour_overrides = {}
        s = QSettings("TackleBox", "Fillet")
        for key in LEGEND_KEYS:
            s.remove("%s/%s" % (COLOUR_KEY, key))
        self._overlay_colours_changed()

    def _overlay_colours_changed(self) -> None:
        for inst in list(_INSTANCES):
            if inst is not self:
                try:
                    inst._colour_overrides = dict(self._colour_overrides)
                    inst.update()
                except RuntimeError:        # the Python wrapper outlived its deleted C++ widget
                    _INSTANCES.discard(inst)
        self.overlayColoursChanged.emit()
        self.update()

    def choose_overlay_colour(self, key: str) -> bool:
        """Open the colour dialog for one legend entry and apply the choice live; False when it was cancelled."""
        label = next(l for k, l, _t in LEGEND_ITEMS if k == key)
        picked = QColorDialog.getColor(self.overlay_colour(key), self, "Colour: %s" % label)
        if picked is None or not picked.isValid():
            return False
        return self.set_overlay_colour(key, picked)

    # ------------------------------------------------------------------ scale
    def km_per_pixel(self) -> float:
        return km_per_pixel(self._clat, self._scale)

    def scale_units(self) -> str:
        return "mi" if self._miles else "km"

    def set_scale_units(self, units: str, persist: bool = True) -> None:
        self._miles = str(units).lower() == "mi"
        if persist:
            QSettings("TackleBox", "Fillet").setValue(SCALE_UNITS_KEY, "mi" if self._miles else "km")
        self.update()

    def scale_bar(self) -> Tuple[float, str, float]:
        """``(value, unit, bar_px)`` currently drawn."""
        return nice_scale(self.km_per_pixel(), self._miles)

    def scale_bar_text(self) -> str:
        v, u, _px = self.scale_bar()
        return format_scale(v, u)

    # ------------------------------------------------------------------ geometry
    def _overlay_font(self, p: Optional[QPainter] = None, bold: bool = False) -> QFont:
        from fillet.gui.launch_wizard import style
        f = QFont(self.font())
        f.setPixelSize(style.FONT_SMALL)
        f.setBold(bold)
        return f

    def _scale_rect(self) -> QRectF:
        from qtpy.QtGui import QFontMetrics
        fm = QFontMetrics(self._overlay_font())
        _v, _u, px = self.scale_bar()
        w = max(px, fm.horizontalAdvance(self.scale_bar_text())) + 16
        h = fm.height() + 24
        return QRectF(OVERLAY_MARGIN, self.height() - OVERLAY_MARGIN - h, w, h)

    def _legend_geometry(self) -> Dict[str, Any]:
        """Rectangles of the legend: ``plate``, ``header``, per-key ``swatch`` and ``row`` rectangles, ``reset``."""
        from qtpy.QtGui import QFontMetrics
        fm = QFontMetrics(self._overlay_font())
        row_h = max(18, fm.height() + 4)
        sw = 22
        label_w = max(fm.horizontalAdvance(l) for _k, l, _t in LEGEND_ITEMS)
        width = max(sw + 8 + label_w + 16, fm.horizontalAdvance("Reset colours") + 16, 120)
        n = len(LEGEND_ITEMS)
        body = (n * row_h + row_h + 6) if self._legend_open else 0
        height = row_h + 6 + body
        scale = self._scale_rect()
        x, y = OVERLAY_MARGIN, scale.top() - 6 - height
        plate = QRectF(x, y, width, height)
        out: Dict[str, Any] = {"plate": plate, "header": QRectF(x, y, width, row_h + 6), "swatch": {}, "row": {}, "reset": None}
        if self._legend_open:
            yy = y + row_h + 6
            for key, _l, _t in LEGEND_ITEMS:
                out["row"][key] = QRectF(x, yy, width, row_h)
                out["swatch"][key] = QRectF(x + 8, yy + (row_h - 12) / 2.0, sw, 12)
                yy += row_h
            out["reset"] = QRectF(x, yy + 2, width, row_h)
        return out

    def _north_rect(self) -> QRectF:
        """Top-right is taken by the zoom buttons and the Layers panel, so the arrow sits at the bottom right, above the
        'Detail' line."""
        w, h = 34.0, 46.0
        return QRectF(self.width() - OVERLAY_MARGIN - w, self.height() - 36 - h, w, h)

    def overlay_rects(self) -> Dict[str, QRectF]:
        """Plates of the overlays (to keep other labels off them): ``legend``, ``scale``, ``north``."""
        return {"legend": self._legend_geometry()["plate"], "scale": self._scale_rect(), "north": self._north_rect()}

    def reserved_rects(self) -> List[QRectF]:
        """Everything a label should stay out of: the overlays, the zoom/Layers buttons and the open Layers panel."""
        w = self.width()
        out = list(self.overlay_rects().values()) + [QRectF(w - 90, 0, 90, 136)]
        panel = getattr(self, "_layer_panel", None)
        if panel is not None and not panel.isHidden():
            out.append(QRectF(panel.geometry()))
        return out

    # ------------------------------------------------------------------ hit tests and mouse
    def overlay_hit(self, pos: QPointF) -> Optional[str]:
        """What is under *pos*: ``legend-header``, ``legend-reset``, ``legend-swatch:<key>``, ``legend-row:<key>``,
        ``legend`` (plate), ``scale``, ``north`` or None."""
        g = self._legend_geometry()
        if g["plate"].contains(pos):
            if g["header"].contains(pos):
                return "legend-header"
            if g["reset"] is not None and g["reset"].contains(pos):
                return "legend-reset"
            for key, r in g["swatch"].items():
                if r.adjusted(-3, -3, 3, 3).contains(pos):
                    return "legend-swatch:" + key
            for key, r in g["row"].items():
                if r.contains(pos):
                    return "legend-row:" + key
            return "legend"
        if self._scale_rect().contains(pos):
            return "scale"
        if self._north_rect().contains(pos):
            return "north"
        return None

    def overlay_tooltip_at(self, pos: QPointF) -> str:
        hit = self.overlay_hit(pos)
        if hit is None:
            return ""
        if hit.startswith("legend-swatch:") or hit.startswith("legend-row:"):
            key = hit.split(":", 1)[1]
            return next(t for k, _l, t in LEGEND_ITEMS if k == key)
        if hit == "legend-reset":
            return "Put the three legend colours back to the theme defaults."
        if hit.startswith("legend"):
            return LEGEND_TIP
        return SCALE_TIP if hit == "scale" else NORTH_TIP

    def _overlay_press(self, pos: QPointF, event: Any) -> bool:
        if event.button() != Qt.MouseButton.LeftButton:
            return False
        hit = self.overlay_hit(pos)
        if hit is None or hit == "north":
            return False
        self._overlay_down = hit
        return True

    def _overlay_release(self, pos: QPointF) -> bool:
        down, self._overlay_down = self._overlay_down, None
        if down is None:
            return False
        if self.overlay_hit(pos) != down:
            return True
        self.overlay_activate(down)
        return True

    def overlay_activate(self, hit: str) -> None:
        """What a click on *hit* does (also used by the tests)."""
        if hit == "legend-header":
            self._legend_open = not self._legend_open
            self.update()
        elif hit == "legend-reset":
            self.reset_overlay_colours()
        elif hit == "scale":
            self.set_scale_units("km" if self._miles else "mi")
        elif hit.startswith("legend-swatch:"):
            self.choose_overlay_colour(hit.split(":", 1)[1])

    def legend_open(self) -> bool:
        return self._legend_open

    def set_legend_open(self, on: bool) -> None:
        self._legend_open = bool(on)
        self.update()

    # ------------------------------------------------------------------ painting
    def _plate(self, p: QPainter, c: Dict[str, QColor], rect: QRectF, alpha: int = 215) -> None:
        bg = QColor(c["ocean"])
        bg.setAlpha(alpha)
        edge = QColor(c["text"])
        edge.setAlpha(70)
        p.setPen(QPen(edge, 1))
        p.setBrush(bg)
        p.drawRoundedRect(rect, 4, 4)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_overlays(self, p: QPainter, c: Dict[str, QColor]) -> None:
        p.save()
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        self._paint_legend(p, c)
        self._paint_scale_bar(p, c)
        self._paint_north_arrow(p, c)
        p.restore()

    def _paint_legend(self, p: QPainter, c: Dict[str, QColor]) -> None:
        g = self._legend_geometry()
        self._plate(p, c, g["plate"])
        p.setFont(self._overlay_font(bold=True))
        p.setPen(c["text"])
        head = g["header"]
        p.drawText(head.adjusted(8, 0, -8, 0), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), "Legend")
        mark = QPointF(head.right() - 14, head.center().y())
        tri = [QPointF(mark.x() - 4, mark.y() + 2), QPointF(mark.x() + 4, mark.y() + 2), QPointF(mark.x(), mark.y() - 3)] if self._legend_open \
            else [QPointF(mark.x() - 4, mark.y() - 2), QPointF(mark.x() + 4, mark.y() - 2), QPointF(mark.x(), mark.y() + 3)]
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(c["text"])
        p.drawPolygon(QPolygonF(tri))
        p.setBrush(Qt.BrushStyle.NoBrush)
        if not self._legend_open:
            return
        p.setFont(self._overlay_font())
        for key, label, _t in LEGEND_ITEMS:
            sw = g["swatch"][key]
            col = self.overlay_colour(key)
            self._paint_swatch(p, c, key, sw, col)
            p.setPen(c["text"])
            row = g["row"][key]
            p.drawText(QRectF(sw.right() + 8, row.top(), row.right() - sw.right() - 12, row.height()),
                       int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), label)
        reset = g["reset"]
        p.setPen(QColor(c["label"]))
        f = self._overlay_font()
        f.setUnderline(True)
        p.setFont(f)
        p.drawText(reset.adjusted(8, 0, -8, 0), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), "Reset colours")

    def _paint_swatch(self, p: QPainter, c: Dict[str, QColor], key: str, r: QRectF, col: QColor) -> None:
        if key == "region":
            fill = QColor(col)
            fill.setAlpha(60)
            p.setBrush(fill)
            p.setPen(QPen(col, 2.0, Qt.PenStyle.DashLine))
            p.drawRect(r.adjusted(1, 1, -1, -1))
        elif key == "site":
            p.setBrush(col)
            p.setPen(QPen(c["ocean"], 1.5))
            p.drawEllipse(r.center(), 5.0, 5.0)
        else:
            p.setBrush(col)
            p.setPen(QPen(QColor("#ffffff"), 2.0))
            p.drawEllipse(r.center(), 6.0, 6.0)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_scale_bar(self, p: QPainter, c: Dict[str, QColor]) -> None:
        rect = self._scale_rect()
        self._plate(p, c, rect)
        _v, _u, px = self.scale_bar()
        p.setFont(self._overlay_font(bold=True))
        p.setPen(c["text"])
        p.drawText(QRectF(rect.left(), rect.top() + 3, rect.width(), rect.height() - 20),
                   int(Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter), self.scale_bar_text())
        x0 = rect.left() + (rect.width() - px) / 2.0
        y = rect.bottom() - 8
        pen = QPen(c["text"], 2.0)
        pen.setCapStyle(Qt.PenCapStyle.FlatCap)
        p.setPen(pen)
        p.drawLine(QPointF(x0, y), QPointF(x0 + px, y))
        p.drawLine(QPointF(x0, y - 5), QPointF(x0, y + 1))
        p.drawLine(QPointF(x0 + px, y - 5), QPointF(x0 + px, y + 1))
        p.drawLine(QPointF(x0 + px / 2.0, y - 3), QPointF(x0 + px / 2.0, y + 1))

    def _paint_north_arrow(self, p: QPainter, c: Dict[str, QColor]) -> None:
        r = self._north_rect()
        self._plate(p, c, r)
        cx = r.center().x()
        top, bottom = r.top() + 16, r.bottom() - 6
        mid = top + (bottom - top) * 0.62
        half = 7.0
        p.setPen(QPen(c["text"], 1.3))
        p.setBrush(c["text"])
        p.drawPolygon(QPolygonF([QPointF(cx, top), QPointF(cx + half, bottom), QPointF(cx, mid)]))      # filled right half
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawPolygon(QPolygonF([QPointF(cx, top), QPointF(cx, mid), QPointF(cx - half, bottom)]))      # outlined left half
        p.setFont(self._overlay_font(bold=True))
        p.setPen(c["text"])
        p.drawText(QRectF(r.left(), r.top() + 1, r.width(), 14), int(Qt.AlignmentFlag.AlignCenter), "N")

    # ------------------------------------------------------------------ search-area note
    def region_label_lines(self, width_px: int = LABEL_MIN_WIDTH) -> List[str]:
        from qtpy.QtGui import QFontMetrics
        return wrap_lines(QFontMetrics(self._overlay_font(bold=True)), rs.REGION_LABEL, int(width_px) - 14)

    def _region_pixel_rect(self) -> Optional[QRectF]:
        """Screen rectangle of the label box (first visible world copy), clipped to the view; None when it is off screen."""
        box = self._label_box()
        if box is None:
            return None
        view = QRectF(0, 0, self.width(), self.height())
        east = box[2] if box[2] >= box[0] else box[2] + 360.0
        best: Optional[QRectF] = None
        for offset in self._offsets():
            a = self.lonlat_to_widget(box[0] + offset, box[3])
            b = self.lonlat_to_widget(east + offset, box[1])
            full = QRectF(a, b).normalized()
            if full.intersects(view):
                best = full if best is None else best
        return best

    def region_label_rect(self) -> Optional[QRectF]:
        """Where the search-area note is drawn (None when the region is off screen): inside the region when the note fits,
        else above, below or beside it; always fully inside the view and off the overlays."""
        from qtpy.QtGui import QFontMetrics
        full = self._region_pixel_rect()
        if full is None:
            return None
        view = QRectF(0, 0, self.width(), self.height())
        fm = QFontMetrics(self._overlay_font(bold=True))
        w = int(max(LABEL_MIN_WIDTH, min(LABEL_MAX_WIDTH, full.width() - 12, view.width() - 24)))
        lines = self.region_label_lines(w)
        h = len(lines) * fm.height() + 8
        w = min(w, int(view.width()) - 8)
        vis = full.intersected(view)
        reserved = self.reserved_rects()
        gap = 4.0
        cands = [
            QRectF(vis.left() + gap, vis.top() + gap, w, h),                      # inside, top left
            QRectF(vis.left() + gap, vis.bottom() - gap - h, w, h),               # inside, bottom left
            QRectF(full.left(), full.top() - gap - h, w, h),                      # above
            QRectF(full.left(), full.bottom() + gap, w, h),                       # below
            QRectF(full.right() + gap, full.top(), w, h),                         # beside, right
            QRectF(full.left() - gap - w, full.top(), w, h),                      # beside, left
        ]
        inside_ok = full.width() >= w + 2 * gap and full.height() >= h + 2 * gap
        for i, cand in enumerate(cands):
            if i < 2 and not inside_ok:
                continue
            if view.adjusted(2, 2, -2, -2).contains(cand) and not any(cand.intersects(r) for r in reserved):
                return cand
        # nothing is free: the first candidate that is inside the view, else the top-left one pushed into the view
        for cand in cands:
            if view.adjusted(2, 2, -2, -2).contains(cand):
                return cand
        r = cands[2] if not inside_ok else cands[0]
        x = max(2.0, min(r.left(), view.width() - w - 2))
        y = max(2.0, min(r.top(), view.height() - h - 2))
        return QRectF(x, y, w, h)

    def _paint_region_label(self, p: QPainter, c: Dict[str, QColor]) -> None:
        rect = self.region_label_rect()
        if rect is None:
            return
        p.save()
        p.setFont(self._overlay_font(bold=True))
        bg = QColor(c["ocean"])
        bg.setAlpha(228)
        p.setPen(QPen(c["region"], 1.4))
        p.setBrush(bg)
        p.drawRoundedRect(rect, 4, 4)
        p.setPen(c["text"])
        p.drawText(rect.adjusted(7, 4, -7, -4), int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop),
                   "\n".join(self.region_label_lines(int(rect.width()))))
        p.restore()
