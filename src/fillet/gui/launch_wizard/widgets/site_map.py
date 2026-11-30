"""Offline world map for choosing a site: pan, zoom, draw a bounding box or click a point.

Adapted from PalaeoSCOPE's ``gui/map_view.py`` (TackleBox, AGPL-3.0-or-later, the same licence as this project), reduced
to what placing a site needs and rewritten as a plain ``QWidget`` that paints itself: Natural Earth land (bundled, no
network), a graticule that thins out with the zoom, a draw-rectangle mode, a click-to-set-point mode, the search circle
and the nested search boxes of the site.

Interaction: the mouse wheel zooms about the pointer, a drag pans (right or middle button always pans; the left button
pans in "pan" mode), the left button draws a rectangle in "bbox" mode and sets a point in "point" mode. The arrow keys
pan, ``+``/``-`` zoom and ``Home`` shows the world. The three small buttons in the corner zoom and fit.

Signals: ``bboxChanged(min_lon, min_lat, max_lon, max_lat)``, ``pointChanged(lat, lon)`` and ``hovered(lat, lon)``.
Setters (``set_bbox``, ``set_point``, ``set_radius_km``, ``set_tier_boxes``, ``set_site``) push values back without
emitting. Colours come from the wizard's style tokens, so the map follows the light or dark theme.

Layers: the "Layers" button in the corner opens a panel of check boxes for land, political boundaries, WWF ecoregions,
shaded elevation and bathymetry, and capitals and major cities (data adapted from PalaeoSCOPE's map, bundled under
``src/fillet/data/map``). ``set_layer(name, on)``, ``layers()`` and ``set_layers(mapping)`` drive them from code and
``layersChanged(dict)`` reports changes. Land and countries are on by default. Everything is pre-projected into cached
paths or a cached image, city labels only appear above a zoom threshold and never overlap, and hovering shows the
country, ecoregion or city under the pointer.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QPointF, QRectF, QSettings, Qt, Signal
from qtpy.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen, QPolygonF
from qtpy.QtWidgets import QCheckBox, QFrame, QToolButton, QToolTip, QVBoxLayout, QWidget

from fillet.gui.launch_wizard import style
from fillet.wizard import sitemap_data as md

BBox = Tuple[float, float, float, float]

MODE_PAN = "pan"
MODE_BBOX = "bbox"
MODE_POINT = "point"
MODES = (MODE_PAN, MODE_BBOX, MODE_POINT)

MIN_SCALE = 0.8             # screen pixels per degree: about the whole world in a 290 px wide widget
MAX_SCALE = 900.0           # about a tenth of a kilometre per pixel
ZOOM_STEP = 1.25
CLICK_SLOP_PX = 4
MIN_DRAW_PX = 4
LAND_ALPHA = 0.55

_LAND_PATH: Optional[QPainterPath] = None


def _land_path() -> QPainterPath:
    """All land rings as one path in (lon, lat) units, built once per process."""
    global _LAND_PATH
    if _LAND_PATH is None:
        path = QPainterPath()
        for ring in md.load_land_rings():
            if len(ring) < 3:
                continue
            path.addPolygon(QPolygonF([QPointF(lon, lat) for lon, lat in ring]))
            path.closeSubpath()
        _LAND_PATH = path
    return _LAND_PATH


SETTINGS_KEY = "launch_wizard/map_layers"
HOVER_PLACE_PX = 8.0

_COUNTRY_PATH: Optional[QPainterPath] = None
_ECO_PATHS: Optional[Dict[str, QPainterPath]] = None
_ELEV_IMAGE: Optional[QImage] = None
_ELEV_TRIED = False


def _regions_path(regions: Sequence[md.Region]) -> QPainterPath:
    """Every ring of *regions* (holes included, even-odd fill) as one path in (lon, lat) units."""
    path = QPainterPath()
    path.setFillRule(Qt.FillRule.OddEvenFill)
    for region in regions:
        for polygon in region.polygons:
            for ring in polygon:
                if len(ring) < 3:
                    continue
                path.addPolygon(QPolygonF([QPointF(lon, lat) for lon, lat in ring]))
                path.closeSubpath()
    return path


def _country_path() -> QPainterPath:
    global _COUNTRY_PATH
    if _COUNTRY_PATH is None:
        _COUNTRY_PATH = _regions_path(md.load_countries())
    return _COUNTRY_PATH


def _eco_paths() -> Dict[str, QPainterPath]:
    """One path per biome so the whole ecoregion layer is drawn in a handful of calls."""
    global _ECO_PATHS
    if _ECO_PATHS is None:
        by_biome: Dict[str, List[md.Region]] = {}
        for region in md.load_ecoregions():
            by_biome.setdefault(str(region.props.get("biome", "")), []).append(region)
        _ECO_PATHS = {biome: _regions_path(regions) for biome, regions in by_biome.items()}
    return _ECO_PATHS


def _elevation_image() -> Optional[QImage]:
    """The shaded relief as a detached QImage, rendered once per process; ``None`` when unavailable."""
    global _ELEV_IMAGE, _ELEV_TRIED
    if not _ELEV_TRIED:
        _ELEV_TRIED = True
        try:
            rgb = md.render_elevation_rgb() if md.elevation_available() else None
        except Exception:                                                   # noqa: BLE001  (layer is optional)
            rgb = None
        if rgb is not None:
            h, w = rgb.shape[:2]
            _ELEV_IMAGE = QImage(rgb.data, w, h, w * 3, QImage.Format.Format_RGB888).copy()
    return _ELEV_IMAGE


def _mix(a: QColor, b: QColor, t: float) -> QColor:
    return QColor(int(a.red() + (b.red() - a.red()) * t), int(a.green() + (b.green() - a.green()) * t),
                  int(a.blue() + (b.blue() - a.blue()) * t))


def _event_point(event) -> QPointF:
    return event.position() if hasattr(event, "position") else QPointF(event.pos())


class SiteMap(QWidget):
    """Pan and zoom world map with a draw-box mode and a click-point mode."""

    bboxChanged = Signal(float, float, float, float)
    pointChanged = Signal(float, float)
    hovered = Signal(float, float)
    layersChanged = Signal(dict)

    def __init__(self, parent: Optional[QWidget] = None, theme: Optional[str] = None):
        super().__init__(parent)
        self.setObjectName("siteMap")
        self.setMinimumSize(320, 200)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
        self.setAccessibleName("Site map")
        self.setAccessibleDescription("World map. Draw a rectangle for a bounding box or click to set a point.")
        self._theme = theme
        self._mode = MODE_PAN
        self._scale = 3.0
        self._clon = 0.0
        self._clat = 20.0
        self._bbox: Optional[BBox] = None
        self._point: Optional[Tuple[float, float]] = None
        self._radius_km: Optional[float] = None
        self._tiers: List[BBox] = []
        self._markers: List[Tuple[str, float, float]] = []
        self._drag: Optional[str] = None           # "pan" | "draw" | "click"
        self._press: Optional[QPointF] = None
        self._last = QPointF(0, 0)
        self._cursor: Optional[QPointF] = None
        self._rubber: Optional[QRectF] = None
        self._buttons: List[QToolButton] = []
        for text, tip, slot in (("+", "Zoom in", self.zoom_in), ("-", "Zoom out", self.zoom_out),
                                ("[]", "Show the whole world", self.show_world)):
            b = QToolButton(self)
            b.setText(text)
            b.setToolTip(tip)
            b.setAccessibleName(tip)
            b.setAutoRaise(False)
            b.setFixedSize(26, 26)
            b.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            b.clicked.connect(lambda _=False, s=slot: s())
            self._buttons.append(b)
        self._layers: Dict[str, bool] = md.default_layers()
        self._persist = False
        self._hover_text = ""
        self._layer_button = QToolButton(self)
        self._layer_button.setText("Layers")
        self._layer_button.setObjectName("mapLayersButton")
        self._layer_button.setToolTip("Choose which map layers to show")
        self._layer_button.setAccessibleName("Map layers")
        self._layer_button.setCheckable(True)
        self._layer_button.setAutoRaise(False)
        self._layer_button.setFixedSize(72, 26)
        self._layer_button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._layer_button.toggled.connect(self._on_layers_button)
        self._layer_panel = QFrame(self)
        self._layer_panel.setObjectName("mapLayerPanel")
        self._layer_panel.setAccessibleName("Map layers")
        self._layer_panel.hide()
        panel_layout = QVBoxLayout(self._layer_panel)
        panel_layout.setContentsMargins(10, 8, 10, 8)
        panel_layout.setSpacing(4)
        self._layer_checks: Dict[str, QCheckBox] = {}
        for key, label, tip, _on in md.LAYER_INFO:
            box = QCheckBox(label, self._layer_panel)
            box.setObjectName("mapLayer_" + key)
            box.setToolTip(tip)
            box.setAccessibleName(label)
            box.setAccessibleDescription(tip)
            box.setChecked(self._layers[key])
            box.toggled.connect(lambda on, k=key: self.set_layer(k, on))
            panel_layout.addWidget(box)
            self._layer_checks[key] = box
        elev = self._layer_checks[md.LAYER_ELEVATION]
        if not md.elevation_available():
            elev.setEnabled(False)
            elev.setToolTip(elev.toolTip() + " Not available here: the relief data or numpy is missing.")
        self._style_panel()
        self._place_buttons()
        self.setToolTip(self._mode_hint())

    # ------------------------------------------------------------------------------------------ layers
    def layers(self) -> Dict[str, bool]:
        """Which layers are on, by name: ``land``, ``countries``, ``ecoregions``, ``elevation``, ``places``."""
        return dict(self._layers)

    def layer(self, name: str) -> bool:
        return self._layers[self._check_layer(name)]

    @staticmethod
    def _check_layer(name: str) -> str:
        if name not in md.LAYER_KEYS:
            raise ValueError("unknown map layer %r; choose from %s" % (name, ", ".join(md.LAYER_KEYS)))
        return name

    def set_layer(self, name: str, on: bool) -> None:
        """Show or hide one layer. Emits ``layersChanged`` when the state changes."""
        self._check_layer(name)
        on = bool(on)
        box = self._layer_checks[name]
        if box.isChecked() != on:
            box.blockSignals(True)
            box.setChecked(on)
            box.blockSignals(False)
        if self._layers[name] == on:
            return
        self._layers[name] = on
        self._hover_text = ""
        if self._persist:
            self.save_layers()
        self.layersChanged.emit(self.layers())
        self.update()

    def set_layers(self, state: Dict[str, bool]) -> None:
        for name, on in state.items():
            self.set_layer(name, on)

    def set_persistence(self, enabled: bool = True, key: str = SETTINGS_KEY) -> None:
        """Remember the layer choice between sessions (QSettings); reads the saved choice when switched on."""
        self._persist = bool(enabled)
        self._settings_key = key
        if self._persist:
            self.restore_layers()

    def save_layers(self) -> None:
        s = QSettings("TackleBox", "Fillet")
        key = getattr(self, "_settings_key", SETTINGS_KEY)
        for name, on in self._layers.items():
            s.setValue("%s/%s" % (key, name), on)

    def restore_layers(self) -> None:
        s = QSettings("TackleBox", "Fillet")
        key = getattr(self, "_settings_key", SETTINGS_KEY)
        saved: Dict[str, bool] = {}
        for name in md.LAYER_KEYS:
            v = s.value("%s/%s" % (key, name))
            if v is not None:
                saved[name] = str(v).lower() in ("true", "1")
        persist, self._persist = self._persist, False
        self.set_layers(saved)
        self._persist = persist

    def layers_panel_visible(self) -> bool:
        return self._layer_button.isChecked()

    def show_layers_panel(self, visible: bool = True) -> None:
        self._layer_button.setChecked(bool(visible))

    def _on_layers_button(self, on: bool) -> None:
        self._layer_panel.setVisible(on)
        if on:
            self._style_panel()
            self._layer_panel.adjustSize()
            self._place_buttons()
            self._layer_panel.raise_()

    def _style_panel(self) -> None:
        tk = style.tokens(self._theme or getattr(self.window(), "theme", None) or style.current_theme_name())
        self._layer_panel.setStyleSheet(
            "QFrame#mapLayerPanel { background: %s; border: 1px solid %s; border-radius: 4px; }"
            "QFrame#mapLayerPanel QCheckBox { color: %s; background: transparent; }" % (tk["base"], tk["border"], tk["text"]))

    # ------------------------------------------------------------------------------------------ modes
    def mode(self) -> str:
        return self._mode

    def set_mode(self, mode: str) -> None:
        if mode not in MODES:
            raise ValueError("unknown map mode %r" % (mode,))
        self._mode = mode
        self._cancel_drag()
        self.setCursor(Qt.CursorShape.CrossCursor if mode != MODE_PAN else Qt.CursorShape.OpenHandCursor)
        self.setToolTip(self._mode_hint())
        self.update()

    def _mode_hint(self) -> str:
        if self._mode == MODE_BBOX:
            return "Drag to draw a bounding box. Wheel zooms, right-drag pans."
        if self._mode == MODE_POINT:
            return "Click to place the site. Wheel zooms, right-drag pans."
        return "Drag to pan, wheel to zoom."

    # ------------------------------------------------------------------------------------------ setters
    def set_theme(self, theme: Optional[str]) -> None:
        self._theme = theme
        self._style_panel()
        self.update()

    def set_bbox(self, bbox: Optional[Sequence[float]]) -> None:
        """Show a box ``(min_lon, min_lat, max_lon, max_lat)``; ``min_lon > max_lon`` means it crosses the dateline."""
        self._bbox = None if bbox is None else tuple(float(v) for v in bbox)      # type: ignore[assignment]
        self.update()

    def bbox(self) -> Optional[BBox]:
        return self._bbox

    def bbox_parts(self) -> List[BBox]:
        """The box as one rectangle, or two when it crosses the dateline; empty when unset or invalid."""
        if self._bbox is None:
            return []
        try:
            return md.split_antimeridian(self._bbox)
        except ValueError:
            return []

    def set_point(self, lat: Optional[float], lon: Optional[float] = None) -> None:
        self._point = None if lat is None or lon is None else (float(lat), float(lon))
        self.update()

    def point(self) -> Optional[Tuple[float, float]]:
        return self._point

    def set_markers(self, markers: Sequence[Tuple[str, float, float]]) -> None:
        """Show named markers ``(name, lat, lon)``, for example the sites of a sample sheet."""
        self._markers = [(str(n), float(la), float(lo)) for n, la, lo in markers]
        self.update()

    def markers(self) -> List[Tuple[str, float, float]]:
        return list(self._markers)

    def marker_near(self, pos: QPointF, slop_px: float = 9.0) -> Optional[str]:
        """Name(s) of the marker(s) within *slop_px* of a widget position (joined when several share a spot)."""
        names: List[str] = []
        for name, lat, lon in self._markers:
            for offset in self._offsets():
                if (self.lonlat_to_widget(lon + offset, lat) - pos).manhattanLength() <= slop_px:
                    if name not in names:
                        names.append(name)
        return ", ".join(names) if names else None

    def fit_to_markers(self) -> None:
        """Zoom to show every marker and the box."""
        boxes: List[Sequence[float]] = list(self.bbox_parts())
        for _n, lat, lon in self._markers:
            boxes.append((lon - 1.0, lat - 1.0, lon + 1.0, lat + 1.0))
        extent = md.fit_extent(boxes) if boxes else None
        if extent is not None:
            self.fit_extent(extent)

    def set_radius_km(self, radius_km: Optional[float]) -> None:
        self._radius_km = None if radius_km is None or radius_km <= 0 else float(radius_km)
        self.update()

    def set_tier_boxes(self, boxes: Sequence[Sequence[float]]) -> None:
        self._tiers = [tuple(float(v) for v in b) for b in boxes]               # type: ignore[misc]
        self.update()

    def set_site(self, spec: Any, show_tiers: bool = True) -> None:
        """Show a ``sitegeo.SiteSpec``: its point and radius or its box, and optionally the nested search boxes."""
        from fillet.wizard import sitegeo
        self._tiers = []
        if spec.mode == "bbox":
            self._point, self._radius_km = None, None
            self._bbox = tuple(spec.bbox) if spec.bbox is not None else None    # type: ignore[assignment]
        else:
            self._bbox = None
            self._point = None if spec.lat is None or spec.lon is None else (float(spec.lat), float(spec.lon))
            self._radius_km = sitegeo.radius_km(spec) if self._point else None
        if show_tiers:
            try:
                self._tiers = [tuple(b) for b in sitegeo.tier_bboxes(spec)]     # type: ignore[misc]
            except (ValueError, TypeError):
                self._tiers = []
        self.update()

    # ------------------------------------------------------------------------------------------ view
    def view_scale(self) -> float:
        return self._scale

    def view_center(self) -> Tuple[float, float]:
        """Longitude and latitude at the middle of the widget."""
        return self._clon, self._clat

    def set_view(self, lon: float, lat: float, scale: Optional[float] = None) -> None:
        if scale is not None:
            self._scale = max(MIN_SCALE, min(MAX_SCALE, float(scale)))
        self._clon, self._clat = float(lon), float(lat)
        self._clamp_center()
        self.update()

    def _clamp_center(self) -> None:
        self._clon = max(-180.0, min(180.0, self._clon))
        self._clat = max(-90.0, min(90.0, self._clat))

    def lonlat_to_widget(self, lon: float, lat: float) -> QPointF:
        return QPointF(self.width() / 2.0 + (lon - self._clon) * self._scale,
                       self.height() / 2.0 - (lat - self._clat) * self._scale)

    def _raw_lonlat(self, pos: QPointF) -> Tuple[float, float]:
        return (self._clon + (pos.x() - self.width() / 2.0) / self._scale,
                self._clat - (pos.y() - self.height() / 2.0) / self._scale)

    def widget_to_lonlat(self, pos: QPointF) -> Tuple[float, float]:
        """``(lon, lat)`` under a widget position: longitude wrapped into [-180, 180), latitude clamped."""
        lon, lat = self._raw_lonlat(pos)
        if not -180.0 <= lon <= 180.0:
            lon = (lon + 180.0) % 360.0 - 180.0
        return lon, max(-90.0, min(90.0, lat))

    def zoom_by(self, factor: float, anchor: Optional[QPointF] = None) -> None:
        anchor = anchor if anchor is not None else QPointF(self.width() / 2.0, self.height() / 2.0)
        lon, lat = self._raw_lonlat(anchor)
        self._scale = max(MIN_SCALE, min(MAX_SCALE, self._scale * factor))
        # keep the anchored coordinate under the pointer
        self._clon = lon - (anchor.x() - self.width() / 2.0) / self._scale
        self._clat = lat + (anchor.y() - self.height() / 2.0) / self._scale
        self._clamp_center()
        self.update()

    def zoom_in(self) -> None:
        self.zoom_by(ZOOM_STEP)

    def zoom_out(self) -> None:
        self.zoom_by(1.0 / ZOOM_STEP)

    def show_world(self) -> None:
        self.fit_extent((-180.0, -90.0, 180.0, 90.0))

    def fit_extent(self, extent: Sequence[float]) -> None:
        """Centre on *extent* at the largest zoom that shows all of it."""
        e = tuple(float(v) for v in extent)
        scale = md.fit_scale(e, self.width(), self.height(), 1.0, (8, 8, 8, 8))      # type: ignore[arg-type]
        self.set_view((e[0] + e[2]) / 2.0, (e[1] + e[3]) / 2.0, scale)

    def fit_to_site(self) -> None:
        """Zoom to the box, the search boxes or the point, whichever the site has."""
        boxes: List[Sequence[float]] = list(self._tiers) or ([self._bbox] if self._bbox else [])
        if not boxes and self._point is not None:
            lat, lon = self._point
            dlon, dlat = md.radius_degrees(lat, self._radius_km or 25.0)
            boxes = [(lon - 3 * dlon, lat - 3 * dlat, lon + 3 * dlon, lat + 3 * dlat)]
        extent = md.fit_extent(boxes)
        if extent is not None:
            self.fit_extent(extent)

    # ------------------------------------------------------------------------------------------ buttons
    def _place_buttons(self) -> None:
        x = self.width() - 26 - 8
        y = 8
        for b in self._buttons:
            b.move(max(0, x), y)
            y += 30
        self._layer_button.move(max(0, self.width() - self._layer_button.width() - 8), y)
        if not self._layer_panel.isHidden():
            hint = self._layer_panel.sizeHint()
            self._layer_panel.resize(hint)
            self._layer_panel.move(max(0, x - 8 - hint.width()), 8)

    def showEvent(self, event) -> None:                                           # noqa: N802
        super().showEvent(event)
        self._place_buttons()

    def resizeEvent(self, event) -> None:                                         # noqa: N802
        super().resizeEvent(event)
        self._place_buttons()

    # ------------------------------------------------------------------------------------------ mouse
    def wheelEvent(self, event) -> None:                                          # noqa: N802
        delta = event.angleDelta().y()
        if delta:
            self.zoom_by(ZOOM_STEP ** (delta / 120.0), _event_point(event))
        event.accept()

    def mousePressEvent(self, event) -> None:                                     # noqa: N802
        pos = _event_point(event)
        button = event.button()
        self.setFocus(Qt.FocusReason.MouseFocusReason)
        if button in (Qt.MouseButton.RightButton, Qt.MouseButton.MiddleButton):
            self._drag, self._press = "pan", pos
        elif button == Qt.MouseButton.LeftButton:
            self._drag = {MODE_BBOX: "draw", MODE_POINT: "click"}.get(self._mode, "pan")
            self._press = pos
        else:
            return
        self._last = pos
        event.accept()

    def mouseMoveEvent(self, event) -> None:                                      # noqa: N802
        pos = _event_point(event)
        self._cursor = pos
        lon, lat = self.widget_to_lonlat(pos)
        self.hovered.emit(lat, lon)
        self._hover_text = self.hover_text(pos) if self._drag is None else ""
        if self._drag == "pan" and self._press is not None:
            dx, dy = pos.x() - self._last.x(), pos.y() - self._last.y()
            self._clon -= dx / self._scale
            self._clat += dy / self._scale
            self._clamp_center()
            self._last = pos
            if self._mode == MODE_PAN:
                self.setCursor(Qt.CursorShape.ClosedHandCursor)
        elif self._drag == "draw" and self._press is not None:
            self._rubber = QRectF(self._press, pos).normalized()
        elif self._drag == "click" and self._press is not None:
            if (pos - self._press).manhattanLength() > CLICK_SLOP_PX * 3:
                self._drag = "pan"                    # a long drag in point mode pans instead of placing a point
                self._last = self._press
                self.mouseMoveEvent(event)
                return
        self.update()

    def mouseReleaseEvent(self, event) -> None:                                   # noqa: N802
        pos = _event_point(event)
        drag, press = self._drag, self._press
        self._cancel_drag()
        if drag is None or press is None:
            return
        if drag == "draw":
            if abs(pos.x() - press.x()) >= MIN_DRAW_PX and abs(pos.y() - press.y()) >= MIN_DRAW_PX:
                (lon0, lat0), (lon1, lat1) = self._raw_lonlat(press), self._raw_lonlat(pos)
                lo, hi = min(lon0, lon1), max(lon0, lon1)
                lo, hi = (-180.0, 180.0) if hi - lo >= 360.0 else (self._wrap(lo), self._wrap(hi))
                lat_lo, lat_hi = sorted((max(-90.0, min(90.0, lat0)), max(-90.0, min(90.0, lat1))))
                # lo > hi means the box crosses the 180 degree line
                box = (round(lo, 4), round(lat_lo, 4), round(hi, 4), round(lat_hi, 4))
                self._bbox = box
                self.bboxChanged.emit(*box)
        elif drag == "click":
            if (pos - press).manhattanLength() <= CLICK_SLOP_PX * 3:
                lon, lat = self.widget_to_lonlat(pos)
                self._point = (round(lat, 4), round(lon, 4))
                self.pointChanged.emit(*self._point)
        if self._mode == MODE_PAN:
            self.setCursor(Qt.CursorShape.OpenHandCursor)
        self.update()

    @staticmethod
    def _wrap(lon: float) -> float:
        return lon if -180.0 <= lon <= 180.0 else (lon + 180.0) % 360.0 - 180.0

    def _cancel_drag(self) -> None:
        self._drag, self._press, self._rubber = None, None, None

    def hover_text(self, pos: QPointF) -> str:
        """Names under a widget position: a nearby city, the country and the ecoregion, for the layers that are on."""
        lon, lat = self.widget_to_lonlat(pos)
        lines = self.names_at(lon, lat, self._place_near(pos))
        marker = self.marker_near(pos)
        if marker:
            lines.insert(0, "Site: " + marker)
        return "\n".join(lines)

    def names_at(self, lon: float, lat: float, place: Optional[md.Place] = None) -> List[str]:
        """Names for a point: city (if given), country and ecoregion, only for the layers that are on."""
        out: List[str] = []
        if place is not None:
            out.append("%s, %s" % (place.name, place.country))
        if self._layers[md.LAYER_COUNTRIES]:
            region = md.region_at(md.load_countries(), lon, lat)
            if region is not None:
                out.append(region.name)
        if self._layers[md.LAYER_ECOREGIONS]:
            region = md.region_at(md.load_ecoregions(), lon, lat)
            if region is not None:
                out.append("%s (%s)" % (region.name, region.props.get("biome", "")) if region.props.get("biome") else region.name)
        return out

    def _place_near(self, pos: QPointF) -> Optional[md.Place]:
        if not self._layers[md.LAYER_PLACES]:
            return None
        best, best_d = None, HOVER_PLACE_PX
        for place in md.visible_places(md.load_places(), self._scale):
            for offset in self._offsets():
                d = (self.lonlat_to_widget(place.lon + offset, place.lat) - pos).manhattanLength()
                if d <= best_d:
                    best, best_d = place, d
        return best

    def event(self, ev) -> bool:
        if ev.type() == QEvent.Type.ToolTip:
            text = self.hover_text(QPointF(ev.pos()))
            if text:
                QToolTip.showText(ev.globalPos(), text, self)
                return True
        return super().event(ev)

    def leaveEvent(self, event) -> None:                                          # noqa: N802
        self._cursor = None
        self._hover_text = ""
        self.update()
        super().leaveEvent(event)

    def keyPressEvent(self, event) -> None:                                       # noqa: N802
        key = event.key()
        step = 40.0 / self._scale
        if key == Qt.Key.Key_Left:
            self._clon -= step
        elif key == Qt.Key.Key_Right:
            self._clon += step
        elif key == Qt.Key.Key_Up:
            self._clat += step
        elif key == Qt.Key.Key_Down:
            self._clat -= step
        elif key in (Qt.Key.Key_Plus, Qt.Key.Key_Equal):
            self.zoom_in()
        elif key in (Qt.Key.Key_Minus, Qt.Key.Key_Underscore):
            self.zoom_out()
        elif key == Qt.Key.Key_Home:
            self.show_world()
        else:
            super().keyPressEvent(event)
            return
        self._clamp_center()
        self.update()

    # ------------------------------------------------------------------------------------------ painting
    def _colours(self) -> Dict[str, QColor]:
        theme = self._theme or getattr(self.window(), "theme", None) or style.current_theme_name()
        tk = style.tokens(theme)
        ocean, text = QColor(tk["base"]), QColor(tk["text"])
        return {
            "ocean": ocean,
            "land": _mix(ocean, text, LAND_ALPHA * 0.45),
            "coast": _mix(ocean, text, 0.55),
            "grid": _mix(ocean, text, 0.20),
            "label": _mix(ocean, text, 0.75),
            "site": QColor(tk["key"]),
            "box": QColor(tk["orange"]),
            "tier": QColor(tk["blue"]),
            "frame": QColor(tk["border"]),
            "text": text,
        }

    def _lonlat_rect(self, box: BBox, offset: float = 0.0) -> QRectF:
        a = self.lonlat_to_widget(box[0] + offset, box[3])
        b = self.lonlat_to_widget(box[2] + offset, box[1])
        return QRectF(a, b).normalized()

    def paintEvent(self, event) -> None:                                          # noqa: N802
        c = self._colours()
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), c["ocean"])
        layers = self._layers
        elevation = layers[md.LAYER_ELEVATION] and self._paint_elevation(p)
        if layers[md.LAYER_LAND]:
            self._paint_land(p, c, fill=not elevation)
        if layers[md.LAYER_ECOREGIONS]:
            self._paint_ecoregions(p)
        if layers[md.LAYER_COUNTRIES]:
            self._paint_countries(p, c)
        self._paint_graticule(p, c)
        if layers[md.LAYER_PLACES]:
            self._paint_places(p, c)
        self._paint_site(p, c)
        self._paint_markers(p, c)
        if self._rubber is not None:
            p.setPen(QPen(c["box"], 1.5, Qt.PenStyle.DashLine))
            fill = QColor(c["box"])
            fill.setAlpha(50)
            p.setBrush(fill)
            p.drawRect(self._rubber)
        self._paint_readout(p, c)
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(QPen(c["frame"], 1))
        p.drawRect(self.rect().adjusted(0, 0, -1, -1))
        p.end()

    def _draw_world_path(self, p: QPainter, path: QPainterPath, pen: QPen, brush: Any) -> None:
        """Draw a path given in (lon, lat) units once per visible copy of the world."""
        pen.setCosmetic(True)
        for offset in self._offsets():
            p.save()
            p.translate(self.width() / 2.0 - (self._clon - offset) * self._scale,
                        self.height() / 2.0 + self._clat * self._scale)
            p.scale(self._scale, -self._scale)
            p.setPen(pen)
            p.setBrush(brush)
            p.drawPath(path)
            p.restore()

    def _paint_land(self, p: QPainter, c: Dict[str, QColor], fill: bool = True) -> None:
        self._draw_world_path(p, _land_path(), QPen(c["coast"], 1.0), c["land"] if fill else Qt.BrushStyle.NoBrush)

    def _paint_countries(self, p: QPainter, c: Dict[str, QColor]) -> None:
        pen = QPen(_mix(c["ocean"], c["text"], 0.40), 0.8)
        self._draw_world_path(p, _country_path(), pen, Qt.BrushStyle.NoBrush)

    def _paint_ecoregions(self, p: QPainter) -> None:
        for biome, path in _eco_paths().items():
            fill = QColor.fromHsv(md.biome_hue(biome), 150, 215)
            fill.setAlpha(120)
            edge = QColor.fromHsv(md.biome_hue(biome), 190, 150)
            edge.setAlpha(150)
            self._draw_world_path(p, path, QPen(edge, 0.5), fill)

    def _paint_elevation(self, p: QPainter) -> bool:
        """Draw the cached relief image under the vector layers; False when it is unavailable."""
        image = _elevation_image()
        if image is None:
            return False
        ext = md.elevation_extent()
        px_w, px_h = image.width() / (ext[2] - ext[0]), image.height() / (ext[3] - ext[1])      # image pixels per degree
        p.save()
        p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        p.setOpacity(0.8)
        for offset in self._offsets():
            lon0, lat1 = self._raw_lonlat(QPointF(0, 0))
            lon1, lat0 = self._raw_lonlat(QPointF(self.width(), self.height()))
            lo, hi = max(lon0 - offset, ext[0]), min(lon1 - offset, ext[2])
            la0, la1 = max(lat0, ext[1]), min(lat1, ext[3])
            if hi <= lo or la1 <= la0:
                continue
            src = QRectF((lo - ext[0]) * px_w, (ext[3] - la1) * px_h, (hi - lo) * px_w, (la1 - la0) * px_h)
            dst = QRectF(self.lonlat_to_widget(lo + offset, la1), self.lonlat_to_widget(hi + offset, la0))
            p.drawImage(dst, image, src)
        p.restore()
        return True

    def _paint_places(self, p: QPainter, c: Dict[str, QColor]) -> None:
        places = md.load_places()
        dots = md.visible_places(places, self._scale)
        if not dots:
            return
        labelled = {id(pl) for pl in md.visible_places(places, self._scale, labels=True)}
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL)
        p.setFont(font)
        fm = p.fontMetrics()
        w, h = self.width(), self.height()
        dot = _mix(c["ocean"], c["text"], 0.9)
        halo = QColor(c["ocean"])
        halo.setAlpha(170)
        taken: List[QRectF] = [QRectF(self.width() - 90, 0, 90, 140)]      # keep the map buttons clear
        for place in dots:
            for offset in self._offsets():
                pt = self.lonlat_to_widget(place.lon + offset, place.lat)
                if not (-4 <= pt.x() <= w + 4 and -4 <= pt.y() <= h + 4):
                    continue
                capital = place.kind == "capital"
                r = 3.2 if capital else 2.2
                p.setPen(QPen(c["ocean"], 1.0))
                p.setBrush(dot if not capital else c["box"])
                p.drawEllipse(pt, r, r)
                if id(place) not in labelled:
                    continue
                rect = QRectF(pt.x() + r + 3, pt.y() - fm.height() / 2.0, fm.horizontalAdvance(place.name) + 6, fm.height())
                if any(rect.intersects(t) for t in taken):
                    continue
                taken.append(rect)
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(halo)
                p.drawRoundedRect(rect, 2, 2)
                p.setPen(c["text"])
                p.drawText(rect.adjusted(3, 0, 0, 0), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), place.name)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _offsets(self) -> Tuple[float, ...]:
        """Longitude shifts (multiples of 360) at which the world is repeated so the dateline can be crossed."""
        left, _ = self._raw_lonlat(QPointF(0, 0))
        right, _ = self._raw_lonlat(QPointF(self.width(), 0))
        return tuple(float(k * 360) for k in (-1, 0, 1) if right >= -180 + k * 360 and left <= 180 + k * 360)

    def _paint_graticule(self, p: QPainter, c: Dict[str, QColor]) -> None:
        step = md.graticule_step(self._scale)
        lon0, lat1 = self._raw_lonlat(QPointF(0, 0))
        lon1, lat0 = self._raw_lonlat(QPointF(self.width(), self.height()))
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL - 1)
        p.setFont(font)
        w, h = self.width(), self.height()
        for lon in md.graticule_values(step, lon0, lon1):
            x = self.lonlat_to_widget(lon, 0).x()
            p.setPen(QPen(c["grid"], 1.4 if lon % 360 == 0 else 0.8))
            p.drawLine(QPointF(x, 0), QPointF(x, h))
            p.setPen(c["label"])
            p.drawText(QPointF(x + 3, h - 5), md.format_lon(self._wrap(lon) if lon % 360 else 0))
        for lat in md.graticule_values(step, max(lat0, -90), min(lat1, 90)):
            y = self.lonlat_to_widget(0, lat).y()
            p.setPen(QPen(c["grid"], 1.4 if lat == 0 else 0.8))
            p.drawLine(QPointF(0, y), QPointF(w, y))
            p.setPen(c["label"])
            p.drawText(QPointF(4, y - 3), md.format_lat(lat))

    def _paint_site(self, p: QPainter, c: Dict[str, QColor]) -> None:
        p.setBrush(Qt.BrushStyle.NoBrush)
        tier_pen = QPen(c["tier"], 1.2, Qt.PenStyle.DashLine)
        fill = QColor(c["box"])
        fill.setAlpha(45)
        for offset in self._offsets():
            for box in self._tiers:
                for part in self._safe_parts(box):
                    p.setPen(tier_pen)
                    p.drawRect(self._lonlat_rect(part, offset))
            for part in self.bbox_parts():
                p.setPen(QPen(c["box"], 2.0))
                p.setBrush(fill)
                p.drawRect(self._lonlat_rect(part, offset))
            if self._point is not None:
                lat, lon = self._point
                centre = self.lonlat_to_widget(lon + offset, lat)
                if self._radius_km:
                    dlon, dlat = md.radius_degrees(lat, self._radius_km)
                    p.setPen(QPen(c["site"], 1.5))
                    p.setBrush(fill)
                    p.drawEllipse(centre, dlon * self._scale, dlat * self._scale)
                p.setBrush(c["site"])
                p.setPen(QPen(c["ocean"], 1.5))
                p.drawEllipse(centre, 5.0, 5.0)
                p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_markers(self, p: QPainter, c: Dict[str, QColor]) -> None:
        """Named site markers with non-overlapping labels."""
        if not self._markers:
            return
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL)
        font.setBold(True)
        p.setFont(font)
        fm = p.fontMetrics()
        halo = QColor(c["ocean"])
        halo.setAlpha(190)
        taken: List[QRectF] = [QRectF(self.width() - 90, 0, 90, 140)]
        w, h = self.width(), self.height()
        for name, lat, lon in self._markers:
            for offset in self._offsets():
                pt = self.lonlat_to_widget(lon + offset, lat)
                if not (-6 <= pt.x() <= w + 6 and -6 <= pt.y() <= h + 6):
                    continue
                p.setPen(QPen(c["ocean"], 1.5))
                p.setBrush(c["site"])
                p.drawEllipse(pt, 5.0, 5.0)
                rect = QRectF(pt.x() + 8, pt.y() - fm.height() / 2.0, fm.horizontalAdvance(name) + 8, fm.height())
                if any(rect.intersects(t) for t in taken):
                    continue
                taken.append(rect)
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(halo)
                p.drawRoundedRect(rect, 2, 2)
                p.setPen(c["text"])
                p.drawText(rect.adjusted(4, 0, 0, 0), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), name)
        p.setBrush(Qt.BrushStyle.NoBrush)

    @staticmethod
    def _safe_parts(box: BBox) -> List[BBox]:
        try:
            return md.split_antimeridian(box)
        except ValueError:
            return []

    def _paint_readout(self, p: QPainter, c: Dict[str, QColor]) -> None:
        if self._cursor is None:
            return
        lon, lat = self.widget_to_lonlat(self._cursor)
        lines = ["%.3f, %.3f" % (lat, lon)] + (self._hover_text.split("\n") if self._hover_text else [])
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL)
        p.setFont(font)
        fm = p.fontMetrics()
        rect = QRectF(6, 6, max(fm.horizontalAdvance(t) for t in lines) + 12, fm.height() * len(lines) + 6)
        bg = QColor(c["ocean"])
        bg.setAlpha(210)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(bg)
        p.drawRoundedRect(rect, 3, 3)
        p.setPen(c["text"])
        p.drawText(rect, int(Qt.AlignmentFlag.AlignCenter), "\n".join(lines))

    def sizeHint(self):                                                           # noqa: N802
        from qtpy.QtCore import QSize
        return QSize(620, 400)
