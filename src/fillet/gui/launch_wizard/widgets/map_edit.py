"""Editing behaviour of :class:`~.site_map.SiteMap` for the Map step: editable sample dots and the plausibility region.

Mixed into ``SiteMap``. Three extra modes:

* ``samples``: left-click a dot to select it and drag it to move it; click an empty spot with a dot selected to place that
  sample there (``dotSelected(key)``, ``dotMoved(key, lat, lon)``, ``dotPlaced(key, lat, lon)``);
* ``region``: the region box has eight resize handles and can be dragged as a whole; the corners of a polygon region are
  dragged one by one, and a right-click on a corner deletes it (``regionChanged(Region)``);
* ``polygon``: click to add corners, double-click or Enter closes the polygon, Backspace removes the last corner, Esc
  cancels.

Everything is in (lon, lat); a region that crosses the 180 degree line is shown but its handles are disabled (edit it by
typing the edges or redraw it).
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QPointF, QRectF, Qt
from qtpy.QtGui import QColor, QFont, QPainter, QPainterPath, QPen, QPolygonF

from fillet.wizard import regionmodel as rm
from fillet.wizard import regionshapes as rs

MODE_SAMPLES = "samples"
MODE_REGION = "region"
MODE_POLYGON = "polygon"
EDIT_MODES = (MODE_SAMPLES, MODE_REGION, MODE_POLYGON)

DOT_RADIUS = 6.0
DOT_HIT_PX = 11.0
HANDLE_PX = 8.0
HANDLE_HIT_PX = 9.0
HANDLE_NAMES = ("nw", "n", "ne", "e", "se", "s", "sw", "w")


class EditMixin:
    """The signals (``dotSelected``, ``dotMoved``, ``dotPlaced``, ``regionChanged``) are declared on ``SiteMap`` itself:
    Qt signals only work on QObject classes."""

    # ------------------------------------------------------------------ state
    def _edit_init(self) -> None:
        self._dots: List[Tuple[str, str, float, float]] = []        # key, label, lat, lon
        self._selected: Optional[str] = None
        self._region: Optional[rm.Region] = None
        self._auto_box: Optional[Tuple[float, float, float, float]] = None
        self._mask_rings: List[List[Tuple[float, float]]] = []
        self._draft: List[Tuple[float, float]] = []                 # polygon being drawn
        self._edit: Optional[Dict[str, Any]] = None                 # active drag: kind + start data
        self._regions_visible = True

    # ------------------------------------------------------------------ dots
    def set_dots(self, dots: Sequence[Tuple[str, str, float, float]]) -> None:
        """Sample dots ``(key, label, lat, lon)``; the key identifies the row in the sample table."""
        self._dots = [(str(k), str(lab), float(la), float(lo)) for k, lab, la, lo in dots]
        self.update()

    def dots(self) -> List[Tuple[str, str, float, float]]:
        return list(self._dots)

    def selected_dot(self) -> Optional[str]:
        return self._selected

    def set_selected_dot(self, key: Optional[str]) -> None:
        """Select a sample without emitting (the table calls this when a row is selected). The sample need not have a dot
        yet: in the ``samples`` mode a click on the map then places it there (``dotPlaced``)."""
        self._selected = None if key is None else str(key)
        self.update()

    def dot_position(self, key: str) -> Optional[Tuple[float, float]]:
        for k, _lab, la, lo in self._dots:
            if k == key:
                return la, lo
        return None

    def dot_widget_pos(self, key: str) -> Optional[QPointF]:
        p = self.dot_position(key)
        return None if p is None else self.lonlat_to_widget(p[1], p[0])

    def dot_at(self, pos: QPointF) -> Optional[str]:
        best, best_d = None, DOT_HIT_PX
        for key, _lab, lat, lon in self._dots:
            for offset in self._offsets():
                d = (self.lonlat_to_widget(lon + offset, lat) - pos).manhattanLength()
                if d <= best_d:
                    best, best_d = key, d
        return best

    def _move_dot(self, key: str, lat: float, lon: float) -> None:
        self._dots = [(k, lab, lat, lon) if k == key else (k, lab, la, lo) for k, lab, la, lo in self._dots]

    # ------------------------------------------------------------------ region
    def set_region(self, region: Optional[rm.Region], mask_rings: Optional[List[List[Tuple[float, float]]]] = None) -> None:
        self._region = region
        self._mask_rings = list(mask_rings or [])
        self.update()

    def region(self) -> Optional[rm.Region]:
        return self._region

    def set_auto_region(self, box: Optional[Sequence[float]]) -> None:
        """The estimated default box, drawn dashed."""
        self._auto_box = None if box is None else tuple(float(v) for v in box)        # type: ignore[assignment]
        self.update()

    def auto_region_box(self) -> Optional[Tuple[float, float, float, float]]:
        return self._auto_box

    def set_mask_preview(self, rings: Optional[List[List[Tuple[float, float]]]]) -> None:
        self._mask_rings = list(rings or [])
        self.update()

    def polygon_draft(self) -> List[Tuple[float, float]]:
        return list(self._draft)

    def handle_points(self) -> Dict[str, QPointF]:
        """Widget positions of the eight box handles ({} when there is no editable box)."""
        reg = self._region
        box = reg.geometry_bbox() if reg is not None and reg.kind == rm.KIND_BBOX else None
        if box is None or box[0] > box[2]:
            return {}
        w, s, e, n = box
        cx, cy = (w + e) / 2.0, (s + n) / 2.0
        pts = {"nw": (w, n), "n": (cx, n), "ne": (e, n), "e": (e, cy), "se": (e, s), "s": (cx, s), "sw": (w, s), "w": (w, cy)}
        return {k: self.lonlat_to_widget(x, y) for k, (x, y) in pts.items()}

    def _handle_at(self, pos: QPointF) -> Optional[str]:
        for name, pt in self.handle_points().items():
            if (pt - pos).manhattanLength() <= HANDLE_HIT_PX * 1.6:
                return name
        return None

    def _vertex_at(self, pos: QPointF) -> Optional[Tuple[int, int]]:
        reg = self._region
        if reg is None or reg.kind != rm.KIND_POLYGON:
            return None
        for ri, ring in enumerate(reg.rings):
            for vi, (x, y) in enumerate(ring):
                if (self.lonlat_to_widget(x, y) - pos).manhattanLength() <= HANDLE_HIT_PX * 1.6:
                    return ri, vi
        return None

    def _inside_region(self, pos: QPointF) -> bool:
        reg = self._region
        if reg is None:
            return False
        lon, lat = self._raw_lonlat(pos)
        box = reg.geometry_bbox()
        if box is None or box[0] > box[2]:
            return False
        return box[0] <= lon <= box[2] and box[1] <= lat <= box[3]

    def _emit_region(self, region: rm.Region, refresh_mask: bool = True) -> None:
        region.source = rm.SOURCE_MANUAL
        self._region = region
        if not refresh_mask:
            self._mask_rings = []
        self.regionChanged.emit(region)
        self.update()

    # ------------------------------------------------------------------ mouse (called from SiteMap's handlers)
    def _edit_press(self, pos: QPointF, event: Any) -> bool:
        mode = self._mode
        button = event.button()
        if mode == MODE_POLYGON and button == Qt.MouseButton.LeftButton:
            self._edit = {"kind": "poly-click", "press": pos}
            return True
        if mode == MODE_SAMPLES and button == Qt.MouseButton.LeftButton:
            key = self.dot_at(pos)
            if key is not None:
                self._selected = key
                self.dotSelected.emit(key)
                self._edit = {"kind": "dot", "key": key, "press": pos, "moved": False}
            else:
                self._edit = {"kind": "place", "press": pos}
            self.update()
            return True
        if mode == MODE_REGION and button == Qt.MouseButton.RightButton:
            vert = self._vertex_at(pos)
            if vert is not None and self._region is not None and len(self._region.rings[vert[0]]) > 3:
                reg = rm.Region.from_dict(self._region.to_dict())
                del reg.rings[vert[0]][vert[1]]
                self._emit_region(reg)
                return True
            return False
        if mode == MODE_REGION and button == Qt.MouseButton.LeftButton and self._region is not None:
            handle = self._handle_at(pos)
            if handle is not None:
                self._edit = {"kind": "handle", "name": handle, "box": self._region.geometry_bbox(), "press": pos}
                return True
            vert = self._vertex_at(pos)
            if vert is not None:
                self._edit = {"kind": "vertex", "idx": vert, "region": rm.Region.from_dict(self._region.to_dict()), "press": pos}
                return True
            if self._inside_region(pos):
                self._edit = {"kind": "move", "box": self._region.geometry_bbox(), "press": pos,
                              "region": rm.Region.from_dict(self._region.to_dict())}
                return True
        return False

    def _edit_move(self, pos: QPointF) -> bool:
        ed = self._edit
        if ed is None:
            return False
        kind = ed["kind"]
        lon, lat = self._raw_lonlat(pos)
        lat = max(-90.0, min(90.0, lat))
        if kind == "dot":
            if (pos - ed["press"]).manhattanLength() > 3:
                ed["moved"] = True
            if ed["moved"]:
                self._move_dot(ed["key"], round(lat, 4), round(self._wrap(lon), 4))
            self.update()
            return True
        if kind == "handle":
            w, s, e, n = ed["box"]
            name = ed["name"]
            if "w" in name:
                w = min(lon, e - rm.MIN_SPAN_DEG)
            if "e" in name:
                e = max(lon, w + rm.MIN_SPAN_DEG)
            if "n" in name:
                n = max(lat, s + rm.MIN_SPAN_DEG)
            if "s" in name:
                s = min(lat, n - rm.MIN_SPAN_DEG)
            reg = rm.Region(kind=rm.KIND_BBOX, bbox=(round(w, 4), round(max(-90, s), 4), round(e, 4), round(min(90, n), 4)),
                            realm=self._region.realm, coastal_buffer_km=self._region.coastal_buffer_km,
                            name=self._region.name, scope=self._region.scope)
            self._emit_region(reg, refresh_mask=False)
            return True
        if kind == "move":
            lon0, lat0 = self._raw_lonlat(ed["press"])
            dx, dy = lon - lon0, lat - lat0
            base: rm.Region = ed["region"]
            reg = rm.Region.from_dict(base.to_dict())
            if reg.kind == rm.KIND_BBOX and reg.bbox is not None:
                w, s, e, n = reg.bbox
                dy = max(-90 - s, min(90 - n, dy))
                reg.bbox = (round(w + dx, 4), round(s + dy, 4), round(e + dx, 4), round(n + dy, 4))
            else:
                reg.rings = [[(x + dx, max(-90.0, min(90.0, y + dy))) for x, y in ring] for ring in reg.rings]
            self._emit_region(reg, refresh_mask=False)
            return True
        if kind == "vertex":
            reg = rm.Region.from_dict(ed["region"].to_dict())
            ri, vi = ed["idx"]
            reg.rings[ri][vi] = (round(self._wrap(lon), 4), round(lat, 4))
            self._emit_region(reg, refresh_mask=False)
            return True
        if kind in ("place", "poly-click"):
            if (pos - ed["press"]).manhattanLength() > 12:
                self._edit = None
                self._drag, self._press, self._last = "pan", ed["press"], ed["press"]
                self.mouseMoveEvent_edit_fallthrough(pos)
            return True
        return False

    def mouseMoveEvent_edit_fallthrough(self, pos: QPointF) -> None:
        """A long drag that began in an edit mode on empty map pans instead."""
        dx, dy = pos.x() - self._last.x(), pos.y() - self._last.y()
        self._clon -= dx / self._scale
        self._clat += dy / self._scale
        self._clamp_center()
        self._last = pos
        self.update()

    def _edit_release(self, pos: QPointF) -> bool:
        ed, self._edit = self._edit, None
        if ed is None:
            return False
        kind = ed["kind"]
        lon, lat = self.widget_to_lonlat(pos)
        if kind == "dot":
            if ed["moved"]:
                p = self.dot_position(ed["key"])
                if p is not None:
                    self.dotMoved.emit(ed["key"], p[0], p[1])
        elif kind == "place":
            if self._selected is not None and (pos - ed["press"]).manhattanLength() <= 12:
                self._move_dot_or_add(self._selected, round(lat, 4), round(lon, 4))
                self.dotPlaced.emit(self._selected, round(lat, 4), round(lon, 4))
        elif kind == "poly-click":
            if (pos - ed["press"]).manhattanLength() <= 12:
                self._draft.append((round(lon, 4), round(lat, 4)))
        elif kind in ("handle", "move", "vertex") and self._region is not None:
            self.regionChanged.emit(self._region)           # final value, so the page can recompute the mask
        self.update()
        return True

    def _move_dot_or_add(self, key: str, lat: float, lon: float) -> None:
        if self.dot_position(key) is None:
            self._dots.append((key, key, lat, lon))
        else:
            self._move_dot(key, lat, lon)

    def finish_polygon(self) -> bool:
        """Close the polygon being drawn (needs three corners); returns whether a region was made."""
        if len(self._draft) < 3:
            return False
        old = self._region
        reg = rm.Region(kind=rm.KIND_POLYGON, rings=[list(self._draft)], bbox=None,
                        realm=old.realm if old else "both", coastal_buffer_km=old.coastal_buffer_km if old else rm.DEFAULT_COASTAL_BUFFER_KM,
                        name=old.name if old else "Plausibility region")
        self._draft = []
        self._emit_region(reg)
        return True

    def cancel_polygon(self) -> None:
        self._draft = []
        self.update()

    def _edit_double_click(self, pos: QPointF) -> bool:
        """Double-click: in polygon mode finish the polygon (the spot of the double-click is its last corner: the first
        click of the pair already added it, the second arrives as this event and adds nothing; a duplicate corner, which a
        toolkit that delivers both clicks as presses would leave, is dropped). In region mode on a polygon edge, add a corner
        there."""
        if self._mode == MODE_POLYGON:
            if len(self._draft) >= 2:
                a, b = self.lonlat_to_widget(*self._draft[-1]), self.lonlat_to_widget(*self._draft[-2])
                if (a - b).manhattanLength() <= 6:
                    self._draft.pop()
            if not self._draft or (self.lonlat_to_widget(*self._draft[-1]) - pos).manhattanLength() > 6:
                lon, lat = self.widget_to_lonlat(pos)           # the press of the pair was not seen: the spot is the last corner
                self._draft.append((round(lon, 4), round(lat, 4)))
            if len(self._draft) < 3:
                self.update()
                return True                               # swallow the double-click; keep drawing
            return self.finish_polygon()
        if self._mode == MODE_REGION and self._region is not None and self._region.kind == rm.KIND_POLYGON:
            lon, lat = self._raw_lonlat(pos)
            if self._vertex_at(pos) is not None or not self._region.rings:
                return False
            idx = rs.insert_vertex(self._region.rings[0], lon, lat)
            if idx is None:
                return False
            reg = rm.Region.from_dict(self._region.to_dict())
            reg.rings[0].insert(idx, (round(self._wrap(lon), 4), round(lat, 4)))
            self._emit_region(reg)
            return True
        return False

    def _edit_key(self, event: Any) -> bool:
        key = event.key()
        if self._mode == MODE_POLYGON:
            if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self.finish_polygon()
                return True
            if key == Qt.Key.Key_Escape:
                self.cancel_polygon()
                return True
            if key in (Qt.Key.Key_Backspace, Qt.Key.Key_Delete) and self._draft:
                self._draft.pop()
                self.update()
                return True
        return False

    # ------------------------------------------------------------------ painting
    def _paint_edit(self, p: QPainter, c: Dict[str, QColor]) -> None:
        self._paint_regions(p, c)
        self._paint_dots(p, c)
        self._paint_region_label(p, c)
        self._paint_polygon_hint(p, c)

    def region_label_text(self) -> str:
        return rs.REGION_LABEL

    def _label_box(self) -> Optional[Tuple[float, float, float, float]]:
        reg = self._region
        box = reg.geometry_bbox() if reg is not None else None
        if box is None and self._auto_box is not None:
            box = self._auto_box
        return box

    def polygon_hint_text(self) -> str:
        """The on-map hint while drawing a free polygon ('' in the other modes)."""
        return rs.FREE_HINT if self._mode == MODE_POLYGON else ""

    def _paint_polygon_hint(self, p: QPainter, c: Dict[str, QColor]) -> None:
        text = self.polygon_hint_text()
        if not text:
            return
        from fillet.gui.launch_wizard import style
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL + 1)
        font.setBold(True)
        p.setFont(font)
        fm = p.fontMetrics()
        w = fm.horizontalAdvance(text) + 24
        rect = QRectF((self.width() - w) / 2.0, 8, w, fm.height() + 10)
        bg = QColor(c["box"])
        bg.setAlpha(225)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(bg)
        p.drawRoundedRect(rect, 5, 5)
        p.setPen(QColor("#ffffff") if bg.lightness() < 150 else QColor("#1b1b1b"))
        p.drawText(rect, int(Qt.AlignmentFlag.AlignCenter), text)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_regions(self, p: QPainter, c: Dict[str, QColor]) -> None:
        orange = QColor(c["region"])
        fill = QColor(orange)
        fill.setAlpha(40)
        # estimated default: dashed
        if self._auto_box is not None and (self._region is None or self._region.source != rm.SOURCE_MANUAL):
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setPen(QPen(orange, 1.6, Qt.PenStyle.DashLine))
            for offset in self._offsets():
                for part in self._safe_parts(self._auto_box):
                    p.drawRect(self._lonlat_rect(part, offset))
        reg = self._region
        if reg is not None:
            manual = reg.source == rm.SOURCE_MANUAL
            for offset in self._offsets():
                if self._mask_rings and reg.realm != "both":
                    green = QColor("#2fa36b")
                    green.setAlpha(80)
                    p.setPen(QPen(green.darker(130), 1.2))
                    p.setBrush(green)
                    for ring in self._mask_rings:
                        p.drawPolygon(QPolygonF([self.lonlat_to_widget(x + offset, y) for x, y in ring]))
                p.setBrush(fill if not (self._mask_rings and reg.realm != "both") else Qt.BrushStyle.NoBrush)
                p.setPen(QPen(orange, 2.2 if manual else 1.6, Qt.PenStyle.SolidLine if manual else Qt.PenStyle.DashLine))
                if reg.kind == rm.KIND_POLYGON:
                    for ring in reg.rings:
                        if len(ring) >= 2:
                            p.drawPolygon(QPolygonF([self.lonlat_to_widget(x + offset, y) for x, y in ring]))
                else:
                    for part in self._safe_parts(reg.geometry_bbox() or (0, 0, 0, 0)):
                        p.drawRect(self._lonlat_rect(part, offset))
            if self._mode == MODE_REGION:
                p.setPen(QPen(orange.darker(150), 1.2))
                p.setBrush(QColor("#ffffff"))
                for pt in self.handle_points().values():
                    p.drawRect(QRectF(pt.x() - HANDLE_PX / 2, pt.y() - HANDLE_PX / 2, HANDLE_PX, HANDLE_PX))
                if reg.kind == rm.KIND_POLYGON:
                    for ring in reg.rings:
                        for x, y in ring:
                            pt = self.lonlat_to_widget(x, y)
                            p.drawRect(QRectF(pt.x() - HANDLE_PX / 2, pt.y() - HANDLE_PX / 2, HANDLE_PX, HANDLE_PX))
        if self._draft:
            pts = [self.lonlat_to_widget(x, y) for x, y in self._draft]
            p.setPen(QPen(orange, 2.0, Qt.PenStyle.DashLine))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawPolyline(QPolygonF(pts))
            if self._cursor is not None:
                p.drawLine(pts[-1], self._cursor)
            p.setBrush(orange)
            for pt in pts:
                p.drawEllipse(pt, 4, 4)

    def _paint_dots(self, p: QPainter, c: Dict[str, QColor]) -> None:
        if not self._dots:
            return
        from fillet.gui.launch_wizard import style
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL)
        font.setBold(True)
        p.setFont(font)
        fm = p.fontMetrics()
        halo = QColor(c["ocean"])
        halo.setAlpha(190)
        w, h = self.width(), self.height()
        taken: List[QRectF] = self.reserved_rects()
        order = sorted(self._dots, key=lambda d: d[0] == self._selected)          # selected on top
        counts: Dict[Tuple[float, float], int] = {}
        for _k, _l, la, lo in self._dots:
            counts[(la, lo)] = counts.get((la, lo), 0) + 1
        for key, label, lat, lon in order:
            for offset in self._offsets():
                pt = self.lonlat_to_widget(lon + offset, lat)
                if not (-8 <= pt.x() <= w + 8 and -8 <= pt.y() <= h + 8):
                    continue
                sel = key == self._selected
                r = DOT_RADIUS + (2 if sel else 0)
                rx, ry = self.site_disc_radii_px(lat)
                if rx > r or ry > r:             # a true-ground-size disc (Site marker size): translucent, no exact centre
                    fill = QColor(c["selected"] if sel else c["site"])
                    fill.setAlpha(110 if sel else 80)
                    edge = QColor("#ffffff") if sel else QColor(c["site"])
                    p.setPen(QPen(edge, 2.0 if sel else 1.4))
                    p.setBrush(fill)
                    p.drawEllipse(pt, rx, ry)
                    r = rx
                else:
                    p.setPen(QPen(QColor("#ffffff") if sel else c["ocean"], 2.0 if sel else 1.5))
                    p.setBrush(c["selected"] if sel else c["site"])
                    p.drawEllipse(pt, r, r)
                n = counts[(lat, lon)]
                text = label if n == 1 else "%s (+%d)" % (label, n - 1)
                rect = QRectF(pt.x() + r + 3, pt.y() - fm.height() / 2.0, fm.horizontalAdvance(text) + 8, fm.height())
                if not sel and any(rect.intersects(t) for t in taken):
                    continue
                taken.append(rect)
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(halo)
                p.drawRoundedRect(rect, 2, 2)
                p.setPen(c["text"])
                p.drawText(rect.adjusted(4, 0, 0, 0), int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft), text)
        p.setBrush(Qt.BrushStyle.NoBrush)
