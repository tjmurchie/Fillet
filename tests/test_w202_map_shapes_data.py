"""W202: start shapes and polygon editing of the search area, the on-map label and hint, and the map-data reader."""
from __future__ import annotations

import json
import os
import sqlite3

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_map import MapPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import SheetModel  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import mapdata, regionmodel as rm, regionshapes as rs  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


# ------------------------------------------------------------------------------------------------ shape factory

def test_shape_ring_vertex_counts_and_unknown_kind():
    assert len(rs.shape_ring("rectangle", 0, 0, 2, 1)) == 4
    assert len(rs.shape_ring("triangle", 0, 0, 2, 1)) == 3
    assert len(rs.shape_ring("hexagon", 0, 0, 2, 1)) == 6
    assert len(rs.shape_ring("ellipse", 0, 0, 2, 1)) == rs.ELLIPSE_POINTS
    with pytest.raises(ValueError):
        rs.shape_ring("star", 0, 0, 1, 1)
    with pytest.raises(ValueError):
        rs.make_region("star", (0, 0, 1, 1))


@pytest.mark.parametrize("kind", ["ellipse", "triangle", "hexagon"])
def test_shapes_cover_the_samples_and_are_valid_polygon_regions(kind):
    box = (-128.0, 56.0, -126.0, 57.0)
    pts = [(-127.9, 56.05), (-126.1, 56.95), (-127.0, 56.5)]                 # corners of the box: a plain shape would miss them
    reg = rs.make_region(kind, box, pts, realm="terrestrial", coastal_buffer_km=5.0)
    assert reg.kind == rm.KIND_POLYGON and reg.is_manual() and len(reg.rings) == 1 and reg.bbox is None
    assert reg.realm == "terrestrial" and reg.coastal_buffer_km == 5.0
    assert not reg.problems_blocking()
    ring = reg.rings[0]
    for lon, lat in pts:
        assert rm._point_in_ring((lon, lat), ring), (kind, lon, lat)
    w, s, e, n = reg.geometry_bbox()
    assert w <= -128.0 + 1e-6 and e >= -126.0 - 1e-6 and s <= 56.0 + 1e-6 and n >= 57.0 - 1e-6   # at least as generous as the box


def test_rectangle_is_a_bbox_region_and_free_makes_no_ring():
    reg = rs.make_region("rectangle", (1.0, 2.0, 3.0, 4.0))
    assert reg.kind == rm.KIND_BBOX and reg.bbox == (1.0, 2.0, 3.0, 4.0) and reg.is_manual()
    assert rs.SHAPES[0] == "rectangle" and "default" in rs.SHAPE_LABELS["rectangle"]


def test_shape_across_the_dateline_and_polar_clamp():
    reg = rs.make_region("ellipse", (178.0, 60.0, -178.0, 64.0), [(179.5, 62.0), (-179.5, 62.0)])
    lons = [x for x, _ in reg.rings[0]]
    assert all(-180.0 <= x <= 180.0 for x in lons) and any(x > 170 for x in lons) and any(x < -170 for x in lons)
    assert not reg.problems_blocking() or all("180" in p or "longitudes" in p for p in reg.problems_blocking())
    polar = rs.shape_ring("hexagon", 0.0, 89.0, 5.0, 5.0)
    assert all(-90.0 <= y <= 90.0 for _x, y in polar)


def test_shape_region_feeds_the_gbif_geometry_like_a_drawn_polygon():
    reg = rs.make_region("hexagon", (-128.0, 56.0, -126.0, 57.0), [(-127.0, 56.5)])
    wkt = reg.query_wkt()
    assert wkt.startswith("POLYGON((") and len(wkt) <= rm.GBIF_WKT_BUDGET
    back = rm.Region.from_dict(reg.to_dict())
    assert back.signature() == reg.signature()
    bd = reg.backend_dict()
    assert bd["kind"] == "polygon" and bd["wkt"] == wkt and bd["bbox"] == list(reg.geometry_bbox())
    other = rs.make_region("triangle", (-128.0, 56.0, -126.0, 57.0), [(-127.0, 56.5)])
    assert other.signature() != reg.signature()


def test_insert_vertex_goes_on_the_nearest_edge():
    ring = [(0, 0), (4, 0), (4, 4), (0, 4)]
    assert rs.insert_vertex(ring, 2.0, -0.2) == 1
    assert rs.insert_vertex(ring, 4.3, 2.0) == 2
    assert rs.insert_vertex(ring, -0.3, 2.0) == 4
    assert rs.insert_vertex([(0, 0)], 1, 1) is None


# ------------------------------------------------------------------------------------------------ the widget

def _view(m):
    m.resize(800, 500)
    m.set_view(0.0, 0.0, 20.0)
    m.show()
    QApplication.processEvents()


def _click(m, lon, lat):
    p = m.lonlat_to_widget(lon, lat).toPoint()
    QTest.mouseClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, p)


def test_free_polygon_hint_is_shown_only_in_polygon_mode():
    m = SiteMap(theme="Dark Navy")
    _view(m)
    assert m.polygon_hint_text() == ""
    m.set_mode("polygon")
    assert m.polygon_hint_text() == "Click to add points - double-click to finish"
    m.grab()
    m.set_mode("pan")
    assert m.polygon_hint_text() == ""


def test_double_click_finishes_the_polygon_with_the_clicked_spot_as_last_corner():
    m = SiteMap(theme="Dark Navy")
    _view(m)
    got = []
    m.regionChanged.connect(got.append)
    m.set_mode("polygon")
    _click(m, -3.0, -2.0)
    _click(m, 3.0, -2.0)
    # a real double-click: press, release, double-click event, release
    p = m.lonlat_to_widget(0.0, 3.0).toPoint()
    QTest.mouseDClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, p)
    assert got and got[-1].kind == rm.KIND_POLYGON
    ring = got[-1].rings[0]
    assert len(ring) == 3 and (round(ring[2][0]), round(ring[2][1])) == (0, 3)
    assert m.polygon_draft() == []


def test_real_platform_double_click_sequence_press_release_dblclick_release():
    from qtpy.QtGui import QMouseEvent
    m = SiteMap()
    _view(m)
    got = []
    m.regionChanged.connect(got.append)
    m.set_mode("polygon")
    _click(m, -3.0, -2.0)
    _click(m, 3.0, -2.0)
    pos = m.lonlat_to_widget(0.0, 3.0)
    glob = QPointF(m.mapToGlobal(pos.toPoint()))
    T = QMouseEvent.Type

    def ev(kind, down):
        return QMouseEvent(kind, pos, glob, Qt.MouseButton.LeftButton if kind != T.MouseButtonRelease else Qt.MouseButton.LeftButton,
                           Qt.MouseButton.LeftButton if down else Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier)
    m.mousePressEvent(ev(T.MouseButtonPress, True))
    m.mouseReleaseEvent(ev(T.MouseButtonRelease, False))
    m.mouseDoubleClickEvent(ev(T.MouseButtonDblClick, True))
    m.mouseReleaseEvent(ev(T.MouseButtonRelease, False))
    assert got and len(got[-1].rings[0]) == 3                               # three corners, none lost, none doubled
    assert (round(got[-1].rings[0][2][0]), round(got[-1].rings[0][2][1])) == (0, 3)


def test_double_click_with_too_few_points_keeps_drawing():
    m = SiteMap()
    _view(m)
    m.set_mode("polygon")
    p = m.lonlat_to_widget(1.0, 1.0).toPoint()
    QTest.mouseDClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, p)
    assert m.region() is None and len(m.polygon_draft()) <= 1


def test_finished_polygon_has_vertex_handles_that_move_and_edges_that_take_a_new_corner():
    m = SiteMap()
    _view(m)
    reg = rs.make_region("hexagon", (-4.0, -3.0, 4.0, 3.0), [(0.0, 0.0)])
    m.set_region(reg)
    m.set_mode("region")
    got = []
    m.regionChanged.connect(got.append)
    vx, vy = reg.rings[0][0]
    a = m.lonlat_to_widget(vx, vy).toPoint()
    b = m.lonlat_to_widget(vx + 1.0, vy + 0.5).toPoint()
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    from qtpy.QtGui import QMouseEvent
    m.mouseMoveEvent(QMouseEvent(QMouseEvent.Type.MouseMove, QPointF(b), QPointF(m.mapToGlobal(b)), Qt.MouseButton.NoButton,
                                 Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier))
    m.mouseReleaseEvent(QMouseEvent(QMouseEvent.Type.MouseButtonRelease, QPointF(b), QPointF(m.mapToGlobal(b)),
                                    Qt.MouseButton.LeftButton, Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))
    assert got and got[-1].rings[0][0] != reg.rings[0][0]
    n = len(m.region().rings[0])
    (x1, y1), (x2, y2) = m.region().rings[0][1], m.region().rings[0][2]
    mid = m.lonlat_to_widget((x1 + x2) / 2.0, (y1 + y2) / 2.0).toPoint()
    QTest.mouseDClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, mid)
    assert len(m.region().rings[0]) == n + 1


def test_region_label_is_shown_on_the_map():
    m = SiteMap(theme="Dark Navy")
    _view(m)
    assert m.region_label_text() == "Ecological plausibility search area (GBIF query region) - be generous"
    blank = m.grab().toImage()
    m.set_region(rs.make_region("rectangle", (-5.0, -3.0, 5.0, 3.0)))
    assert m.grab().toImage() != blank


# ------------------------------------------------------------------------------------------------ the page

def _sheet():
    cols = ["library_id", "sample_id", "platform", "r1_path", "latitude", "longitude", "age_BP"]
    rows = [["L1", "S1", "NovaSeqX", "/x/a_R1.fastq.gz", "56.5", "-127.0", "9000"],
            ["L2", "S2", "MiSeq", "/x/b_R1.fastq.gz", "57.0", "-128.0", "9500"]]
    return Sheet(columns=cols, rows=rows, edited=False, source=None)


@pytest.fixture
def page():
    p = MapPage()
    p.set_model(SheetModel(_sheet()))
    p.set_state(WizardState(workflow="batch", name="demo"))
    p.resize(1200, 800)
    p.show()
    QApplication.processEvents()
    yield p
    p.close()


def test_region_group_and_map_carry_the_search_area_label(page):
    from qtpy.QtWidgets import QLabel
    texts = [lab.text() for lab in page.findChildren(QLabel)]
    assert "Ecological plausibility search area (GBIF query region) - be generous" in texts
    assert 0 < len(page.region_title.toolTip()) <= 200


def test_shape_picker_lists_the_shapes_with_rectangle_default(page):
    items = [page.shape_combo.itemData(i) for i in range(page.shape_combo.count())]
    assert items == list(rs.SHAPES) and page.shape_combo.currentData() == "rectangle"
    assert 0 < len(page.shape_combo.toolTip()) <= 200 and 0 < len(page.shape_button.toolTip()) <= 200


def test_rectangle_is_the_default_region_and_make_shape_rectangle_keeps_a_box(page):
    assert page.current_region().kind == rm.KIND_BBOX and not page.region_is_manual()
    reg = page.apply_shape("rectangle")
    assert reg.kind == rm.KIND_BBOX and page.region_is_manual()


@pytest.mark.parametrize("kind", ["ellipse", "triangle", "hexagon"])
def test_make_shape_around_the_samples_and_realm_buffer_survive(page, kind):
    page.realm.setCurrentIndex(rm.REALMS.index("terrestrial"))
    page.buffer.setValue(20.0)
    reg = page.apply_shape(kind)
    assert reg.kind == rm.KIND_POLYGON and page.region_is_manual()
    for s in page._samples:
        assert rm._point_in_ring((s.lon, s.lat), reg.rings[0])
    assert page.current_region().realm == "terrestrial" and page.current_region().coastal_buffer_km == 20.0
    assert page.map.mode() == "region"                                       # handles are active: the shape is editable
    assert page.map.region().kind == rm.KIND_POLYGON
    assert all(not e.isEnabled() for e in page.edges.values())               # polygons are edited on the map, not by edges


def test_free_polygon_choice_starts_the_polygon_tool_with_its_hint(page):
    assert page.apply_shape("free") is None
    assert page.map.mode() == "polygon" and page.map.polygon_hint_text() == rs.FREE_HINT
    assert rs.FREE_HINT in page.status.text()
    page.map._draft = [(-128.0, 56.0), (-126.0, 56.0), (-127.0, 58.0)]
    assert page.map.finish_polygon()
    assert page.current_region().kind == rm.KIND_POLYGON and page.map.mode() == "region"


def test_make_shape_without_samples_says_so():
    p = MapPage()
    p.set_state(WizardState(workflow="batch", name="demo"))
    assert p.apply_shape("ellipse") is None and "Place at least one sample" in p.status.text()
    p.close()


def test_shape_region_is_saved_in_state_and_the_region_file(page, tmp_path):
    page.apply_shape("hexagon")
    page.get_state(page._state)
    saved = page._state.wizard_ui["map_region"]
    assert saved["kind"] == "polygon" and len(saved["rings"][0]) == 6
    f = tmp_path / "r.json"
    assert page.save_region_to(str(f))
    back = rm.region_from_file(str(f))
    assert back.kind == rm.KIND_POLYGON and back.signature() == page.current_region().signature()


# ------------------------------------------------------------------------------------------------ the map-data reader

def _snapshot():
    reg = rs.make_region("hexagon", (-128.0, 56.0, -126.0, 57.0), [(-127.0, 56.5)], realm="marine", coastal_buffer_km=12.0)
    reg.mask = [[(-127.5, 56.2), (-126.5, 56.2), (-127.0, 56.8)]]
    samples = [{"name": "S1", "lat": 56.5, "lon": -127.0, "age_years": 9000.0}, {"name": "S2", "lat": 57.0, "lon": -128.0}]
    return rm.site_geo_snapshot(samples, [reg]), reg


def test_snapshot_round_trips_through_the_reader():
    snap, reg = _snapshot()
    geo = mapdata.loads(json.dumps(snap))
    assert geo.version == 1 and [s.name for s in geo.samples] == ["S1", "S2"] and geo.samples[0].age_years == 9000.0
    r = geo.region()
    assert r.kind == "polygon" and r.realm == "marine" and r.coastal_buffer_km == 12.0 and r.mask == reg.mask
    assert r.signature() == reg.signature() == snap["regions"][0]["signature"]
    assert geo.to_dict()["regions"][0]["signature"] == reg.signature()
    ext = geo.extent()
    assert ext[0] <= -128.0 and ext[2] >= -126.0 and ext[1] <= 56.0 and ext[3] >= 57.0
    assert mapdata.loads(geo.dumps()).to_dict() == geo.to_dict()


def test_reader_accepts_a_plain_regions_file_and_ignores_unknown_keys(tmp_path):
    reg = rs.make_region("rectangle", (1.0, 2.0, 3.0, 4.0))
    f = tmp_path / "regions.json"
    f.write_text(rm.dumps_regions([reg]))
    geo = mapdata.load_site_geo(f)
    assert geo.samples == [] and geo.region().kind == "bbox"
    snap, _ = _snapshot()
    snap["future_key"] = {"x": 1}
    snap["samples"][0]["colour"] = "red"
    assert len(mapdata.from_dict(snap).samples) == 2


def test_reader_rejects_bad_and_newer_documents(tmp_path):
    with pytest.raises(ValueError):
        mapdata.loads("not json")
    with pytest.raises(ValueError):
        mapdata.from_dict({"hello": 1})
    with pytest.raises(ValueError):
        mapdata.from_dict({"version": 2, "samples": []})
    with pytest.raises(ValueError):
        mapdata.from_dict([1, 2])                                           # type: ignore[arg-type]
    geo = mapdata.from_dict({"samples": [{"name": "bad", "lat": 95, "lon": 0}, {"name": "ok", "lat": 1, "lon": 2}]})
    assert [s.name for s in geo.samples] == ["ok"]
    with pytest.raises(OSError):
        mapdata.load_site_geo(tmp_path / "missing.json")


def test_reader_reads_the_fillet_meta_table(tmp_path):
    snap, reg = _snapshot()
    f = tmp_path / "run.fillet"
    con = sqlite3.connect(f)
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
    con.execute("INSERT INTO meta VALUES(?,?)", (mapdata.META_KEY, json.dumps(snap)))
    con.commit()
    con.close()
    geo = mapdata.load_site_geo(f)
    assert geo.region().signature() == reg.signature() and len(geo.samples) == 2
    old = tmp_path / "old.fillet"                                           # a file written before the snapshot existed
    con = sqlite3.connect(old)
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
    con.commit()
    con.close()
    assert mapdata.load_site_geo(old) is None
    bare = tmp_path / "bare.fillet"
    sqlite3.connect(bare).close()
    assert mapdata.load_site_geo(bare) is None


def test_combine_reads_sheet_columns_and_a_region_file(tmp_path):
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample_id\tlatitude\tlongitude\tage_BP\nA\t56.5\t-127\t9000\nB\t\t\t\nC\t200\t0\t1\nD\t57\t-128\t\n")
    regions = tmp_path / "x.plausibility_region.json"
    regions.write_text(rm.dumps_regions([rs.make_region("ellipse", (-128, 56, -126, 57), [(-127, 56.5)])]))
    geo = mapdata.combine(str(sheet), str(regions))
    assert [s.name for s in geo.samples] == ["A", "D"] and geo.region().kind == "polygon"
    assert mapdata.combine(None, None).extent() is None
    csv_sheet = tmp_path / "s.csv"
    csv_sheet.write_text("library_id,lat,lon\nL1,1.5,2.5\n")
    assert mapdata.samples_from_sheet(str(csv_sheet))[0].lon == 2.5
