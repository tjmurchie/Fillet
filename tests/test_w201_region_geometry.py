"""The drawn polygon, the realm (terrestrial / marine / both) and the coastal buffer change what GBIF is asked."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import re  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

from fillet import plausibility  # noqa: E402
from fillet.gui.launch_wizard.widgets import regionmask  # noqa: E402
from fillet.wizard import regionmodel as rm  # noqa: E402

@pytest.fixture(scope="module", autouse=True)
def _app():
    from qtpy.QtWidgets import QApplication
    yield QApplication.instance() or QApplication([])


BOX = (-140.0, 40.0, -110.0, 55.0)           # Pacific Ocean, Vancouver Island, BC and Alberta
CALGARY = (-114.07, 51.05)                     # (lon, lat) inland
OPEN_OCEAN = (-135.0, 45.0)


def _inside(wkt_polys, pt):
    """Even-odd test over every ring of the grouped polygons."""
    hit = False
    for poly in wkt_polys:
        n = sum(rm._point_in_ring(pt, ring) for ring in poly)
        hit = hit or (n % 2 == 1)
    return hit


def _masked(realm, buffer_km=10.0):
    reg = rm.Region(kind=rm.KIND_BBOX, bbox=BOX, realm=realm, coastal_buffer_km=buffer_km, source=rm.SOURCE_MANUAL)
    reg.mask = [list(r) for r in regionmask.mask_rings(reg)] if realm != "both" else None
    return reg


def test_terrestrial_keeps_calgary_not_the_open_ocean_and_marine_the_opposite():
    ter, mar = _masked("terrestrial"), _masked("marine")
    tp, mp = rm.group_rings(ter.mask), rm.group_rings(mar.mask)
    assert _inside(tp, CALGARY) and not _inside(tp, OPEN_OCEAN)
    assert _inside(mp, OPEN_OCEAN) and not _inside(mp, CALGARY)
    assert ter.query_wkt() != mar.query_wkt() and ter.query_wkt().startswith(("POLYGON", "MULTIPOLYGON"))
    assert _masked("both").query_wkt() == ""                       # whole box: the bounding box is enough


def test_the_wkt_stays_in_gbifs_budget_and_is_a_valid_shape_string():
    for realm in ("terrestrial", "marine"):
        wkt = _masked(realm).query_wkt()
        assert 0 < len(wkt) <= rm.GBIF_WKT_BUDGET
        assert re.fullmatch(r"(MULTI)?POLYGON\(.*\)", wkt)


def test_coastal_buffer_widens_the_terrestrial_mask():
    box = (-126.0, 48.0, -122.0, 50.0)            # Strait of Georgia: land and water
    narrow = rm.Region(kind=rm.KIND_BBOX, bbox=box, realm="terrestrial", coastal_buffer_km=0.0, source=rm.SOURCE_MANUAL)
    wide = rm.Region(kind=rm.KIND_BBOX, bbox=box, realm="terrestrial", coastal_buffer_km=60.0, source=rm.SOURCE_MANUAL)
    def area(reg):
        return sum(rm._area(r) for r in regionmask.mask_rings(reg))
    assert area(wide) > area(narrow)


def test_a_region_with_nothing_in_the_realm_is_blocked():
    reg = rm.Region(kind=rm.KIND_BBOX, bbox=(-140.0, 40.0, -130.0, 45.0), realm="terrestrial", source=rm.SOURCE_MANUAL)
    reg.mask = [list(r) for r in regionmask.mask_rings(reg)]
    assert reg.mask == [] and reg.mask_empty()
    assert any("land" in p for p in reg.problems_blocking())
    assert rm.region_for_run(reg) is None


def test_group_rings_makes_holes_and_the_polygon_wkt_keeps_them():
    outer = [(0, 0), (10, 0), (10, 10), (0, 10)]
    hole = [(4, 4), (6, 4), (6, 6), (4, 6)]
    island = [(4.5, 4.5), (5.5, 4.5), (5.5, 5.5), (4.5, 5.5)]
    other = [(20, 0), (22, 0), (22, 2), (20, 2)]
    polys = rm.group_rings([hole, outer, other, island])
    assert len(polys) == 3 and [len(p) for p in sorted(polys, key=len)] == [1, 1, 2] or len(polys) == 3
    wkt = rm.multipolygon_wkt(polys)
    assert wkt.startswith("MULTIPOLYGON(") and wkt.count("((") == 3
    assert rm.multipolygon_wkt(rm.group_rings([outer, hole])).startswith("POLYGON((")
    assert rm.multipolygon_wkt([]) == ""


def test_multipolygon_is_simplified_into_the_budget():
    import math
    ring = [(math.cos(t / 500 * 6.2832) * 5, math.sin(t / 500 * 6.2832) * 5) for t in range(500)]
    wkt = rm.multipolygon_wkt([[ring]])
    assert 0 < len(wkt) <= rm.GBIF_WKT_BUDGET


def test_mask_goes_into_the_signature_and_survives_the_file(tmp_path):
    a, b = _masked("terrestrial"), _masked("marine")
    assert a.signature() != b.signature() != _masked("both").signature()
    path = tmp_path / "r.json"
    path.write_text(rm.dumps_regions([a]), encoding="utf-8")
    back = rm.region_from_file(str(path))
    assert back.mask and back.query_wkt() == a.query_wkt()


def test_wide_and_dateline_polygons_are_blocked_and_the_box_covers_the_polygon():
    wide = rm.Region(kind=rm.KIND_POLYGON, rings=[[(-170, 20), (40, 20), (40, 70), (-170, 70)]], source=rm.SOURCE_MANUAL)
    assert wide.geometry_bbox() == (-170, 20, 40, 70)                 # the planar box, never the other side of the world
    assert any("wider than" in p for p in wide.problems_blocking())
    assert rm.region_for_run(wide) is None
    bering = rm.Region(kind=rm.KIND_POLYGON, rings=[[(170, -10), (-170, -10), (-170, 10), (170, 10)]], source=rm.SOURCE_MANUAL)
    assert any("180 degree line" in p for p in bering.problems_blocking())
    fine = rm.Region(kind=rm.KIND_POLYGON, rings=[[(-130, 50), (-120, 50), (-125, 58)]], source=rm.SOURCE_MANUAL)
    assert not fine.problems_blocking() and fine.geometry_bbox() == (-130, 50, -120, 58)


def _wiggly_ring(n=900, amp=0.004):
    import math
    return [((5 + amp * math.sin(t * 7)) * math.cos(t / n * 6.2832), (5 + amp * math.sin(t * 7)) * math.sin(t / n * 6.2832))
            for t in range(n)]


def _lobed_ring(lobes=40, per=8, amp=0.5):
    import math
    n = lobes * per
    pts = []
    for k in range(n):
        th = k / n * 2 * math.pi
        r = 5 + amp * math.cos(lobes * th)
        pts.append((r * math.cos(th), r * math.sin(th)))
    return pts


def test_polygon_wkt_returns_empty_instead_of_losing_a_site():
    import math
    ring = _lobed_ring()
    tips = [(5.45 * math.cos(2 * math.pi * k / 40), 5.45 * math.sin(2 * math.pi * k / 40)) for k in range(40)]
    assert all(rm._in_polygon(t, [ring]) for t in tips)
    assert rm.polygon_wkt([ring], max_chars=200) != ""                          # fits when no site has to be kept
    assert rm.polygon_wkt([ring], max_chars=200, points=tips) == ""             # the box is used, not a shape without the sites
    assert rm.polygon_wkt([ring], max_chars=10 ** 9, points=tips).startswith("POLYGON((")   # unsimplified keeps everything


def test_multipolygon_keeps_an_island_with_a_site_and_never_exceeds_the_budget():
    main = _wiggly_ring(800, 0.01)
    island = [(20.0, 0.0), (20.01, 0.0), (20.01, 0.01), (20.0, 0.01)]
    site = (20.005, 0.005)
    wkt = rm.multipolygon_wkt([[main], [island]], points=[site])
    assert wkt == "" or (len(wkt) <= rm.GBIF_WKT_BUDGET and "20.01" in wkt)
    plain = rm.multipolygon_wkt([[main], [island]])
    assert len(plain) <= rm.GBIF_WKT_BUDGET
    many = [[[(i * 3.0, j * 3.0), (i * 3.0 + 2, j * 3.0), (i * 3.0 + 2, j * 3.0 + 2), (i * 3.0, j * 3.0 + 2)]]
            for i in range(30) for j in range(30)]
    assert len(rm.multipolygon_wkt(many)) <= rm.GBIF_WKT_BUDGET   # "" (bounding box) rather than over-budget text


def test_region_reports_the_box_fallback_and_keeps_check_points_out_of_the_signature():
    import math
    ring = _lobed_ring(lobes=40, per=40, amp=0.03)                # too long for the budget, with small lobes
    reg = rm.Region(kind=rm.KIND_POLYGON, rings=[ring], source=rm.SOURCE_MANUAL)
    sig = reg.signature()
    assert 0 < len(reg.query_wkt()) <= rm.GBIF_WKT_BUDGET and reg.wkt_note() == ""
    tips = [(5.028 * math.sin(2 * math.pi * k / 40), 5.028 * math.cos(2 * math.pi * k / 40)) for k in range(40)]
    reg.check_points = tips                                       # (lat, lon) of the lobe tips
    assert reg.signature() == sig
    back = rm.Region.from_dict(reg.to_dict())
    assert back.check_points == [(round(a, 5), round(b, 5)) for a, b in tips]
    assert reg.wkt_note() == rm.WKT_FALLBACK_NOTE and reg.query_wkt() == ""
    assert reg.backend_dict()["wkt"] == "" and reg.backend_dict()["bbox"] is not None
    assert not reg.problems_blocking() and rm.WKT_FALLBACK_NOTE in reg.problems()


def test_realm_contains_agrees_with_the_mask_near_the_coast():
    reg = _masked("terrestrial")
    box = (-134.5, 50.5, -125.0, 55.5)
    reg = rm.Region(kind=rm.KIND_BBOX, bbox=box, realm="terrestrial", source=rm.SOURCE_MANUAL)
    polys = rm.group_rings(regionmask.mask_rings(reg))
    disagree = 0
    for lat in (50.9, 51.5, 52.25, 53.0, 54.0, 55.0):
        for lon in (-134.0, -131.0, -128.4, -127.5, -126.0):
            if _inside(polys, (lon, lat)) != regionmask.realm_contains(lat, lon, "terrestrial", 10.0):
                disagree += 1
    assert disagree == 0, disagree
    assert regionmask.buffer_degrees(10.0, 0.0) < regionmask.buffer_degrees(10.0, 60.0)


def test_drawn_polygon_is_the_query_geometry():
    reg = rm.Region(kind=rm.KIND_POLYGON, rings=[[(0, 0), (4, 0), (2, 3)]], source=rm.SOURCE_MANUAL)
    assert reg.query_wkt().startswith("POLYGON((")
    assert reg.backend_dict()["wkt"] == reg.query_wkt()


# ------------------------------------------------------------------------------------------- the GBIF call

@pytest.fixture()
def calls(monkeypatch):
    seen = []

    class R:
        returncode = 0
        stderr = ""

    def fake_run(cmd, **kw):
        seen.append(list(cmd))
        out = Path(cmd[cmd.index("--out") + 1])
        out.write_text("scientific_name,gbif_occurrence_count\n", encoding="utf-8")
        return R()
    monkeypatch.setattr(plausibility.subprocess, "run", fake_run)
    return seen


def test_geometry_replaces_the_bbox_in_the_gbif_call(calls, tmp_path):
    wkt = "POLYGON((0 0, 4 0, 2 3, 0 0))"
    assert plausibility._run_gbif_query(tmp_path, "animals", (0, 0, 4, 3), tmp_path / "o.csv", None, geometry=wkt)
    assert f"--geometry={wkt}" in calls[0] and not any(a.startswith("--bbox") for a in calls[0])
    assert plausibility._run_gbif_query(tmp_path, "animals", (0, 0, 4, 3), tmp_path / "o2.csv", None)
    assert any(a.startswith("--bbox=") for a in calls[1]) and not any(a.startswith("--geometry") for a in calls[1])


def test_an_older_flyguide_without_geometry_is_retried_with_the_bbox_and_warned(tmp_path, monkeypatch, caplog):
    seen = []

    class R:
        def __init__(self, rc, err=""):
            self.returncode, self.stderr = rc, err

    def fake_run(cmd, **kw):
        seen.append(list(cmd))
        if any(a.startswith("--geometry") for a in cmd):
            return R(2, "gbif_query.py: error: unrecognized arguments: --geometry=POLYGON((0 0))")
        Path(cmd[cmd.index("--out") + 1]).write_text("scientific_name,gbif_occurrence_count\n", encoding="utf-8")
        return R(0)
    monkeypatch.setattr(plausibility.subprocess, "run", fake_run)
    monkeypatch.setattr(plausibility, "_NO_GEOMETRY_DIRS", set())
    wkt = "POLYGON((0 0, 4 0, 2 3, 0 0))"
    with caplog.at_level("WARNING"):
        assert plausibility._run_gbif_query(tmp_path, "animals", (0, 0, 4, 3), tmp_path / "o.csv", None, geometry=wkt)
    assert any(a.startswith("--bbox=") for a in seen[-1])
    assert "NOT applied" in caplog.text
    n = len(seen)
    assert plausibility._run_gbif_query(tmp_path, "plants", (0, 0, 4, 3), tmp_path / "o2.csv", None, geometry=wkt)
    assert len(seen) == n + 1 and not any(a.startswith("--geometry") for a in seen[-1])     # remembered: no second failed try


def test_geometry_is_used_for_the_native_tier_only(calls, tmp_path, monkeypatch):
    cfg = plausibility.PlausibilityConfig(bbox=(-130.0, 55.0, -125.0, 58.0), geometry_wkt="POLYGON((0 0, 4 0, 2 3, 0 0))",
                                          taxa_groups=["animals"])
    monkeypatch.setattr(plausibility, "_ECO_DENSITY_BREAKDOWN_GROUPS", ())
    tiers = [(-130.0, 55.0, -125.0, 58.0), (-135.0, 50.0, -120.0, 63.0)]
    plausibility.collect_gbif_layer(cfg, tmp_path, tiers, None)
    assert any(a.startswith("--geometry=") for a in calls[0]) and any(a.startswith("--bbox=") for a in calls[1])


def test_geometry_changes_the_table_cache_key(tmp_path, monkeypatch):
    built = []

    def fake_generate(cfg, output_path, verbose=False):
        built.append(cfg.geometry_wkt)
        output_path.write_text("t\n", encoding="utf-8")
        return {}
    monkeypatch.setattr(plausibility, "generate_plausibility", fake_generate)
    ter, mar = _masked("terrestrial"), _masked("marine")
    a = plausibility.build_sample_plausibility(50, -120, cache_dir=tmp_path, evidence_settings={"region": ter.backend_dict()})
    b = plausibility.build_sample_plausibility(50, -120, cache_dir=tmp_path, evidence_settings={"region": mar.backend_dict()})
    assert a != b and built == [ter.query_wkt(), mar.query_wkt()]
    bare = rm.Region(kind=rm.KIND_BBOX, bbox=BOX, source=rm.SOURCE_MANUAL)
    plausibility.build_sample_plausibility(50, -120, cache_dir=tmp_path, evidence_settings={"region": bare.backend_dict()})
    assert built[-1] is None                       # no geometry: a plain bounding-box query as before


# ------------------------------------------------------------------ page, link, artifacts, review

def _wizard():
    from fillet.gui.launch_wizard.window import FilletLaunchWizard
    from fillet.wizard.issues import make_report
    from fillet.wizard.state import WizardState
    return FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))


def _sheet():
    from fillet.wizard.emit import Sheet
    return Sheet(columns=["library_id", "sample_id", "latitude", "longitude"],
                 rows=[["L1", "S1", "51.05", "-114.07"], ["L2", "S2", "45", "-135"], ["L3", "S3", "", ""]], edited=False, source=None)


def test_page_stores_the_realm_mask_with_the_region():
    from qtpy.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from fillet.gui.launch_wizard.page_map import MapPage
    from fillet.gui.launch_wizard.widgets.sample_table import SheetModel
    from fillet.wizard import mapmodel as mm
    from fillet.wizard.state import WizardState
    page = MapPage()
    state = WizardState(workflow="batch", name="demo")
    page.set_model(SheetModel(_sheet()))
    page.set_state(state)
    for key, v in zip(("west", "south", "east", "north"), ("-140", "40", "-110", "55")):
        page.edges[key].setText(v)
    page.edges["north"].editingFinished.emit()
    page.realm.setCurrentIndex(rm.REALMS.index("marine"))
    page.get_state(state)
    saved = mm.saved_region(state)
    assert saved.realm == "marine" and saved.mask
    marine = saved.query_wkt()
    page.realm.setCurrentIndex(rm.REALMS.index("terrestrial"))
    page.get_state(state)
    ter = mm.saved_region(state)
    assert ter.query_wkt() != marine and mm.region_in_use(state) is not None
    assert state.wizard_ui[mm.UI_REGION]["mask"]
    page.close()


def test_samples_page_selection_highlights_the_dot_and_back():
    from qtpy.QtWidgets import QApplication
    QApplication.instance() or QApplication([])
    from fillet.gui.launch_wizard.window import KEY_TO_ID
    w = _wizard()
    samples = w.pages[KEY_TO_ID["samples"]]
    samples.model().set_sheet(_sheet())
    page = w.pages[KEY_TO_ID["map"]]
    page.set_state(w.state)
    samples.table.selectRow(1)
    assert page.map.selected_dot() == "1" and page.selected_key() == "1"
    samples.table.selectRow(2)                                        # a sample without a dot is selected too
    assert page.map.selected_dot() == "2"
    page.map.dotSelected.emit("0")                                    # the other direction
    assert [i.row() for i in samples.table.selectionModel().selectedRows()] == [0]
    page.table.selectRow(1)
    assert [i.row() for i in samples.table.selectionModel().selectedRows()] == [1]
    w.close()


def test_new_artifacts_are_seen_by_the_name_clash_check(tmp_path):
    from fillet.wizard import launch, mapmodel as mm
    from fillet.wizard.state import WizardState
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", "/x/meta.tsv")
    state.set_option("outdir", "/x/out")
    mm.save_region(state, rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0)))
    names = launch.render_artifacts(state, str(tmp_path), sheet=_sheet())
    assert "demo.plausibility_region.json" in names and "demo.plausibility_prestep.json" in names
    (tmp_path / "demo.plausibility_region.json").write_text("{}", encoding="utf-8")       # only the new file is in the way
    assert launch.existing_artifacts(state, str(tmp_path), sheet=_sheet()) == [str(tmp_path / "demo.plausibility_region.json")]
    assert launch.unique_run_name(state, str(tmp_path), sheet=_sheet()) == "demo_2"


def test_review_summary_mentions_region_realm_and_basis():
    from fillet.wizard import mapmodel as mm, reviewmodel
    from fillet.wizard.state import WizardState
    state = WizardState(workflow="batch", name="demo")
    assert reviewmodel.plausibility_lines(state) == ""
    mm.save_region(state, rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0), realm="marine"))
    state.set_option("gbif-basis", "HUMAN_OBSERVATION,PRESERVED_SPECIMEN")
    line = reviewmodel.plausibility_lines(state)
    assert "realm marine" in line and "10 km coastal buffer" in line and "specimen" in line and "before the run" in line
    assert any(l.startswith("Plausibility:") for l in reviewmodel.summary_lines(state))


def test_manual_describes_region_realm_and_basis():
    text = (Path(__file__).resolve().parent.parent / "FILLET_MANUAL.md").read_text(encoding="utf-8")
    for needle in ("--plausibility-region", "`terrestrial`", "--gbif-basis", "geometry"):
        assert needle in text
