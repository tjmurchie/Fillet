"""Tests for fillet.palaeo_geo -- point-level palaeo plausibility (synthetic data only)."""
from __future__ import annotations

import math
import random

import pytest

from fillet import palaeo_geo as pg
from fillet.taxonomy import Taxon, Taxonomy

DAWSON = (64.06, -139.43)
NOME = (64.5, -165.4)


def _tax() -> Taxonomy:
    rows = [
        ("1", "1", "no rank", "root"),
        ("2", "1", "superkingdom", "Eukaryota"),
        ("10", "2", "kingdom", "Metazoa"),
        ("11", "10", "phylum", "Chordata"),
        ("12", "11", "clade", "Vertebrata"),
        ("13", "12", "class", "Mammalia"),
        ("14", "12", "clade", "Sauropsida"),
        ("15", "14", "class", "Aves"),
        ("16", "12", "class", "Actinopterygii"),
        ("20", "2", "kingdom", "Viridiplantae"),
        ("21", "20", "phylum", "Streptophyta"),
        ("100", "13", "family", "Rhinocerotidae"),
        ("101", "100", "genus", "Coelodonta"),
        ("102", "101", "species", "Coelodonta antiquitatis"),
        ("110", "13", "family", "Elephantidae"),
        ("111", "110", "genus", "Mammuthus"),
        ("112", "111", "species", "Mammuthus primigenius"),
        ("113", "111", "species", "Mammuthus columbi"),
        ("120", "13", "family", "Hominidae"),
        ("121", "120", "genus", "Homo"),
        ("122", "121", "species", "Homo sapiens"),
        ("130", "13", "family", "Canidae"),
        ("131", "130", "genus", "Canis"),
        ("132", "131", "species", "Canis lupus"),
        ("133", "132", "subspecies", "Canis lupus familiaris"),
        ("140", "13", "family", "Bovidae"),
        ("141", "140", "genus", "Bison"),
        ("142", "141", "species", "Bison priscus"),
        ("150", "13", "family", "Mylodontidae"),
        ("151", "150", "genus", "Mylodon"),
        ("152", "151", "species", "Mylodon darwinii"),
        ("160", "13", "family", "Felidae"),
        ("161", "160", "genus", "Panthera"),
        ("162", "161", "species", "Panthera leo"),
        ("163", "162", "subspecies", "Panthera leo atrox"),
        ("170", "14", "family", "Alligatoridae"),
        ("171", "170", "genus", "Alligator"),
        ("172", "171", "species", "Alligator mississippiensis"),
        ("180", "13", "family", "Cervidae"),
        ("181", "180", "genus", "Rangifer"),
        ("182", "181", "species", "Rangifer tarandus"),
        ("200", "15", "family", "Anatidae"),
        ("201", "200", "genus", "Anas"),
        ("202", "201", "species", "Anas acuta"),
        ("220", "15", "family", "Corvidae"),
        ("221", "220", "genus", "Corvus"),
        ("222", "221", "species", "Corvus corax"),
        ("223", "221", "species", "Corvus monedula"),
        ("230", "15", "family", "Sulidae"),
        ("231", "230", "genus", "Morus"),
        ("232", "231", "species", "Morus bassanus"),
        ("300", "13", "order", "Cetacea"),
        ("302", "300", "genus", "Balaena"),
        ("303", "302", "species", "Balaena mysticetus"),
        ("410", "21", "family", "Moraceae"),
        ("411", "410", "genus", "Morus"),
        ("412", "411", "species", "Morus alba"),
        ("420", "21", "family", "Pinaceae"),
        ("421", "420", "genus", "Picea"),
        ("422", "421", "species", "Picea glauca"),
        ("500", "13", "family", "Ursidae"),
        ("501", "500", "genus", "Ursus"),
        ("502", "501", "species", "Ursus spelaeus"),
        ("17", "12", "class", "Amphibia"),
        ("190", "13", "family", "Sciuridae"),
        ("191", "190", "genus", "Urocitellus"),
        ("192", "191", "species", "Urocitellus parryii"),
        ("193", "191", "species", "Urocitellus undulatus"),
        ("423", "421", "species", "Picea abies"),
        ("700", "14", "family", "Cheloniidae"),
        ("701", "700", "genus", "Chelonia"),
        ("702", "701", "species", "Chelonia mydas"),
        ("720", "17", "genus", "Rana"),
        ("721", "720", "species", "Rana temporaria"),
        ("800", "10", "class", "Insecta"),
        ("801", "800", "genus", "Chironomus"),
        ("802", "801", "subgenus", "Chironomus"),
        ("803", "802", "species", "Chironomus plumosus"),
        ("810", "13", "genus", "Xenogen"),
        ("811", "421", "section", "Xenogen"),
        ("820", "13", "order", "Chiroptera"),
        ("821", "820", "genus", "Tadarida"),
        ("822", "821", "species", "Tadarida brasiliensis"),
        ("830", "130", "genus", "Vulpes"),
        ("831", "830", "species", "Vulpes velox"),
        ("832", "830", "species", "Vulpes rueppellii"),
        ("833", "830", "species", "Vulpes sp. ABC1"),
        ("600", "13", "family", "Testidae"),
        ("601", "600", "genus", "Testgen"),
        ("602", "601", "species", "Testgen magnus"),
        ("603", "601", "species", "Testgen magnum"),
    ]
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in rows})


@pytest.fixture(scope="module")
def tax():
    return _tax()


@pytest.fixture(scope="module")
def index(tax):
    return pg.NameIndex(tax, {"elephas primigenius": {"112"}, "spermophilus undulatus": {"193"},
                              "citellus undulatus": {"193"}})


def _dest(lat, lon, bearing, dist_km):
    """Great-circle destination point."""
    r = dist_km / pg.EARTH_RADIUS_KM
    b = math.radians(bearing)
    p1, l1 = math.radians(lat), math.radians(lon)
    p2 = math.asin(math.sin(p1) * math.cos(r) + math.cos(p1) * math.sin(r) * math.cos(b))
    l2 = l1 + math.atan2(math.sin(b) * math.sin(r) * math.cos(p1), math.cos(r) - math.sin(p1) * math.sin(p2))
    return math.degrees(p2), (math.degrees(l2) + 540.0) % 360.0 - 180.0


def _site(latlon=DAWSON, r1u=300.0, age=20000.0):
    return pg.Site(lat=latlon[0], lon=latlon[1], r1u_km=r1u, age_years=age)


P = pg.GeoParams()


def _pt(lat, lon, certain=True, age_min=None, source="PBDB", extent=None, unc=0.0, key="X"):
    return pg.PalaeoPoint(key=key, lat=lat, lon=lon, extent=extent, unc_km=unc,
                          age_min=age_min, certain=certain, source=source)


def _far_us_cells(n, start=0):
    """n distinct 0.5-degree cells in the eastern USA (americas, > 3,000 km from Dawson)."""
    return [(30.25 + 0.5 * ((start + i) % 12), -90.25 + 0.5 * ((start + i) // 12)) for i in range(n)]


def _filler(site, n=30, landmass=None, name="Rangifer tarandus"):
    """n certain records of a filler taxon in distinct cells near the site (coverage)."""
    recs = []
    i = 0
    k = 0
    while len(recs) < n and k < 2000:
        lat, lon = _dest(site[0], site[1], (k * 37) % 360, 120 + 25 * (k % 40))
        k += 1
        if landmass and pg.landmass_of(lat, lon) != landmass:
            continue
        recs.append(pg.RawRecord(name=name, source="PBDB", lat=lat, lon=lon, age_min=20000.0))
        i += 1
    return recs


def _classify(records, index, site=DAWSON, r1u=300.0, age=20000.0, never=("Homo sapiens",),
              clades=None, groups=None, gated=(), aliases=(), gbif_loaded=True, params=None):
    resolver = pg.NameResolver(index, aliases)
    pool = pg.EvidencePool(resolver)
    for r in records:
        pool.add(r)
    ctx = pg.TaxonContext(index=index, never_implausible=list(never),
                          clade_reasons=clades if clades is not None else {"Cetacea": "marine",
                                                                            "Anatidae": "migratory_bird"},
                          groups_filter=groups)
    res = pg.classify_pool(pool.points_by_key(), pool.taxa, _site(site, r1u, age), params or P, ctx,
                           gated_source_prefixes=gated, gbif_layer_loaded=gbif_loaded)
    return res, resolver


def _rec(name, latlon, source="PBDB", age_min=20000.0, **kw):
    return pg.RawRecord(name=name, source=source, lat=latlon[0], lon=latlon[1], age_min=age_min, **kw)


# ---------------------------------------------------------------------------
# U4 landmass classes
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("lat,lon,expected", [
    (64.06, -139.43, "americas"),  # Dawson
    (64.5, -165.4, "americas"),  # Nome
    (64.27, -173.07, "afro_eurasia"),  # Chukotka
    (71.4, 179.6, "afro_eurasia"),  # Wrangel
    (52.9, 173.2, "americas"),  # Attu
    (55.2, 166.0, "afro_eurasia"),  # Commander Islands
    (70.0, -22.0, "americas"),  # East Greenland
    (64.1, -21.9, "iceland"),
    (53.35, -6.26, "afro_eurasia"),  # Dublin
    (-45.0, 169.0, "new_zealand"),  # Otago
    (-42.0, 147.0, "sahul"),  # Tasmania
    (-8.6, 121.0, "wallacea"),  # Flores
    (-2.0, 120.0, "wallacea"),  # Sulawesi
    (1.0, 114.0, "afro_eurasia"),  # Borneo
    (21.0, 105.8, "afro_eurasia"),  # Hanoi
    (10.0, 118.7, "afro_eurasia"),  # Palawan
    (-36.0, 140.5, "sahul"),
    (-5.0, 141.0, "sahul"),  # New Guinea
    (-20.0, 47.0, "madagascar"),
    (21.5, -79.0, "west_indies"),  # Cuba
    (25.8, -80.2, "americas"),  # Miami
    (-75.0, 0.0, "antarctica"),
    (-51.25, -72.5, "americas"),  # Patagonia
])
def test_landmass_classes(lat, lon, expected):
    assert pg.landmass_of(lat, lon) == expected


# ---------------------------------------------------------------------------
# U5 distances
# ---------------------------------------------------------------------------

class TestDistances:
    def test_haversine_one_degree_latitude(self):
        assert pg.great_circle_km(0.0, 0.0, 1.0, 0.0) == pytest.approx(111.2, abs=0.5)

    def test_antimeridian(self):
        assert pg.great_circle_km(65.0, 179.5, 65.0, -179.7) == pytest.approx(37.6, abs=1.0)

    def test_extent_containing_site_is_zero(self):
        assert pg.distance_to_extent(64.0, -139.0, (60.0, 70.0, -145.0, -130.0)) == 0.0

    def test_extent_outside_is_edge_distance(self):
        d = pg.distance_to_extent(64.0, -139.0, (66.0, 70.0, -145.0, -130.0))
        assert d == pytest.approx(pg.great_circle_km(64.0, -139.0, 66.0, -139.0), abs=0.01)

    def test_extent_across_antimeridian(self):
        assert pg.distance_to_extent(65.0, 179.0, (60.0, 70.0, 170.0, -170.0)) == 0.0
        d = pg.distance_to_extent(65.0, -160.0, (60.0, 70.0, 170.0, -170.0))
        assert d == pytest.approx(pg.great_circle_km(65.0, -160.0, 65.0, -170.0), abs=0.01)


# ---------------------------------------------------------------------------
# Radii / window / site
# ---------------------------------------------------------------------------

class TestSite:
    def test_yukon_radii(self):
        assert _site().radii(P) == (300.0, 750.0, 2100.0)

    def test_small_radius_gets_floors(self):
        assert _site(r1u=60.0).radii(P) == (300.0, 750.0, 1500.0)

    def test_large_radius_capped(self):
        assert _site(r1u=700.0).radii(P) == (700.0, 1750.0, 2500.0)

    def test_window_and_envelope(self):
        s = _site(age=20000.0)
        assert s.window_hi(P) == 40000.0
        assert s.far_envelope(P) == 120000.0
        assert _site(age=600.0).window_hi(P) == 15600.0

    def test_site_from_bbox_antimeridian(self):
        s = pg.site_from_bbox((178.0, 60.0, -176.0, 70.0), 0.0)
        assert s.lon == pytest.approx(-179.0)
        assert s.r1u_km == pytest.approx(5.0 * pg.KM_PER_DEGREE_LAT)


# ---------------------------------------------------------------------------
# Pollen / spore tiering
# ---------------------------------------------------------------------------

def _pollen(lat, lon, **kw):
    p = _pt(lat, lon, source="neotoma_raw:Neotoma", **kw)
    return pg.PalaeoPoint(**{**p.__dict__, "pollen": True})


P_POLLEN_OFF = pg.GeoParams(pollen_distance_factor=1.0, pollen_max_tier="native")


class TestPollenTiers:
    def test_pollen_only_at_100km_is_nearby_not_native(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        ev = pg.classify_points([_pollen(lat, lon)], _site(), P)
        assert ev.best_tier == 2 and ev.basis == "pollen"
        assert ev.pollen_downgraded and ev.pollen_capped
        assert ev.blocked  # pollen near the site still blocks a verdict

    def test_mixed_evidence_keeps_native(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        ev = pg.classify_points([_pollen(lat, lon), _pt(lat, lon)], _site(), P)
        assert ev.best_tier == 1 and ev.basis == "mixed" and not ev.pollen_downgraded
        lat2, lon2 = _dest(*DAWSON, 90, 500)
        ev = pg.classify_points([_pollen(lat2, lon2), _pt(lat, lon)], _site(), P)
        assert ev.best_tier == 1 and ev.basis == "mixed"
        far = _dest(*DAWSON, 90, 2500)
        ev = pg.classify_points([_pollen(*far), _pt(lat, lon)], _site(), P)
        assert ev.best_tier == 1 and ev.basis == "local"

    def test_pollen_at_400km_becomes_broad(self):
        lat, lon = _dest(*DAWSON, 90, 400)
        assert pg.classify_points([_pt(lat, lon)], _site(), P).best_tier == 2
        ev = pg.classify_points([_pollen(lat, lon)], _site(), P)
        assert ev.best_tier == 3 and ev.pollen_downgraded and not ev.pollen_capped

    def test_macrofossil_unaffected(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        ev = pg.classify_points([_pt(lat, lon)], _site(), P)
        assert ev.best_tier == 1 and ev.basis == "local" and not ev.pollen_downgraded

    def test_far_pollen_counts_at_true_distance(self):
        pts = [_pt(la, lo) for la, lo in _far_us_cells(10)]
        pol = [_pollen(la, lo) for la, lo in _far_us_cells(10)]
        a = pg.classify_points(pts, _site(), P)
        b = pg.classify_points(pol, _site(), P)
        assert a.far_cells == b.far_cells == 10 and not b.blocked

    def test_off_switch_reproduces_untyped_evidence(self):
        for dist in (100, 400, 1900):
            lat, lon = _dest(*DAWSON, 90, dist)
            a = pg.classify_points([_pt(lat, lon)], _site(), P_POLLEN_OFF)
            b = pg.classify_points([_pollen(lat, lon)], _site(), P_POLLEN_OFF)
            assert (a.best_tier, a.blocked, a.far_cells, a.min_km) == \
                (b.best_tier, b.blocked, b.far_cells, b.min_km)
            assert b.basis == "" and not b.pollen_downgraded

    def test_off_switch_table_keeps_earlier_layout(self, tmp_path):
        rows = {"A b": {"name": "A b", "weight": "1.25"}}
        pg.write_table(tmp_path / "t.tsv", rows)
        assert "evidence_basis" not in (tmp_path / "t.tsv").read_text().splitlines()[0]
        rows["A b"]["evidence_basis"] = "pollen"
        pg.write_table(tmp_path / "u.tsv", rows)
        assert (tmp_path / "u.tsv").read_text().splitlines()[0].endswith("evidence_basis")

    def test_neotoma_dataset_types(self):
        assert pg.neotoma_evidence_basis("pollen") == "pollen"
        assert pg.neotoma_evidence_basis("Plant macrofossil") == "local"
        assert pg.neotoma_evidence_basis("vertebrate fauna") == "local"
        assert pg.neotoma_evidence_basis("charcoal") == "pollen"  # unknown -> conservative
        assert pg.neotoma_evidence_basis("") == "pollen"

    def test_pool_keeps_pollen_and_local_records_apart(self):
        pool = pg.EvidencePool(pg.NameResolver(None, []))
        for basis in ("local", "pollen"):
            pool.add(pg.RawRecord(name="Picea glauca", source="neotoma_raw:Neotoma", lat=64.0,
                                  lon=-139.0, evidence_basis=basis))
        pts = next(iter(pool.points_by_key().values()))
        assert sorted(p.pollen for p in pts) == [False, True]

    def test_invalid_pollen_settings_rejected(self):
        with pytest.raises(ValueError):
            pg.GeoParams(pollen_distance_factor=0.5)
        with pytest.raises(ValueError):
            pg.GeoParams(pollen_max_tier="regional")


# ---------------------------------------------------------------------------
# U6 support tiers
# ---------------------------------------------------------------------------

class TestSupportTiers:
    def test_certain_point_100km_is_native(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        ev = pg.classify_points([_pt(lat, lon, age_min=20000.0)], _site(), P)
        assert ev.best_tier == 1 and ev.blocked

    def test_500km_same_landmass_is_nearby(self):
        lat, lon = _dest(*DAWSON, 90, 500)
        assert pg.classify_points([_pt(lat, lon)], _site(), P).best_tier == 2

    def test_500km_other_landmass_blocks_without_support(self):
        lat, lon = _dest(*NOME, 285, 500)
        assert pg.landmass_of(lat, lon) == "afro_eurasia"
        ev = pg.classify_points([_pt(lat, lon)], _site(NOME), P)
        assert ev.best_tier is None and ev.blocked

    def test_1900km_same_landmass_is_broad(self):
        lat, lon = _dest(*DAWSON, 120, 1900)
        assert pg.landmass_of(lat, lon) == "americas"
        assert pg.classify_points([_pt(lat, lon)], _site(), P).best_tier == 3

    def test_uncertain_identification_capped_at_broad(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        assert pg.classify_points([_pt(lat, lon, certain=False)], _site(), P).best_tier == 3

    def test_out_of_window_record_capped_at_broad(self):
        lat, lon = _dest(*DAWSON, 45, 100)
        w = _site().window_hi(P)
        assert pg.classify_points([_pt(lat, lon, age_min=w + 1)], _site(), P).best_tier == 3
        assert pg.classify_points([_pt(lat, lon, age_min=w)], _site(), P).best_tier == 1

    def test_marine_taxon_ignores_landmass(self):
        lat, lon = _dest(*NOME, 285, 500)
        assert pg.classify_points([_pt(lat, lon)], _site(NOME), P, marine=True).best_tier == 2

    def test_cross_landmass_within_r1_is_native(self):
        lat, lon = _dest(*NOME, 285, 250)
        assert pg.landmass_of(lat, lon) == "afro_eurasia"
        assert pg.classify_points([_pt(lat, lon)], _site(NOME), P).best_tier == 1

    def test_coordinate_uncertainty_widens_support_distance(self):
        lat, lon = _dest(*DAWSON, 45, 250)
        assert pg.classify_points([_pt(lat, lon, unc=100.0)], _site(), P).best_tier == 2

    def test_extent_containing_site_capped_at_nearby(self):
        ev = pg.classify_points([_pt(64.0, -139.0, extent=(60.0, 70.0, -145.0, -130.0))], _site(), P)
        assert ev.best_tier == 2 and ev.blocked and ev.far_cells == 0


# ---------------------------------------------------------------------------
# U7 verdicts
# ---------------------------------------------------------------------------

def _far_records(name, n, source="PBDB", certain_from=0, age_min=20000.0):
    out = []
    for i, (lat, lon) in enumerate(_far_us_cells(n)):
        nm = name if i >= certain_from else f"cf. {name}"
        out.append(_rec(nm, (lat, lon), source=source, age_min=age_min))
    return out


def _row(res, key):
    return res.rows.get(key)


class TestVerdicts:
    def test_eight_far_cells_is_implausible(self, index):
        res, _ = _classify(_filler(DAWSON) + _far_records("Mammuthus columbi", 8), index)
        row = _row(res, "113")
        assert row.category == pg.CAT_IMPLAUSIBLE and row.weight == 0.5

    def test_seven_far_cells_is_neutral(self, index):
        res, _ = _classify(_filler(DAWSON) + _far_records("Mammuthus columbi", 7), index)
        assert _row(res, "113") is None

    def test_uncertain_only_cells_count_half(self, index):
        res, _ = _classify(_filler(DAWSON) + _far_records("Mammuthus columbi", 8, certain_from=2), index)
        assert _row(res, "113") is None  # 6 + 2 x 0.5 = 7.0

    def test_records_in_one_cell_count_once(self, index):
        # Ten records from two sources in one 0.5-degree cell + 6 other cells = 7 cells.
        recs = [_rec("Mammuthus columbi", (44.1 + 0.03 * i, -70.4 + 0.03 * i), source=s)
                for s in ("PBDB", "MEGA14C") for i in range(5)]
        recs += _far_records("Mammuthus columbi", 6)
        res, _ = _classify(_filler(DAWSON) + recs, index)
        assert _row(res, "113") is None
        assert res.blocked_verdicts["too_few_far_cells"] >= 1
        res2, _ = _classify(_filler(DAWSON) + recs + [_rec("Mammuthus columbi", (40.25, -75.25))], index)
        assert res2.rows["113"].far_cells == 8.0

    def test_cross_landmass_record_within_r2_blocks(self, index):
        near = _dest(*NOME, 280, 700)
        assert pg.landmass_of(*near) == "afro_eurasia"
        base = _filler(NOME, landmass="americas") + _far_records("Mammuthus columbi", 8)
        res, _ = _classify(base + [_rec("Mammuthus columbi", near)], index, site=NOME)
        assert _row(res, "113") is None
        far = _dest(*NOME, 280, 800)
        assert pg.landmass_of(*far) == "afro_eurasia"
        res2, _ = _classify(base + [_rec("Mammuthus columbi", far)], index, site=NOME)
        assert res2.rows["113"].category == pg.CAT_IMPLAUSIBLE

    def test_extent_within_r2_blocks_and_containing_extent_supports(self, index):
        base = _filler(DAWSON) + _far_records("Mammuthus columbi", 8)
        def _ext(dist):
            e_lat, e_lon = _dest(*DAWSON, 90, dist)
            return pg.RawRecord(name="Mammuthus columbi", source="PHYLACINE 1.2",
                                extent=(e_lat - 0.5, e_lat + 0.5, e_lon, e_lon + 3))

        res, _ = _classify(base + [_ext(700)], index)
        assert _row(res, "113") is None
        res_far, _ = _classify(base + [_ext(820)], index)
        assert res_far.rows["113"].category == pg.CAT_IMPLAUSIBLE  # extents never count as far cells
        assert res_far.rows["113"].far_cells == 8.0
        cont = pg.RawRecord(name="Mammuthus columbi", source="PHYLACINE 1.2",
                            extent=(60.0, 70.0, -150.0, -130.0))
        res2, _ = _classify(base + [cont], index)
        assert res2.rows["113"].category == pg.CAT_FOSSIL_NEARBY

    def test_far_record_older_than_envelope_not_counted(self, index):
        recs = _far_records("Mammuthus columbi", 7) + [_rec("Mammuthus columbi", (44.75, -70.25))]
        res, _ = _classify(_filler(DAWSON) + recs, index)
        assert res.rows["113"].category == pg.CAT_IMPLAUSIBLE
        old = _far_records("Mammuthus columbi", 7) + [
            _rec("Mammuthus columbi", (44.75, -70.25), age_min=200000.0)]
        res2, _ = _classify(_filler(DAWSON) + old, index)
        assert _row(res2, "113") is None

    def test_human_domesticate_and_marine_never_implausible(self, index):
        recs = _filler(DAWSON)
        for name in ("Homo sapiens", "Canis lupus", "Balaena mysticetus"):
            recs += _far_records(name, 12)
        res, _ = _classify(recs, index, never=("Homo sapiens", "Canis lupus familiaris"))
        assert _row(res, "122") is None
        assert _row(res, "132") is None  # a dog row below it is listed
        assert _row(res, "303") is None
        assert res.blocked_verdicts["never_implausible"] >= 2
        assert res.blocked_verdicts["no_verdict_clade"] >= 1

    def test_subspecies_records_block_but_never_support_the_species(self, index):
        recs = _filler(DAWSON) + _far_records("Panthera leo", 10)
        res, _ = _classify(recs, index)
        assert res.rows["162"].category == pg.CAT_IMPLAUSIBLE
        recs.append(_rec("Panthera leo atrox", _dest(*DAWSON, 0, 80)))
        res2, _ = _classify(recs, index)
        assert "162" not in res2.rows  # neither support nor verdict
        assert res2.rows["163"].category == pg.CAT_FOSSIL_NATIVE
        assert res2.blocked_verdicts["infraspecific_near"] == 1

    def test_exemptions_switched_off(self, index):
        recs = _filler(DAWSON) + _far_records("Homo sapiens", 12)
        res, _ = _classify(recs, index, never=())
        assert res.rows["122"].category == pg.CAT_IMPLAUSIBLE

    def test_coverage_gate_blocks_thin_region(self, index):
        res, _ = _classify(_filler(DAWSON, n=10) + _far_records("Mammuthus columbi", 12), index)
        assert _row(res, "113") is None
        assert res.coverage["mammals"]["ok"] is False
        assert res.blocked_verdicts["coverage_gate"] >= 1

    def test_coverage_retry_uses_larger_radius_for_verdict(self, index):
        # 15 balanced filler cells within R3 (below the 25 minimum, above the 13 needed for
        # a retry) plus 30 cells between R3 (2,100 km) and 2 x R3 on the same landmass.
        filler = _filler(DAWSON, n=15)
        for i in range(30):
            lat, lon = _dest(*DAWSON, 100 + i, 2600 + 10 * i)
            filler.append(_rec("Rangifer tarandus", (lat, lon)))
        far = _far_records("Mammuthus columbi", 10)
        res, _ = _classify(filler + far, index)
        assert res.coverage["mammals"]["mode"] == "retry"
        assert res.coverage["mammals"]["verdict_radius_km"] == pytest.approx(4200.0)
        assert res.rows["113"].category == pg.CAT_IMPLAUSIBLE
        # A same-landmass record at 3,000 km (beyond R3, within 2 x R3) now blocks.
        blocker = _rec("Mammuthus columbi", _dest(*DAWSON, 95, 3000))
        res2, _ = _classify(filler + far + [blocker], index)
        assert _row(res2, "113") is None or res2.rows["113"].is_support

    def test_retry_needs_half_the_minimum_within_r3(self, index):
        # The wider radius rescues a moderately sparse region, not an unsampled one.
        filler = _filler(DAWSON, n=10)
        for i in range(30):
            lat, lon = _dest(*DAWSON, 100 + i, 2600 + 10 * i)
            filler.append(_rec("Rangifer tarandus", (lat, lon)))
        res, _ = _classify(filler + _far_records("Mammuthus columbi", 10), index)
        assert res.coverage["mammals"]["ok"] is False
        assert _row(res, "113") is None

    def test_no_taxonomy_means_no_verdicts(self):
        recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 12)
        res, _ = _classify(recs, None)
        assert not any(r.is_implausible for r in res.rows.values())
        assert res.verdicts_enabled is False

    def test_gated_source_far_cells_need_own_coverage(self, index):
        far = _far_records("Mammuthus columbi", 10, source="Neotoma-raw:FAUNMAP")
        res, _ = _classify(_filler(DAWSON) + far, index, gated=("Neotoma-raw",))
        assert _row(res, "113") is None
        assert res.coverage["mammals"]["gated_sources"]["Neotoma-raw"]["ok"] is False
        filler_raw = [pg.RawRecord(name=r.name, source="Neotoma-raw:FAUNMAP", lat=r.lat, lon=r.lon,
                                   age_min=r.age_min) for r in _filler(DAWSON)]
        res2, _ = _classify(_filler(DAWSON) + filler_raw + far, index, gated=("Neotoma-raw",))
        assert res2.rows["113"].category == pg.CAT_IMPLAUSIBLE


class TestBirds:
    def _bird_filler(self):
        return _filler(DAWSON, name="Corvus monedula")

    def test_birds_need_fifteen_far_cells(self, index):
        res, _ = _classify(self._bird_filler() + _far_records("Corvus corax", 14), index)
        assert _row(res, "222") is None
        res2, _ = _classify(self._bird_filler() + _far_records("Corvus corax", 15), index)
        assert res2.rows["222"].category == pg.CAT_IMPLAUSIBLE

    def test_bird_distance_margin_doubled(self, index):
        recs = self._bird_filler() + _far_records("Corvus corax", 20)
        blocker = _rec("Corvus corax", _dest(*DAWSON, 95, 3000))  # > R3 2,100, < 2 x R3
        res, _ = _classify(recs + [blocker], index)
        assert _row(res, "222") is None
        mammal = _filler(DAWSON) + _far_records("Mammuthus columbi", 20) + [
            _rec("Mammuthus columbi", _dest(*DAWSON, 95, 3000))]
        res2, _ = _classify(mammal, index)
        assert res2.rows["113"].category == pg.CAT_IMPLAUSIBLE

    def test_migratory_clade_never_implausible(self, index):
        recs = self._bird_filler() + _far_records("Anas acuta", 30)
        res, _ = _classify(recs, index)
        assert _row(res, "202") is None
        assert res.blocked_verdicts["no_verdict_clade"] >= 1


# ---------------------------------------------------------------------------
# U8 Coelodonta replica
# ---------------------------------------------------------------------------

def _eurasian_cells(n):
    out = []
    lat = 50.25
    lon = 40.25
    while len(out) < n:
        out.append((lat, lon))
        lon += 3.0
        if lon > 170:
            lon = 40.25
            lat += 1.0
    return out


class TestCoelodontaReplica:
    def _base(self):
        recs = [_rec("Coelodonta antiquitatis", (64.27, -173.07), source="MEGA14C", age_min=46000.0)]
        recs += [_rec("Coelodonta antiquitatis", c) for c in _eurasian_cells(196)]
        return _filler(DAWSON) + recs

    def test_eurasian_only_records_give_implausible(self, index):
        res, _ = _classify(self._base(), index)
        row = res.rows["102"]
        assert row.category == pg.CAT_IMPLAUSIBLE
        assert row.min_km == pytest.approx(1611, abs=15)
        assert row.min_same_km is None

    def test_one_alaskan_record_neutralises(self, index):
        res, _ = _classify(self._base() + [_rec("Coelodonta antiquitatis", (61.0, -150.0))], index)
        assert res.rows["102"].category != pg.CAT_IMPLAUSIBLE

    def test_uncertain_record_at_700km_neutralises(self, index):
        recs = self._base() + [_rec("cf. Coelodonta antiquitatis", _dest(*DAWSON, 270, 700))]
        res, _ = _classify(recs, index)
        assert res.rows["102"].category == pg.CAT_FOSSIL_BROAD  # uncertain id: broad, never a verdict


# ---------------------------------------------------------------------------
# U9 genus rows
# ---------------------------------------------------------------------------

class TestGenusRows:
    def test_species_far_genus_near(self, index):
        recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 10)
        recs.append(_rec("Mammuthus sp.", _dest(*DAWSON, 10, 100)))
        res, _ = _classify(recs, index)
        assert res.rows["113"].category == pg.CAT_IMPLAUSIBLE
        assert res.rows["111"].category == pg.CAT_GENUS_NEUTRAL
        assert res.rows["111"].weight == 1.0

    def test_coverage_gate_is_per_eco_group(self, index):
        # Dense mammal and bird coverage near the site says nothing about reptiles: the
        # reptile group fails the local gate and only gets same-landmass range-edge
        # verdicts. Alligator records only in Eurasia therefore give no verdict.
        recs = _filler(DAWSON) + _filler(DAWSON, name="Corvus monedula")
        recs += [_rec("Alligator mississippiensis", c) for c in _eurasian_cells(12)]
        recs += [_rec("Alligator sp.", c) for c in _eurasian_cells(17)[12:]]
        res, _ = _classify(recs, index)
        assert _row(res, "171") is None and _row(res, "172") is None
        assert res.coverage["reptiles"]["mode"] == "range_edge"
        assert res.blocked_verdicts["too_few_far_cells"] >= 1

    def test_genus_verdict_with_coverage(self, index):
        recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 10)
        recs += [_rec("Mammuthus primigenius", c) for c in _far_us_cells(10, start=30)]
        res, _ = _classify(recs, index)
        assert res.rows["111"].category == pg.CAT_IMPLAUSIBLE_GENUS
        assert res.rows["111"].weight == 0.5

    def test_genus_verdict_blocked_by_supported_species(self, index):
        recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 10)
        recs.append(_rec("Mammuthus primigenius", _dest(*DAWSON, 0, 50)))
        res, _ = _classify(recs, index)
        assert res.rows["111"].category == pg.CAT_GENUS_NEUTRAL

    def test_genus_verdict_blocked_by_exempt_member(self, index):
        recs = _filler(DAWSON) + _far_records("Canis lupus", 12)
        res, _ = _classify(recs, index, never=("Canis lupus familiaris",))
        assert _row(res, "131") is None
        assert _row(res, "132") is None


# ---------------------------------------------------------------------------
# U10 GBIF merge
# ---------------------------------------------------------------------------

def _palaeo_with(rows):
    return pg.PalaeoResult(rows=rows, coverage={}, radii=(300.0, 750.0, 2100.0), window_hi=40000.0,
                           far_envelope=120000.0, site_landmass="americas", verdicts_enabled=True,
                           blocked_verdicts=__import__("collections").Counter())


def _impl(key, name, genus=False):
    return pg.PalaeoRow(key=key, name=name, rank="genus" if genus else "species",
                        category=pg.CAT_IMPLAUSIBLE_GENUS if genus else pg.CAT_IMPLAUSIBLE,
                        weight=0.5, region="beyond_2100km", taxid=key, far_cells=10.0)


def _support(key, name, cat):
    w = {pg.CAT_FOSSIL_NATIVE: 1.25, pg.CAT_FOSSIL_NEARBY: 0.875, pg.CAT_FOSSIL_BROAD: 0.55}[cat]
    return pg.PalaeoRow(key=key, name=name, rank="species", category=cat, weight=w,
                        region="within_300km", taxid=key, min_km=10.0)


def _g(key, name, tier, occ, genus_only=False, genus_key=""):
    return pg.GbifEntry(key=key, name=name, tier=tier, occurrences=occ, genus_only=genus_only,
                        genus_key=genus_key, taxid=key)


P_SUPPORT_POLICY = pg.GeoParams(gbif_conflict_policy="support")


class TestMerge:
    def _merge(self, prows, gbif, observation=True, params=P, diagnostics=None, shadow=None):
        palaeo = _palaeo_with(prows)
        if shadow:
            palaeo.shadow_rows = shadow
        return pg.merge_tables(palaeo, gbif, params, gbif_basis_observation_only=observation,
                               diagnostics=diagnostics)

    def test_support_policy_native_with_three_occurrences_overrides_verdict(self):
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 0, 3)},
                          params=P_SUPPORT_POLICY)
        assert out["Panthera leo"]["plausibility_category"] == "extant_in_region"
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 1, 5)},
                          params=P_SUPPORT_POLICY)
        assert out["Panthera leo"]["plausibility_category"] == "extant_nearby_region"

    def test_neutral_policy_turns_conflicts_into_neutral_rows(self):
        diag = {}
        for occ in (3, 500):
            out = self._merge({"162": _impl("162", "Panthera leo")},
                              {"162": _g("162", "Panthera leo", 0, occ)}, diagnostics=diag)
            row = out["Panthera leo"]
            assert row["plausibility_category"] == pg.CAT_NEUTRAL_CONFLICT
            assert row["weight"] == "1.0" and row["eco_support"] == "0"
        assert diag["conflict_neutral"] == 2 and "Panthera leo" in diag["conflict_neutral_names"]

    def test_conflict_below_minimum_observations_keeps_the_verdict(self):
        diag = {}
        for occ in (1, 2):
            out = self._merge({"162": _impl("162", "Panthera leo")},
                              {"162": _g("162", "Panthera leo", 0, occ)}, diagnostics=diag)
            assert out["Panthera leo"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE
            assert out["Panthera leo"]["weight"] == "0.5"
        assert diag["conflict_neutral"] == 0 and diag["conflict_below_minimum"] == 2

    def test_conflict_uses_group_minimum(self):
        g = _g("404", "Acer negundo", 0, 1)
        g.kingdom, g.phylum = "Plantae", "Tracheophyta"
        out = self._merge({"404": _impl("404", "Acer negundo")}, {"404": g})
        assert out["Acer negundo"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE
        f = _g("405", "Fomes fomentarius", 0, 1)
        f.kingdom, f.phylum = "Fungi", "Basidiomycota"
        out = self._merge({"405": _impl("405", "Fomes fomentarius")}, {"405": f})
        assert out["Fomes fomentarius"]["plausibility_category"] == pg.CAT_NEUTRAL_CONFLICT

    def test_neutral_conflict_row_is_neutral_for_the_classifier(self):
        from fillet.relic_lca import _regional_row_tier
        assert _regional_row_tier({"plausibility_category": pg.CAT_NEUTRAL_CONFLICT, "weight": "1.0"}) == "neutral"
        assert _regional_row_tier({"plausibility_category": pg.CAT_NEUTRAL_FEW_OBS, "weight": "1.0"}) == "neutral"

    def test_invalid_conflict_policy_rejected(self):
        with pytest.raises(ValueError):
            pg.GeoParams(gbif_conflict_policy="maybe")

    def test_gbif_broad_softens_verdict_to_broad(self):
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 2, 10)})
        row = out["Panthera leo"]
        assert row["weight"] == "0.55" and row["plausibility_source"] == "gbif+palaeo_conflict"

    def test_support_policy_two_occurrences_do_not_override(self):
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 0, 2)},
                          params=P_SUPPORT_POLICY)
        assert out["Panthera leo"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE

    def test_clade_exempt_taxon_meeting_verdict_criteria_gets_no_support(self):
        # A penguin far from its fossil range seen in a zoo near the site: no verdict
        # (no-verdict clade), but no support either.
        shadow = {"303": _impl("303", "Balaena mysticetus")}
        out = self._merge({}, {"303": _g("303", "Balaena mysticetus", 0, 300)}, shadow=shadow)
        assert out["Balaena mysticetus"]["plausibility_category"] == pg.CAT_NEUTRAL_CONFLICT
        out = self._merge({}, {"303": _g("303", "Balaena mysticetus", 0, 300)}, shadow=shadow,
                          params=P_SUPPORT_POLICY)
        assert out["Balaena mysticetus"]["plausibility_category"] == "extant_in_region"

    def test_support_needs_minimum_observations_in_the_tier_window(self):
        diag = {}
        two = _g("202", "Anas acuta", 0, 2)
        out = self._merge({}, {"202": two}, diagnostics=diag)
        assert out["Anas acuta"]["plausibility_category"] == pg.CAT_NEUTRAL_FEW_OBS
        assert diag["few_observations_neutral"] == 1
        # Native 2 but nearby 4: nearby support.
        e = _g("202", "Anas acuta", 0, 2)
        e.tier_counts = {0: 2, 1: 4, 2: 40}
        out = self._merge({}, {"202": e})
        assert out["Anas acuta"]["plausibility_category"] == "extant_nearby_region"
        assert out["Anas acuta"]["gbif_occurrences"] == "4"
        # Native 1, broad 2: broad caution row, no support.
        e2 = _g("202", "Anas acuta", 0, 1)
        e2.tier_counts = {0: 1, 2: 2}
        assert self._merge({}, {"202": e2})["Anas acuta"]["plausibility_category"] == "extant_broad_region"
        # Configurable; and unknown counts (legacy basis) are taken as they are.
        p1 = pg.GeoParams(gbif_support_min_occurrences=1)
        assert self._merge({}, {"202": _g("202", "Anas acuta", 0, 1)}, params=p1)[
            "Anas acuta"]["plausibility_category"] == "extant_in_region"
        assert self._merge({}, {"202": _g("202", "Anas acuta", 0, None)}, observation=False)[
            "Anas acuta"]["plausibility_category"] == "extant_in_region"

    def test_group_minimums_for_fungi_algae_protists(self):
        def entry(key, kingdom, phylum, occ):
            e = _g(key, key, 1, occ)
            e.kingdom, e.phylum = kingdom, phylum
            return e

        gb = {"Fomitopsis pinicola": entry("Fomitopsis pinicola", "Fungi", "Basidiomycota", 1),
              "Aulacoseira granulata": entry("Aulacoseira granulata", "Chromista", "Ochrophyta", 1),
              "Chara vulgaris": entry("Chara vulgaris", "Plantae", "Charophyta", 1),
              "Anas acuta": entry("Anas acuta", "Animalia", "Chordata", 1)}
        diag = {}
        out = self._merge({}, gb, diagnostics=diag)
        for n in ("Fomitopsis pinicola", "Aulacoseira granulata", "Chara vulgaris"):
            assert out[n]["plausibility_category"] == "extant_nearby_region", n
        assert out["Anas acuta"]["plausibility_category"] == pg.CAT_NEUTRAL_FEW_OBS
        assert diag["group_minimum_support"] == 3
        out2 = self._merge({}, gb, params=pg.GeoParams(gbif_support_min_occurrences_groups=()))
        assert out2["Fomitopsis pinicola"]["plausibility_category"] == pg.CAT_NEUTRAL_FEW_OBS

    def test_group_minimum_parsing_and_validation(self):
        assert pg.parse_group_minimums("fungi=2, algae=1") == (("algae", 1), ("fungi", 2))
        assert pg.parse_group_minimums("none") == ()
        assert pg.gbif_support_group("Plantae", "Rhodophyta") == "algae"
        assert pg.gbif_support_group("Protozoa", "Amoebozoa") == "protists"
        assert pg.gbif_support_group("Animalia", "Chordata") == ""
        with pytest.raises(ValueError):
            pg.parse_group_minimums("mammals=1")
        with pytest.raises(ValueError):
            pg.GeoParams(gbif_support_min_occurrences_groups=(("fungi", 0),))

    def test_tier_counts_collected_across_tiers(self):
        rows = [(0, "Anas acuta", {"gbif_occurrence_count": "2", "genus": "Anas"}),
                (1, "Anas acuta", {"gbif_occurrence_count": "7", "genus": "Anas"}),
                (2, "Anas acuta", {"gbif_occurrence_count": "70", "genus": "Anas"})]
        e = pg.gbif_entries_from_rows(rows)["Anas acuta"]
        assert e.tier == 0 and e.tier_counts == {0: 2, 1: 7, 2: 70}

    def test_fossil_label_wins_ties(self):
        out = self._merge({"112": _support("112", "Mammuthus primigenius", pg.CAT_FOSSIL_NATIVE)},
                          {"112": _g("112", "Mammuthus primigenius", 0, 45)})
        assert out["Mammuthus primigenius"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE

    def test_specimen_basis_conflict_is_neutral(self):
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 0, 50)},
                          observation=False)
        assert "Panthera leo" not in out
        out = self._merge({"162": _impl("162", "Panthera leo")}, {"162": _g("162", "Panthera leo", 0, None)})
        assert "Panthera leo" not in out

    def test_best_supportive_tier_across_sources(self):
        out = self._merge({"142": _support("142", "Bison priscus", pg.CAT_FOSSIL_NATIVE)},
                          {"142": _g("142", "Bison priscus", 2, 10)})
        assert out["Bison priscus"]["weight"] == "1.25"
        assert out["Bison priscus"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE
        out = self._merge({"142": _support("142", "Bison priscus", pg.CAT_FOSSIL_BROAD)},
                          {"142": _g("142", "Bison priscus", 0, 10)})
        assert out["Bison priscus"]["plausibility_category"] == "extant_in_region"
        out = self._merge({"142": _support("142", "Bison priscus", pg.CAT_FOSSIL_NATIVE)},
                          {"142": _g("142", "Bison priscus", 1, 10)})
        assert out["Bison priscus"]["weight"] == "1.25"

    def test_genus_verdict_dropped_when_gbif_has_a_species(self):
        out = self._merge({"111": _impl("111", "Mammuthus", genus=True)},
                          {"113": _g("113", "Mammuthus columbi", 0, 5, genus_key="111")})
        assert "Mammuthus" not in out

    def test_eco_support_column(self):
        out = self._merge({"142": _support("142", "Bison priscus", pg.CAT_FOSSIL_NEARBY),
                           "113": _support("113", "Mammuthus columbi", pg.CAT_FOSSIL_BROAD)}, {})
        assert out["Bison priscus"]["eco_support"] == "1"
        assert out["Mammuthus columbi"]["eco_support"] == "0"

    def test_gbif_basis_helper(self):
        assert pg.gbif_basis_is_observation_only(pg.GBIF_OBSERVATION_BASIS)
        assert not pg.gbif_basis_is_observation_only(["HUMAN_OBSERVATION", "PRESERVED_SPECIMEN"])
        assert not pg.gbif_basis_is_observation_only([])


# ---------------------------------------------------------------------------
# U11 names
# ---------------------------------------------------------------------------

class TestNames:
    @pytest.mark.parametrize("raw,genus,epithet,certain", [
        ("Panthera cf. leo", "Panthera", "leo", False),
        ("cf. Bison priscus", "Bison", "priscus", False),
        ("Equus (Equus) ferus", "Equus", "ferus", True),
        ("Bison sp.", "Bison", "", True),
        ("?Bootherium sp.", "Bootherium", "", False),
        ("cf. Bison/Cervus sp.", "Bison", "", False),
        ("Betula-type", "Betula", "", False),
        ("Diprotodon species indet.", "Diprotodon", "", True),
        ("Ursus arctos Linnaeus", "Ursus", "arctos", True),
        ("Mammuthus aff. primigenius", "Mammuthus", "primigenius", False),
        ("Canis ex gr. lupus", "Canis", "lupus", False),
        ("Ursus n. sp.", "Ursus", "", True),
    ])
    def test_parse(self, raw, genus, epithet, certain):
        p = pg.parse_name(raw)
        assert (p.genus, p.epithet, p.certain) == (genus, epithet, certain)

    @pytest.mark.parametrize("raw", ["Genus indet. species indet.", "gen indet sp indet", "", "123"])
    def test_unparseable(self, raw):
        assert pg.parse_name(raw) is None

    def test_exact_synonym_alias_orthographic(self, index):
        r = pg.NameResolver(index, [pg.AliasRule("Mylodon darwiniix", "Mylodon darwinii")])
        assert r.resolve("Elephas primigenius")[0].key == "112"  # names.dmp synonym
        assert r.resolve("Mylodon darwiniix")[0].key == "152"  # curated alias
        assert r.resolve("Mylodon darwini")[0].key == "152"  # -i / -ii, unique in genus
        assert r.log["orthographic"]["Mylodon darwini"] == 1
        assert r.resolve("Ursus spelaea")[0].key == "502"

    def test_orthographic_variant_must_be_unique(self, index):
        r = pg.NameResolver(index)
        ref, _ = r.resolve("Testgen magna")
        assert ref.rank == "genus" and ref.key == "601"

    def test_trinomial_stays_on_own_taxid(self, index):
        r = pg.NameResolver(index)
        ref, _ = r.resolve("Panthera leo atrox")
        assert ref.key == "163" and ref.rank == "infraspecific" and ref.species_key == "162"

    def test_homonym_resolved_by_lineage_hint(self, index):
        r = pg.NameResolver(index)
        assert r.resolve("Morus sp.")[0] is None  # ambiguous without a hint
        assert r.log["ambiguous"]
        assert r.resolve("Morus sp.", hint="Aves")[0].key == "231"
        assert r.resolve("Morus sp.", hint="Viridiplantae")[0].key == "411"

    def test_lineage_guard_rejects_wrong_kingdom(self, index):
        r = pg.NameResolver(index)
        assert r.resolve("Picea glauca", source="PHYLACINE 1.2")[0] is None
        assert r.log["lineage_rejected"]["Picea glauca"] >= 1

    def test_above_genus_and_unresolved_logged(self, index):
        r = pg.NameResolver(index)
        assert r.resolve("Bovidae")[0] is None
        assert r.resolve("Nonexistus fakeus")[0] is None
        assert r.log["above_genus"]["Bovidae"] == 1
        assert r.log["unresolved"]["Nonexistus fakeus"] == 1

    def test_unknown_epithet_falls_back_to_genus(self, index):
        ref, _ = pg.NameResolver(index).resolve("Bison antiquus")
        assert ref.rank == "genus" and ref.key == "141"

    def test_conditional_genus_only_alias(self, index):
        rule = pg.AliasRule("Bison priscus", "GENUS_ONLY", source="PHYLACINE", outside_landmass="afro_eurasia")
        r = pg.NameResolver(index, [rule])
        assert r.resolve("Bison priscus", source="PHYLACINE 1.2", lat=40.0, lon=-100.0)[0].rank == "genus"
        r2 = pg.NameResolver(index, [rule])
        assert r2.resolve("Bison priscus", source="PHYLACINE 1.2", lat=50.0, lon=30.0)[0].rank == "species"
        r3 = pg.NameResolver(index, [rule])
        assert r3.resolve("Bison priscus", source="PBDB", lat=40.0, lon=-100.0)[0].rank == "species"

    def test_bundled_alias_file_loads(self):
        rules = pg.load_aliases(pg.default_alias_path())
        names = {a.name for a in rules}
        assert {"Mylodon darwini", "Panthera atrox", "Equus ferus"} <= names
        horse = next(a for a in rules if a.name == "Equus ferus")
        assert horse.alias_of == "GENUS_ONLY" and horse.outside_landmass == "afro_eurasia"

    def test_bundled_exemption_and_clade_files_load(self):
        names = pg.load_name_list(pg.default_never_implausible_path())
        assert "Homo sapiens" in names and "Bos taurus" in names
        clades = pg.load_clade_reasons(pg.default_no_verdict_clades_path())
        assert clades["Cetacea"] == "marine" and clades["Procellariiformes"] == "pelagic_bird"
        assert clades["Anatidae"] == "migratory_bird"

    def test_name_mode_without_taxonomy(self):
        r = pg.NameResolver(None)
        assert r.resolve("cf. Bison priscus")[0].key == "Bison priscus"
        assert r.resolve("Bison sp.")[0].rank == "genus"


class TestAboveGenusRowsNeverWritten:
    def test_taxonomy_mode(self, index):
        recs = _filler(DAWSON) + [_rec("Mammalia", _dest(*DAWSON, 0, 50)), _rec("Cervidae", _dest(*DAWSON, 0, 50))]
        res, resolver = _classify(recs, index)
        names = {r.name for r in res.rows.values()}
        assert "Mammalia" not in names and "Cervidae" not in names
        assert resolver.log["above_genus"]["Mammalia"] >= 1

    def test_name_mode_single_tokens_need_a_binomial(self):
        recs = [_rec("Aves", _dest(*DAWSON, 0, 50)), _rec("Bison sp.", _dest(*DAWSON, 0, 50)),
                _rec("Bison priscus", _dest(*DAWSON, 0, 60))]
        res, _ = _classify(recs, None)
        names = {r.name for r in res.rows.values()}
        assert "Aves" not in names
        assert "Bison" in names and "Bison priscus" in names


class TestGroupsFilter:
    def test_rows_limited_to_requested_groups(self, index):
        recs = [_rec("Bison priscus", _dest(*DAWSON, 0, 50)), _rec("Picea glauca", _dest(*DAWSON, 0, 50)),
                _rec("Corvus corax", _dest(*DAWSON, 0, 50))]
        res, _ = _classify(recs, index, groups=["mammals"])
        assert set(res.rows) == {"142", "141"}
        res2, _ = _classify(recs, index, groups=["animals", "plants"])
        assert {"142", "422", "222"} <= set(res2.rows)

    def test_reptiles_keyword_excludes_birds(self, index):
        recs = [_rec("Alligator mississippiensis", _dest(*DAWSON, 0, 50)),
                _rec("Corvus corax", _dest(*DAWSON, 0, 50))]
        res, _ = _classify(recs, index, groups=["reptiles"])
        assert "172" in res.rows and "222" not in res.rows


# ---------------------------------------------------------------------------
# U12 determinism
# ---------------------------------------------------------------------------

def test_shuffled_input_gives_byte_identical_tables(index, tmp_path):
    recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 10)
    recs += [_rec("Bison priscus", _dest(*DAWSON, b, 400)) for b in range(0, 360, 30)]
    recs += [_rec("Coelodonta antiquitatis", c) for c in _eurasian_cells(40)]
    outputs = set()
    rng = random.Random(7)
    for i in range(20):
        shuffled = recs[:]
        rng.shuffle(shuffled)
        res, resolver = _classify(shuffled, index)
        rows = pg.merge_tables(res, {}, P, gbif_basis_observation_only=True, period_label="x")
        path = tmp_path / f"t{i}.tsv"
        pg.write_table(path, rows)
        prov = tmp_path / f"t{i}.json"
        pg.write_provenance(prov, pg.provenance_dict(site=_site(), params=P, palaeo=res, rows=rows))
        outputs.add((path.read_bytes(), prov.read_bytes()))
    assert len(outputs) == 1


# ---------------------------------------------------------------------------
# Coverage balance, GBIF layer requirement, ectotherms, plants, synonyms, clades
# ---------------------------------------------------------------------------

def _bearing_records(name, bearings, n, dist_lo=200, dist_step=60, source="PBDB"):
    """n certain records at the given bearings (cycled) and increasing distances."""
    out = []
    for i in range(n):
        lat, lon = _dest(*DAWSON, bearings[i % len(bearings)], dist_lo + dist_step * (i % 25))
        out.append(_rec(name, (lat, lon), source=source))
    return out


class TestBalancedCoverage:
    def test_helper_scores_one_sided_sampling_low(self):
        ref = [{(i, 0) for i in range(10)} for _ in range(8)] + [{(99, i) for i in range(10)}]
        balanced = [{(i, 0) for i in range(3)} for _ in range(8)] + [{(99, i) for i in range(3)}]
        one_side = [set() for _ in range(8)] + [{(99, i) for i in range(20)}]
        assert pg.coverage_balance(balanced, ref, P) == pytest.approx(1.0)
        assert pg.coverage_balance(one_side, ref, P) == pytest.approx(1 / 9)
        assert pg.coverage_balance([set()] * 9, ref, P) == 0.0

    def test_one_sided_plant_coverage_gives_no_plant_verdicts(self, index):
        # Mammals sampled all around the site, plants only to the east (a truncated
        # query): an absence of Picea glauca west of the site is not evidence.
        recs = _filler(DAWSON, n=40)
        recs += _bearing_records("Picea abies", [70, 80, 90, 100, 110], 40)
        recs += [_rec("Picea glauca", c) for c in _eurasian_cells(20)]
        res, _ = _classify(recs, index)
        cov = res.coverage["plants"]
        assert cov["cells"] >= 25 and cov["balanced_fraction"] < P.coverage_balanced_fraction
        assert cov["ok"] is False
        assert _row(res, "422") is None

    def test_balanced_plant_coverage_allows_verdict(self, index):
        recs = _filler(DAWSON, n=40) + _filler(DAWSON, n=40, name="Picea abies")
        recs += [_rec("Picea glauca", c) for c in _eurasian_cells(20)]
        res, _ = _classify(recs, index)
        assert res.coverage["plants"]["mode"] == "local"
        assert res.rows["422"].category == pg.CAT_IMPLAUSIBLE

    def test_gated_source_must_itself_be_balanced(self, index):
        base = _filler(DAWSON, n=40) + _filler(DAWSON, n=40, name="Picea abies")
        gated_near = _bearing_records("Picea abies", [70, 80, 90, 100, 110], 40, source="Neotoma-raw:EPD")
        far_gated = [_rec("Picea glauca", c, source="Neotoma-raw:EPD") for c in _eurasian_cells(20)]
        res, _ = _classify(base + gated_near + far_gated, index, gated=("Neotoma-raw",))
        g = res.coverage["plants"]["gated_sources"]["Neotoma-raw"]
        assert g["cells"] >= 25 and g["ok"] is False
        assert _row(res, "422") is None
        far_ok = [_rec("Picea glauca", c) for c in _eurasian_cells(20)]
        res2, _ = _classify(base + gated_near + far_ok, index, gated=("Neotoma-raw",))
        assert res2.rows["422"].category == pg.CAT_IMPLAUSIBLE


class TestGbifLayerRequired:
    def test_no_gbif_layer_means_no_verdicts_but_support_kept(self, index):
        recs = _filler(DAWSON) + _far_records("Mammuthus columbi", 12)
        res, _ = _classify(recs, index, gbif_loaded=False)
        assert _row(res, "113") is None
        assert res.blocked_verdicts["no_gbif_layer"] >= 1
        assert res.rows["182"].category == pg.CAT_FOSSIL_NATIVE
        res2, _ = _classify(recs, index, gbif_loaded=True)
        assert res2.rows["113"].category == pg.CAT_IMPLAUSIBLE


class TestEctothermRangeEdge:
    def test_same_landmass_range_edge_beyond_retry_radius_gives_verdict(self, index):
        recs = _filler(DAWSON) + _far_records("Alligator mississippiensis", 10)
        res, _ = _classify(recs, index)
        assert res.coverage["reptiles"]["mode"] == "range_edge"
        row = res.rows["172"]
        assert row.category == pg.CAT_IMPLAUSIBLE and row.region == "beyond_4200km"

    def test_same_landmass_record_within_retry_radius_blocks(self, index):
        recs = _filler(DAWSON) + _far_records("Alligator mississippiensis", 10)
        recs.append(_rec("Alligator mississippiensis", _dest(*DAWSON, 95, 3000)))
        res, _ = _classify(recs, index)
        assert _row(res, "172") is None

    def test_other_continent_records_never_count_for_thin_ectotherms(self, index):
        recs = _filler(DAWSON) + [_rec("Rana temporaria", c) for c in _eurasian_cells(30)]
        res, _ = _classify(recs, index)
        assert res.coverage["amphibians"]["mode"] == "range_edge"
        assert _row(res, "721") is None and _row(res, "720") is None

    def test_densely_sampled_ectotherms_use_the_normal_gate(self, index):
        recs = _filler(DAWSON) + _filler(DAWSON, name="Rana temporaria")
        recs += [_rec("Alligator mississippiensis", c) for c in _eurasian_cells(10)]
        res, _ = _classify(recs, index)
        assert res.coverage["amphibians"]["mode"] == "local"
        assert res.coverage["reptiles"]["mode"] == "range_edge"
        assert _row(res, "172") is None


class TestPlantMinimum:
    def test_plants_never_use_the_retry_radius(self, index):
        # 15 balanced plant cells within R3 plus 30 beyond: mammals would retry, plants not.
        recs = _filler(DAWSON, n=40) + _filler(DAWSON, n=15, name="Picea abies")
        for i in range(30):
            recs.append(_rec("Picea abies", _dest(*DAWSON, 100 + i, 2600 + 10 * i)))
        recs += [_rec("Picea glauca", c) for c in _eurasian_cells(20)]
        res, _ = _classify(recs, index)
        assert res.coverage["plants"]["ok"] is False and "retry_cells" not in res.coverage["plants"]
        assert _row(res, "422") is None

    def test_plants_need_fifteen_far_cells(self, index):
        base = _filler(DAWSON, n=40) + _filler(DAWSON, n=40, name="Picea abies")
        res, _ = _classify(base + [_rec("Picea glauca", c) for c in _eurasian_cells(14)], index)
        assert _row(res, "422") is None
        res2, _ = _classify(base + [_rec("Picea glauca", c) for c in _eurasian_cells(15)], index)
        assert res2.rows["422"].category == pg.CAT_IMPLAUSIBLE


class TestHomonymTieBreak:
    def test_genus_and_its_own_subgenus_resolve_to_the_genus(self, index):
        r = pg.NameResolver(index)
        ref, _ = r.resolve("Chironomus")
        assert ref is not None and ref.key == "801" and ref.rank == "genus"
        assert not r.log["ambiguous"]
        assert r.resolve("Chironomus sp.")[0].key == "801"

    def test_genus_preferred_over_an_unrelated_section(self, index):
        r = pg.NameResolver(index)
        ref, _ = r.resolve("Xenogen")
        assert ref.key == "810"
        assert r.log["homonym_tie_break"]["Xenogen"] == 1

    def test_two_genera_stay_ambiguous(self, index):
        r = pg.NameResolver(index)
        assert r.resolve("Morus")[0] is None
        assert r.log["ambiguous"]["Morus"] == 1


class TestGenusVerdictNeedsAllSpecies:
    def test_congener_without_records_blocks_the_genus_verdict(self, index):
        recs = _filler(DAWSON) + _far_records("Vulpes velox", 12)
        res, _ = _classify(recs, index)
        assert res.rows["831"].category == pg.CAT_IMPLAUSIBLE
        assert _row(res, "830") is None  # Vulpes rueppellii has no record of its own
        assert res.blocked_verdicts["genus_species_unaccounted"] == 1

    def test_all_named_species_condemned_allows_the_genus_verdict(self, index):
        recs = _filler(DAWSON) + _far_records("Vulpes velox", 12)
        recs += [_rec("Vulpes rueppellii", c) for c in _far_us_cells(12, start=40)]
        res, _ = _classify(recs, index)
        # "Vulpes sp. ABC1" is a placeholder name and does not count.
        assert res.rows["830"].category == pg.CAT_IMPLAUSIBLE_GENUS

    def test_switch_off(self, index):
        recs = _filler(DAWSON) + _far_records("Vulpes velox", 12)
        params = pg.GeoParams(genus_verdict_requires_all_species=False)
        res, _ = _classify(recs, index, params=params)
        assert res.rows["830"].category == pg.CAT_IMPLAUSIBLE_GENUS


class TestShadowVerdicts:
    def test_non_volant_clade_member_is_shadowed_flying_one_is_not(self, index):
        recs = _filler(DAWSON) + _filler(DAWSON, name="Corvus monedula")
        recs += _far_records("Balaena mysticetus", 12) + _far_records("Anas acuta", 30)
        res, _ = _classify(recs, index)
        assert "303" in res.shadow_rows and "303" not in res.rows  # whale: shadow only
        assert "202" not in res.shadow_rows  # migratory duck: no conflict rule
        # A flightless member of a pelagic bird clade is shadowed (zoo penguins).
        params = pg.GeoParams(flightless_bird_clades=("Anatidae",))
        res2, _ = _classify(recs, index, params=params)
        assert "202" in res2.shadow_rows


class TestBatsAreVolant:
    def test_bats_need_fifteen_far_cells_and_doubled_margins(self, index):
        res, _ = _classify(_filler(DAWSON) + _far_records("Tadarida brasiliensis", 14), index)
        assert _row(res, "822") is None
        res2, _ = _classify(_filler(DAWSON) + _far_records("Tadarida brasiliensis", 20), index)
        assert res2.rows["822"].category == pg.CAT_IMPLAUSIBLE
        blocker = _rec("Tadarida brasiliensis", _dest(*DAWSON, 95, 3000))  # > R3, < 2 x R3
        res3, _ = _classify(_filler(DAWSON) + _far_records("Tadarida brasiliensis", 20) + [blocker], index)
        assert _row(res3, "822") is None


class TestSynonymSafeguard:
    def test_cross_landmass_synonym_record_is_uncertain(self, index):
        asian = [_rec("Urocitellus undulatus", (50.0 + 0.5 * i, 100.0)) for i in range(5)]
        near = _rec("Spermophilus undulatus", _dest(*DAWSON, 0, 50))
        res, resolver = _classify(_filler(DAWSON) + asian + [near], index)
        assert res.rows["193"].category == pg.CAT_FOSSIL_BROAD  # not native
        assert resolver.log["synonym_cross_landmass"]["Spermophilus undulatus"] == 1

    def test_synonym_on_the_accepted_landmass_is_kept(self, index):
        asian = [_rec("Urocitellus undulatus", (50.0 + 0.5 * i, 100.0)) for i in range(5)]
        siberian_syn = _rec("Spermophilus undulatus", (51.25, 101.0))
        res, resolver = _classify(_filler(DAWSON) + asian + [siberian_syn], index, site=(51.0, 100.5))
        assert res.rows["193"].category == pg.CAT_FOSSIL_NATIVE
        assert not resolver.log["synonym_cross_landmass"]

    def test_bundled_alias_maps_american_records_to_arctic_ground_squirrel(self, index):
        r = pg.NameResolver(index, pg.load_aliases(pg.default_alias_path()))
        assert r.resolve("Spermophilus undulatus", source="Neotoma:FAUNMAP",
                         lat=63.8, lon=-138.7)[0].key == "192"
        assert r.resolve("Spermophilus undulatus", source="PBDB", lat=51.0, lon=100.0)[0].key == "193"
        # Without a location a landmass-conditional rule never applies (GBIF names).
        assert r.resolve("Spermophilus undulatus", source="GBIF")[0].key == "193"


class TestMarineReptileClades:
    def test_bundled_clade_file_lists_marine_reptile_clades(self, index):
        clades = pg.load_clade_reasons(pg.default_no_verdict_clades_path())
        for name in ("Cheloniidae", "Dermochelyidae", "Laticaudinae", "Hydrophis", "Aipysurus"):
            assert clades[name] == "marine"
        assert "Hydrophiinae" not in clades  # would also exempt terrestrial elapids
        for name in ("Chlorophyta", "Zygnematophyceae", "Charophyceae"):
            assert clades[name] == "cosmopolitan_alga"

    def test_sea_turtle_never_implausible(self, index):
        clades = pg.load_clade_reasons(pg.default_no_verdict_clades_path())
        recs = _filler(DAWSON) + _far_records("Chelonia mydas", 20)
        res, _ = _classify(recs, index, clades=clades)
        assert _row(res, "702") is None and _row(res, "701") is None
        assert res.blocked_verdicts["no_verdict_clade"] >= 1


class TestMergeUnresolvedGbifGenus:
    def _genus_verdict(self, kingdom):
        row = _impl("411", "Morus", genus=True)
        row.kingdom = kingdom
        return {"411": row}

    def test_unresolved_gbif_name_of_same_kingdom_drops_genus_verdict(self):
        g = pg.GbifEntry(key="Morus nigra", name="Morus nigra", tier=1, occurrences=5,
                         genus_key="Morus", kingdom="Plantae")
        out = pg.merge_tables(_palaeo_with(self._genus_verdict("Plantae")), {"Morus nigra": g}, P,
                              gbif_basis_observation_only=True)
        assert "Morus" not in out

    def test_unresolved_gbif_name_of_other_kingdom_keeps_it(self):
        g = pg.GbifEntry(key="Morus capensis", name="Morus capensis", tier=1, occurrences=5,
                         genus_key="Morus", kingdom="Animalia")
        out = pg.merge_tables(_palaeo_with(self._genus_verdict("Plantae")), {"Morus capensis": g}, P,
                              gbif_basis_observation_only=True)
        assert out["Morus"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE_GENUS


def test_written_table_is_readable_by_read_regional_taxa(index, tmp_path):
    from fillet.io import read_regional_taxa

    res, _ = _classify(_filler(DAWSON) + _far_records("Mammuthus columbi", 10), index)
    rows = pg.merge_tables(res, {}, P, gbif_basis_observation_only=True)
    path = tmp_path / "t.tsv"
    pg.write_table(path, rows)
    table = read_regional_taxa(path)
    assert table["113"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE
    assert table["Mammuthus columbi"]["weight"] == "0.5"
    assert table["Rangifer tarandus"]["eco_support"] == "1"
