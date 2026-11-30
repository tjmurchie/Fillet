"""Site model tests (Qt-free, offline): geometry against the table builder, the command, validation, sheet sites."""
from __future__ import annotations

import argparse
import os

import pytest

from fillet import plausibility
from fillet.wizard import sitegeo
from fillet.wizard.sitegeo import SiteSpec


def _point(**kw) -> SiteSpec:
    base = dict(name="yukon", mode="point", lat=64.06, lon=-139.43, precision="site", age_years=14000.0)
    base.update(kw)
    return SiteSpec(**base)


def _codes(spec):
    return [i.code for i in sitegeo.validate(spec)]


# ---------------------------------------------------------------------------------------- geometry

@pytest.mark.parametrize("lat,lon,precision", [(0.0, 10.0, "precise"), (45.5, -120.0, "site"), (64.06, -139.43, "local"),
                                               (78.0, 15.0, "region"), (-54.8, -68.3, "site")])
def test_native_bbox_matches_the_table_builder(lat, lon, precision):
    spec = _point(lat=lat, lon=lon, precision=precision)
    radius = plausibility.POINT_PRECISION_RADIUS_KM[precision]
    assert sitegeo.radius_km(spec) == radius
    assert sitegeo.native_bbox(spec) == plausibility.point_to_bbox(lat, lon, radius)


def test_explicit_radius_overrides_the_precision():
    spec = _point(radius_km=25.0, precision="region")
    assert sitegeo.radius_km(spec) == 25.0
    assert sitegeo.native_bbox(spec) == plausibility.point_to_bbox(64.06, -139.43, 25.0)


def test_bbox_site_returns_its_own_box_and_a_point_needs_coordinates():
    assert sitegeo.native_bbox(SiteSpec(name="b", mode="bbox", bbox=(-130, 48, -120, 55))) == (-130.0, 48.0, -120.0, 55.0)
    with pytest.raises(ValueError):
        sitegeo.native_bbox(SiteSpec(name="b", mode="bbox"))
    with pytest.raises(ValueError):
        sitegeo.native_bbox(SiteSpec(name="p", mode="point"))


def test_tier_boxes_widen_with_age_and_nest():
    modern = sitegeo.tier_bboxes(_point(age_years=0.0))
    old = sitegeo.tier_bboxes(_point(age_years=50000.0))
    assert len(modern) == len(old) == 3

    def width(b):
        return b[2] - b[0]
    assert width(modern[0]) < width(modern[1]) < width(modern[2])
    assert width(old[0]) > width(modern[0])


def test_tier_scale_overrides_come_from_the_evidence():
    default = sitegeo.tier_bboxes(_point())
    wide = sitegeo.tier_bboxes(_point(evidence={"tier2-scale": 5.0}))
    assert default[0] == wide[0] and wide[1][2] - wide[1][0] > default[1][2] - default[1][0]


def test_age_period_and_scale_follow_the_builders_table():
    assert sitegeo.age_label(0) == "Holocene"
    assert sitegeo.age_label(14000) == "late Pleistocene"
    assert sitegeo.age_label(700000) == "Pleistocene"
    assert sitegeo.age_scale(14000) == 1.5
    bands = sitegeo.age_bands()
    assert [b["label"] for b in bands][:2] == ["Holocene", "late Pleistocene"] and bands[-1]["label"] == "Mesozoic"


def test_group_names_are_the_builders_groups():
    names = sitegeo.group_names()
    assert {"animals", "plants", "fungi", "mammals", "birds", "fish", "vertebrates"} <= set(names)


def test_flyguide_dir_is_none_or_a_folder_with_the_query_script(monkeypatch, tmp_path):
    monkeypatch.setenv("FLYGUIDE_DIR", str(tmp_path))
    found = sitegeo.flyguide_dir()
    assert found is None or (found / "gbif_query.py").exists()
    (tmp_path / "gbif_query.py").write_text("")
    assert sitegeo.flyguide_dir() == tmp_path


def test_antimeridian_check():
    assert sitegeo.crosses_antimeridian((170, 60, -170, 70)) and not sitegeo.crosses_antimeridian((-130, 48, -120, 55))


# ------------------------------------------------------------------------------------------ command

def test_argv_golden_for_a_point(tmp_path):
    spec = _point()
    argv = sitegeo.plausibility_argv(spec, "/o/yukon.regional_taxa.tsv", python="/py")
    assert argv == ["/py", "-m", "fillet.cli", "plausibility", "--point=64.06,-139.43", "--precision", "site",
                    "--age-years", "14000", "--taxa", "animals", "plants", "--out", "/o/yukon.regional_taxa.tsv"]


def test_argv_golden_for_a_box_with_everything_switched():
    spec = SiteSpec(name="vi", mode="bbox", bbox=(-130, 48, -120.5, 55), age_years=0.0, taxa_groups=("birds",),
                    use_gbif=False, use_palaeo=False, nodes="/t/nodes.dmp", names="/t/names.dmp",
                    evidence={"pollen-max-tier": "native", "gbif-min-observations": 5})
    assert sitegeo.plausibility_argv(spec, "/o/t.tsv", python="/py")[4:] == [
        "--bbox=-130,48,-120.5,55", "--age-years", "0", "--taxa", "birds", "--out", "/o/t.tsv", "--no-gbif",
        "--no-palaeo", "--nodes", "/t/nodes.dmp", "--names", "/t/names.dmp", "--gbif-min-observations", "5",
        "--pollen-max-tier", "native"]


def test_radius_replaces_precision_in_the_command():
    flags = [g[0] for g in sitegeo.plausibility_groups(_point(radius_km=12.5), "/o/t.tsv")]
    assert "--radius-km" in flags and "--precision" not in flags


def test_extra_groups_are_appended_last():
    groups = sitegeo.plausibility_groups(_point(), "/o/t.tsv", extra=[["--implausible-weight", "0.4"]])
    assert groups[-1] == ["--implausible-weight", "0.4"]


@pytest.mark.parametrize("spec", [_point(), _point(radius_km=30.0, use_gbif=False),
                                  SiteSpec(name="b", mode="bbox", bbox=(-130.0, 48.0, -120.0, 55.0),
                                           evidence={"pollen-distance-factor": 3.0})])
def test_the_command_is_accepted_by_the_real_parser(spec):
    from fillet import cli
    parser = cli.build_parser()
    argv = sitegeo.plausibility_argv(spec, "/o/t.tsv", python="/py")[3:]
    ns = parser.parse_args(cli._normalize_negative_valued_args(argv))
    assert isinstance(ns, argparse.Namespace) and ns.output == "/o/t.tsv" and ns.age_years == spec.age_years


def test_missing_geometry_is_a_value_error():
    with pytest.raises(ValueError):
        sitegeo.plausibility_groups(SiteSpec(name="p", mode="point"), "/o/t.tsv")
    with pytest.raises(ValueError):
        sitegeo.plausibility_groups(SiteSpec(name="b", mode="bbox"), "/o/t.tsv")


# -------------------------------------------------------------------------------------------- paths

def test_output_paths_follow_the_builders_companion_names(tmp_path):
    paths = sitegeo.output_paths(str(tmp_path), "Dawson City / 1")
    assert paths["table"] == str(tmp_path / "Dawson_City___1.regional_taxa.tsv")
    companion = plausibility._companion_path(paths["table"], ".provenance.json")
    assert paths["provenance"] == str(companion)
    assert paths["unresolved"] == str(plausibility._companion_path(paths["table"], ".unresolved_names.tsv"))
    assert paths["log"].endswith("prepare_site_Dawson_City___1.console.log")
    assert sitegeo.registry_id("Dawson City / 1") == "site_Dawson_City___1"
    assert sitegeo.slug("") == "site"


def test_registry_note_text():
    assert sitegeo.registry_note(_point()) == "64.06,-139.43 r=60km age=14000"
    assert sitegeo.registry_note(SiteSpec(name="b", mode="bbox", bbox=(-130, 48, -120, 55))) == "bbox=-130,48,-120,55 age=0"


# ----------------------------------------------------------------------------------------- validate

def test_a_good_point_has_only_notes_and_warnings():
    codes = _codes(_point())
    assert "SITE_NO_TAXONOMY" in codes
    assert not [i for i in sitegeo.validate(_point()) if i.severity == "error"]


@pytest.mark.parametrize("change,code", [
    (dict(lat=91.0), "SITE_LAT_RANGE"), (dict(lat=None), "SITE_LAT_RANGE"), (dict(lon=-181.0), "SITE_LON_RANGE"),
    (dict(lat=float("nan")), "SITE_LAT_RANGE"), (dict(radius_km=0.0), "SITE_RADIUS"),
    (dict(precision="exact"), "SITE_PRECISION"), (dict(age_years=-1.0), "SITE_AGE_RANGE"),
    (dict(taxa_groups=()), "SITE_TAXA_EMPTY"), (dict(name=" "), "SITE_NAME_EMPTY"), (dict(mode="circle"), "SITE_MODE"),
    (dict(nodes="/t/nodes.dmp"), "SITE_TAXONOMY_PAIR"), (dict(use_gbif=False, use_palaeo=False), "SITE_NO_SOURCES"),
    (dict(age_years=300.0), "SITE_PALAEO_YOUNG"), (dict(taxa_groups=("animals", "dinosaurs")), "SITE_TAXA_UNKNOWN"),
])
def test_point_validation(change, code):
    assert code in _codes(_point(**change))


def test_validation_findings_belong_to_the_site_page_and_have_known_severities():
    issues = sitegeo.validate(_point(lat=100.0, age_years=100.0))
    assert issues and all(i.page == "site" for i in issues)
    by = {i.code: i.severity for i in issues}
    assert by["SITE_LAT_RANGE"] == "error" and by["SITE_PALAEO_YOUNG"] == "warning"


@pytest.mark.parametrize("box,code", [
    ((-120, 48, -130, 55), "SITE_BBOX_ANTIMERIDIAN"), ((-130, 55, -120, 48), "SITE_BBOX_ORDER"),
    ((-130, 48, -130, 55), "SITE_BBOX_ORDER"), ((-130, 48, -120), "SITE_BBOX_ORDER"), (None, "SITE_BBOX_ORDER"),
    ((-200, 48, -120, 55), "SITE_LON_RANGE"), ((-130, 48, -120, 95), "SITE_LAT_RANGE"),
])
def test_box_validation(box, code):
    assert code in _codes(SiteSpec(name="b", mode="bbox", bbox=box, age_years=1000.0))


def test_a_good_box_and_a_complete_taxonomy_pair_are_clean():
    spec = SiteSpec(name="b", mode="bbox", bbox=(-130, 48, -120, 55), age_years=1000.0, nodes="/n", names="/m")
    assert _codes(spec) == []


# -------------------------------------------------------------------------------------- sheet sites

COLUMNS = ["library_id", "latitude", "longitude", "age_BP", "eco_precision", "eco_radius_km", "eco_taxa"]


def test_sheet_sites_are_unique_by_the_builders_rounding():
    rows = [
        ["a", "64.06001", "-139.43001", "14000", "", "", ""],
        ["b", "64.06003", "-139.43002", "14000.04", "site", "", "plants, animals"],     # same site after rounding
        ["c", "64.5", "-139.0", "9000", "local", "", ""],
        ["d", "", "-139.0", "9000", "", "", ""],                                           # no latitude: skipped
        ["e", "x", "y", "9000", "", "", ""],                                                # not numbers: skipped
        ["f", "64.06", "-139.43", "14000", "", "60", "animals,plants"],                  # radius 60 = the site preset
    ]
    sites = sitegeo.sheet_sites(COLUMNS, rows)
    assert len(sites) == 2
    first, second = sites
    assert (first.lat, first.lon, first.age_years) == (64.06001, -139.43001, 14000.0)
    assert sitegeo.radius_km(first) == 60.0 and first.taxa_groups == ("animals", "plants")
    assert second.precision == "local" and sitegeo.radius_km(second) == 200.0


def test_sheet_site_key_rounds_like_the_cache_key():
    a = _point(lat=64.0604, lon=-139.4296, age_years=14000.04, taxa_groups=("Plants", "animals"))
    b = _point(lat=64.0601, lon=-139.4304, age_years=14000.0, taxa_groups=("animals", "plants"))
    assert sitegeo.site_key(a) == sitegeo.site_key(b) == (64.06, -139.43, 14000.0, 60.0, ("animals", "plants"))
    assert sitegeo.site_key(a) != sitegeo.site_key(_point(age_years=14000.2))


def test_sheet_sites_defaults_and_aliases():
    rows = [["1", "10", "20", "", "", "", ""], ["2", "10", "20", "oops", "weird", "oops", ""]]
    (only,) = sitegeo.sheet_sites(COLUMNS, rows)
    assert only.age_years == 0.0 and only.precision == "site" and only.radius_km is None
    assert only.taxa_groups == sitegeo.DEFAULT_TAXA
    alias = sitegeo.sheet_sites(["Latitude", "Longitude", "age_years_BP"], [["5", "6", "700"]])
    assert [(s.lat, s.lon, s.age_years) for s in alias] == [(5.0, 6.0, 700.0)]
    assert sitegeo.sheet_sites(["library_id"], [["x"]]) == []


def test_sheet_sites_read_exactly_the_columns_the_batch_reads():
    # the batch ignores lat / lon / age_years: so does the pre-build
    assert sitegeo.sheet_sites(["lat", "lon", "age_bp"], [["5", "6", "700"]]) == []
    assert sitegeo.sheet_sites(["latitude", "long", "age_bp"], [["5", "6", "700"]]) == []
    (no_age,) = sitegeo.sheet_sites(["latitude", "longitude", "age_years"], [["5", "6", "700"]])
    assert no_age.age_years == 0.0
    # age_bp wins; a blank age_bp falls back to age_years_bp
    (both,) = sitegeo.sheet_sites(["latitude", "longitude", "age_bp", "age_years_bp"], [["5", "6", "", "900"]])
    assert both.age_years == 900.0
    (first,) = sitegeo.sheet_sites(["latitude", "longitude", "age_bp", "age_years_bp"], [["5", "6", "400", "900"]])
    assert first.age_years == 400.0
    # the precision is lower-cased, as in the batch ("Local" is 200 km, not an unknown value read as 60 km)
    (local,) = sitegeo.sheet_sites(["latitude", "longitude", "eco_precision"], [["5", "6", "Local"]])
    assert local.precision == "local" and sitegeo.radius_km(local) == 200.0


def test_emitted_site_flags_parse_with_the_real_parser_for_negative_values():
    from fillet.cli import build_parser
    south = _point(lat=-33.5, lon=151.2)
    args = build_parser().parse_args(sitegeo.plausibility_argv(south, "/o/t.tsv", python="/py")[3:])
    assert args.point == "-33.5,151.2" and args.bbox is None
    west = SiteSpec(name="bc", mode="bbox", bbox=(-130, 48, -120, 55), age_years=14000.0)
    args = build_parser().parse_args(sitegeo.plausibility_argv(west, "/o/t.tsv", python="/py")[3:])
    assert args.bbox == "-130,48,-120,55"
    across = SiteSpec(name="bering", mode="bbox", bbox=(170, 60, -170, 70), age_years=14000.0)
    args = build_parser().parse_args(sitegeo.plausibility_argv(across, "/o/t.tsv", python="/py")[3:])
    assert args.bbox == "170,60,-170,70"


def test_a_box_across_the_dateline_is_a_note_not_an_error():
    spec = SiteSpec(name="bering", mode="bbox", bbox=(170, 60, -170, 70), age_years=14000.0)
    found = [i for i in sitegeo.validate(spec) if i.code == "SITE_BBOX_ANTIMERIDIAN"]
    assert found and found[0].severity == "info"
    assert not [i for i in sitegeo.validate(spec) if i.severity == "error"]
    assert sitegeo.crosses_antimeridian(spec.bbox)


# ---------------------------------------------------------------------------------- profile mapping

def test_table_round_trip():
    spec = _point(radius_km=20.0, use_gbif=False, taxa_groups=("fish",))
    table = sitegeo.table_from_spec(spec)
    assert list(table)[:2] == ["name", "mode"] and "precision" not in table and table["radius_km"] == 20.0
    back = sitegeo.spec_from_table(table)
    assert back == spec.replace(precision="site")
    box = SiteSpec(name="b", mode="bbox", bbox=(-130, 48, -120, 55), age_years=5.0)
    assert sitegeo.spec_from_table(sitegeo.table_from_spec(box)) == box.replace(bbox=(-130.0, 48.0, -120.0, 55.0))


def test_site_keys_cover_the_table():
    assert set(sitegeo.table_from_spec(_point())) <= set(sitegeo.SITE_KEYS)
    assert set(sitegeo.table_from_spec(SiteSpec(name="b", mode="bbox", bbox=(1, 2, 3, 4)))) <= set(sitegeo.SITE_KEYS)
