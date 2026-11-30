"""Qt-free tests of the sites derived from the sample metadata (markers, bounding box, age window, palaeo statement)."""
from __future__ import annotations

import os
import sys

import pytest

from fillet.wizard import metasites as ms
from fillet.wizard.emit import Sheet
from fillet.wizard.sheetedit import SitePoint


def P(name, lat, lon, age=None, problems=()):
    return SitePoint(name, lat, lon, age, tuple(problems))


def test_no_points_gives_empty_result():
    d = ms.derive([])
    assert not d.has_sites and d.bbox is None and d.window_min is None and ms.summary(d) == ""


def test_single_site_gets_point_sized_box_not_margin():
    d = ms.derive([P("a", 64.06, -139.43, 20000)])
    w, s, e, n = d.bbox
    assert w < -139.43 < e and s < 64.06 < n
    assert (n - s) < 3.0                                   # about 100 km each way, far less than the 5 degree margin
    assert d.n_sites == 1 and not d.crosses_dateline


def test_two_sites_get_margin_in_every_direction():
    d = ms.derive([P("a", 10, 20), P("b", 30, 40)], margin_deg=5)
    assert d.core_bbox == (20, 10, 40, 30)
    assert d.bbox == (15, 5, 45, 35)


def test_margin_is_configurable_and_zero_allowed():
    d = ms.derive([P("a", 10, 20), P("b", 30, 40)], margin_deg=0)
    assert d.bbox == d.core_bbox


def test_latitude_margin_clamps_at_poles():
    d = ms.derive([P("a", 80, 0), P("b", -88, 10)], margin_deg=5)
    assert d.bbox[1] == -90 and d.bbox[3] == 85


def test_dateline_crossing_uses_west_greater_than_east():
    d = ms.derive([P("a", 60, 170), P("b", 65, -170)], margin_deg=5)
    assert d.crosses_dateline
    assert d.core_bbox[0] == 170 and d.core_bbox[2] == -170
    assert d.bbox[0] == 165 and d.bbox[2] == -165


def test_margin_across_dateline_wraps():
    d = ms.derive([P("a", 0, 178), P("b", 0, 179)], margin_deg=5)
    assert d.bbox[0] == 173 and d.bbox[2] == -176 and d.crosses_dateline


def test_normal_box_near_zero_does_not_cross():
    d = ms.derive([P("a", 0, -10), P("b", 0, 10)])
    assert not d.crosses_dateline and d.core_bbox[0] == -10 and d.core_bbox[2] == 10


def test_wide_spread_becomes_whole_globe_longitudes():
    d = ms.derive([P("a", 0, -170), P("b", 0, -60), P("c", 0, 50), P("d", 0, 160)], margin_deg=60)
    assert d.bbox[0] == -180 and d.bbox[2] == 180


def test_lon_extent_prefers_normal_box_on_tie_and_smallest_arc():
    assert ms.lon_extent([0, 180]) == (0, 180)
    assert ms.lon_extent([-170, 170]) == (170, -170)
    assert ms.lon_extent([10]) == (10, 10)
    with pytest.raises(ValueError):
        ms.lon_extent([])


def test_invalid_points_are_ignored_and_reported():
    d = ms.derive([P("ok", 10, 20, 1000), P("bad", None, 20, 5, ["latitude is empty"]), P("worse", None, None)])
    assert len(d.markers) == 1 and d.n_rows == 3
    assert any(p.startswith("bad: ") and "latitude is empty" in p for p in d.problems)
    assert any(p.startswith("worse: ") for p in d.problems)
    assert d.age_min == d.age_max == 1000           # ages of unlocated rows do not count


def test_age_window_with_margin_and_units():
    d = ms.derive([P("a", 1, 1, 10000), P("b", 2, 2, 20000)])
    assert (d.age_min, d.age_max) == (10000, 20000)
    assert d.window_min == 9000 and d.window_max == 21000       # 10% of the 10000 spread
    assert d.representative_age == 20000


def test_single_age_margin_is_fraction_of_half_the_age():
    d = ms.derive([P("a", 1, 1, 15000)])
    assert (d.window_min, d.window_max) == (14250, 15750)


def test_age_window_never_below_zero_and_zero_ages():
    d = ms.derive([P("a", 1, 1, 0), P("b", 2, 2, 100)])
    assert d.window_min == 0
    d0 = ms.derive([P("a", 1, 1, 0)])
    assert (d0.window_min, d0.window_max) == (0, 0)


def test_no_ages_gives_no_window():
    d = ms.derive([P("a", 1, 1), P("b", 2, 2)])
    assert d.window_min is None and d.n_with_age == 0 and d.n_modern == 2 and not d.palaeo_applies


def test_modern_samples_flagged_and_palaeo_threshold_is_500():
    d = ms.derive([P("a", 1, 1, 500), P("b", 2, 2, 501), P("c", 3, 3, 100)])
    assert d.n_palaeo == 1 and d.n_modern == 2 and d.palaeo_applies
    assert "applies to the 1 sample older than 500" in ms.palaeo_text(d.n_palaeo, d.n_modern)
    only_modern = ms.derive([P("a", 1, 1, 100)])
    assert "not used" in ms.palaeo_text(only_modern.n_palaeo, only_modern.n_modern)
    assert "Neotoma" in ms.palaeo_text(2, 0)


def test_unit_conversion():
    assert ms.age_to_years(15, "ka") == 15000
    assert ms.age_to_years(2.5, "Ma") == 2_500_000
    assert ms.age_to_years(300, "yr") == 300
    assert ms.years_to_unit(15000, "ka") == 15
    assert ms.age_to_years(1, "KA") == 1000
    with pytest.raises(ValueError):
        ms.age_to_years(1, "Gyr")
    assert ms.format_age(300) == "300 yr" and ms.format_age(15000) == "15 ka" and ms.format_age(2_500_000) == "2.5 Ma"


def test_summary_text_and_manual_overrides():
    d = ms.derive([P("a", 10, 20, 10000), P("b", 30, 40, 20000)])
    text = ms.summary(d)
    assert "2 sites" in text and "west 15" in text and "9 ka to 21 ka" in text and "fossil layer applies" in text
    manual = ms.summary(d, window=(0, 300), bbox=(0, 0, 1, 1))
    assert "not used" in manual and "west 0, south 0, east 1, north 1" in manual and "0 yr to 300 yr" in manual
    wide = ms.summary(d, window=(0, 9000))
    assert "age window" in wide


def test_derive_from_sheet_reads_columns():
    sheet = Sheet(["library_id", "r1_path", "platform", "latitude", "longitude", "age_BP"],
                  [["a", "x", "MiSeq", "10", "20", "12000"], ["b", "x", "MiSeq", "30", "40", "8000"],
                   ["c", "x", "MiSeq", "", "", ""]])
    d = ms.derive_from_sheet(sheet)
    assert d.n_sites == 2 and d.age_max == 12000 and d.n_rows == 2
    assert not ms.derive_from_sheet(None).has_sites
    assert not ms.derive_from_sheet(Sheet([], [])).has_sites


def test_demo_metadata_file():
    path = os.path.join(os.environ.get("FILLET_TEST_DEMO_DIR") or os.path.join(os.sep, "nonexistent-fillet-test-data", "demo"), "Yukon_demo_metadata.tsv")
    if not os.path.exists(path):
        pytest.skip("demo metadata absent")
    from fillet.wizard.emit import read_sheet
    d = ms.derive_from_sheet(read_sheet(path))
    assert d.n_sites == 1 and d.age_max == 20000 and d.palaeo_applies


def test_site_table_point_for_one_site_box_for_several():
    one = ms.site_table(ms.derive([P("a", 64.06, -139.43, 20000)]))
    assert one["mode"] == "point" and one["lat"] == 64.06 and one["age_years"] == 20000.0 and one["name"] == "metadata_sites"
    many = ms.site_table(ms.derive([P("a", 10, 20, 100), P("b", 30, 40, 900)]), name="x")
    assert many["mode"] == "bbox" and many["bbox"] == [15.0, 5.0, 45.0, 35.0] and many["age_years"] == 900.0
    custom = ms.site_table(ms.derive([P("a", 10, 20, 100)]), bbox=(1, 2, 3, 4), age_years=7)
    assert custom["mode"] == "bbox" and custom["bbox"] == [1.0, 2.0, 3.0, 4.0] and custom["age_years"] == 7.0
    assert ms.site_table(ms.derive([])) == {}


def test_site_table_leaves_the_age_unset_when_the_sheet_has_no_ages():
    d = ms.derive([P("a", 10, 20, None)])
    assert d.representative_age is None
    table = ms.site_table(d)
    assert table["mode"] == "point" and "age_years" not in table
    assert ms.site_table(d, age_years=300)["age_years"] == 300.0     # a chosen age is still used


def test_module_is_qt_free():
    import subprocess
    code = "import sys; import fillet.wizard.metasites; assert not any(m.startswith(('PyQt', 'PySide')) for m in sys.modules)"
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0
