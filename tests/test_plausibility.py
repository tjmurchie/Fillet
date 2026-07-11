"""Tests for fillet.plausibility -- geographic region-matching correctness.

2026-07 audit finding: _bbox_to_region_name's named-region lookup table
includes "beringia": (150, 55, -140, 75) -- a bbox that straddles the
antimeridian (min_lon=150 > max_lon=-140, since Beringia spans the Bering
Strait between eastern Siberia and western Alaska). The plain
(min_lon + max_lon) / 2 midpoint formula gives +5 degrees (near Nigeria,
in the Gulf of Guinea) instead of the real center near +-175 degrees (the
dateline, where Beringia actually sits) -- making that entry unreachable
for ANY real query, including this project's own flagship Yukon/Beringian
palaeo-fauna dataset (Yukon archaeological sites during the last glacial
period are textbook eastern-Beringian mammoth-steppe fauna). Confirmed via
direct repro before fixing: a coastal bbox straddling the dateline near
Chukotka/western Alaska never matched "beringia", always some other
region, because the miscalculated center was thousands of km away.
"""
from __future__ import annotations

from fillet.plausibility import _bbox_to_region_name, _lon_center, expand_bbox


class TestLonCenter:
    def test_normal_bbox_uses_plain_midpoint(self):
        assert _lon_center(-141.0, -123.0) == -132.0

    def test_antimeridian_crossing_bbox_centers_near_dateline(self):
        # Beringia's own declared bbox: (150, 55, -140, 75)
        center = _lon_center(150.0, -140.0)
        assert center == -175.0

    def test_antimeridian_result_stays_in_valid_longitude_range(self):
        center = _lon_center(170.0, -170.0)
        assert -180.0 <= center <= 180.0


class TestBboxToRegionName:
    def test_beringian_coastal_site_resolves_to_beringia(self):
        """A site straddling the dateline near Chukotka/western Alaska --
        exactly where real Beringian archaeology sites sit -- must resolve
        to "beringia", not some other named region."""
        region = _bbox_to_region_name((170.0, 63.0, -165.0, 70.0))
        assert region == "beringia"

    def test_mainland_yukon_bbox_still_resolves_to_north_america(self):
        """Regression guard: the fix must not change results for the
        common (non-antimeridian-crossing) case this project actually uses."""
        region = _bbox_to_region_name((-141.0, 60.0, -123.0, 69.0))
        assert region == "north_america"

    def test_australia_bbox_resolves_to_australia(self):
        region = _bbox_to_region_name((130.0, -30.0, 140.0, -20.0))
        assert region == "australia"
