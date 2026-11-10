"""eco_support from regional_taxa: most-specific-first lookup, genus cap and
tier floor (relic_lca._eco_support_from_regional / _regional_row_tier)."""
from __future__ import annotations

import warnings

import pytest

from fillet.relic_lca import (
    ECO_SUPPORT_MIN_TIER_DEFAULT,
    ReadAssignment,
    _eco_support_from_regional,
    _normalise_eco_min_tier,
    _regional_row_confirms,
    _regional_row_tier,
    summarize_assignments,
)
from fillet.taxonomy import Taxon, Taxonomy


def _tax() -> Taxonomy:
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "33208": Taxon("33208", "1", "kingdom", "Metazoa"),
        "40674": Taxon("40674", "33208", "class", "Mammalia"),
        "91561": Taxon("91561", "40674", "order", "Artiodactyla"),
        "9895": Taxon("9895", "91561", "family", "Bovidae"),
        "27592": Taxon("27592", "9895", "subfamily", "Bovinae"),
        "9903": Taxon("9903", "27592", "genus", "Bos"),
        "9904": Taxon("9904", "9903", "species", "Bos gaurus"),
        "9913": Taxon("9913", "9903", "species", "Bos taurus"),
        "30522": Taxon("30522", "9913", "subspecies", "Bos taurus indicus"),
        "9905": Taxon("9905", "9903", "species", "Bos frontalis"),
        "99001": Taxon("99001", "9905", "subspecies", "Bos frontalis sub_a"),
        "99002": Taxon("99002", "9905", "subspecies", "Bos frontalis sub_b"),
        # Species placed directly under a family, no genus in the lineage.
        "77001": Taxon("77001", "9895", "species", "Bovidae sp. incertae"),
    }
    return Taxonomy(taxa)


TAX = _tax()


def _row(category: str, weight: str = "1.25") -> dict:
    return {"weight": weight, "plausibility_category": category}


# --------------------------------------------------------------------------
# _regional_row_tier
# --------------------------------------------------------------------------

class TestRegionalRowTier:
    @pytest.mark.parametrize("cat,tier", [
        ("extant_in_region", "native"),
        ("extant_nearby_region", "nearby"),
        ("extant_broad_region", "broad"),
        ("fossil_native", "native"),
        ("fossil_nearby", "nearby"),
        ("fossil_broad", "broad"),
        ("fossil_pleistocene", "native"),
        ("fossil_holocene", "native"),
        ("fossil_pleistocene_nearby", "nearby"),
        ("fossil_holocene_nearby", "nearby"),
        ("fossil_pleistocene_broad", "broad"),
        ("fossil_holocene_broad", "broad"),
        ("FOSSIL_Holocene_Nearby", "nearby"),
        ("implausible_fossil_range", "implausible"),
        ("implausible_fossil_range_genus", "implausible"),
        ("implausible_decoy_congener", "implausible"),
        ("genus_only_neutral", "neutral"),
        ("neutral", "neutral"),
        ("fossil_jurassicpark", "unknown"),
        ("fossil_jurassicpark_nearby", "unknown"),
        ("extant_somewhere", "unknown"),
        ("present", "unknown"),
    ])
    def test_category_vocabulary(self, cat, tier):
        assert _regional_row_tier(_row(cat)) == tier

    def test_category_column_alias(self):
        assert _regional_row_tier({"category": "extant_nearby_region"}) == "nearby"

    @pytest.mark.parametrize("row,tier", [
        ({}, "native"),
        ({"weight": ""}, "native"),
        ({"weight": "1.0"}, "native"),
        ({"weight": "1.5"}, "native"),
        ({"weight": "0.875"}, "unknown"),
        ({"weight": "0.5"}, "unknown"),
        ({"weight": "abc"}, "unknown"),
        ({"weight": "nan"}, "unknown"),
        ({"weight": "inf"}, "unknown"),
        ({"plausibility_category": "", "weight": "1.25"}, "native"),
    ])
    def test_legacy_blank_category_uses_weight(self, row, tier):
        assert _regional_row_tier(row) == tier

    def test_missing_row_is_unknown(self):
        assert _regional_row_tier(None) == "unknown"

    @pytest.mark.parametrize("cat,native,nearby,broad", [
        ("extant_in_region", True, True, True),
        ("extant_nearby_region", False, True, True),
        ("extant_broad_region", False, False, True),
        ("fossil_pleistocene_broad", False, False, True),
        ("implausible_fossil_range", False, False, False),
        ("genus_only_neutral", False, False, False),
        ("mystery", False, False, False),
    ])
    def test_confirms_by_floor(self, cat, native, nearby, broad):
        r = _row(cat)
        assert _regional_row_confirms(r, "native") is native
        assert _regional_row_confirms(r, "nearby") is nearby
        assert _regional_row_confirms(r, "broad") is broad

    def test_default_floor_is_nearby(self):
        assert ECO_SUPPORT_MIN_TIER_DEFAULT == "nearby"
        assert _regional_row_confirms(_row("extant_nearby_region")) is True
        assert _regional_row_confirms(_row("extant_broad_region")) is False


# --------------------------------------------------------------------------
# _eco_support_from_regional
# --------------------------------------------------------------------------

class TestEcoSupportFromRegional:
    def test_empty_or_none_table_is_false(self):
        assert _eco_support_from_regional("9904", TAX, {}) is False
        assert _eco_support_from_regional("9904", TAX, None) is False

    @pytest.mark.parametrize("name", ["Mammalia", "Artiodactyla", "Bovidae", "Bovinae", "Metazoa"])
    def test_above_genus_native_row_gives_no_support(self, name):
        reg = {name: _row("fossil_pleistocene")}
        assert _eco_support_from_regional("9904", TAX, reg) is False

    def test_above_genus_rows_by_taxid_give_no_support(self):
        reg = {"40674": _row("fossil_pleistocene"), "9895": _row("extant_in_region")}
        assert _eco_support_from_regional("9904", TAX, reg) is False

    def test_genus_row_native_supports_species(self):
        assert _eco_support_from_regional("9904", TAX, {"Bos": _row("fossil_pleistocene")}) is True
        assert _eco_support_from_regional("9904", TAX, {"9903": _row("extant_in_region")}) is True

    def test_genus_row_nearby_supports_species(self):
        assert _eco_support_from_regional("9904", TAX, {"Bos": _row("extant_nearby_region")}) is True

    def test_genus_row_broad_gives_no_support(self):
        assert _eco_support_from_regional("9904", TAX, {"Bos": _row("extant_broad_region")}) is False
        assert _eco_support_from_regional("9904", TAX, {"Bos": _row("fossil_pleistocene_broad")}) is False

    def test_species_row_nearby_supports(self):
        reg = {"Bos gaurus": _row("fossil_holocene_nearby", "0.875")}
        assert _eco_support_from_regional("9904", TAX, reg) is True

    def test_species_row_broad_gives_no_support(self):
        reg = {"Bos gaurus": _row("extant_broad_region", "0.55")}
        assert _eco_support_from_regional("9904", TAX, reg) is False

    def test_broad_species_row_not_rescued_by_native_genus(self):
        reg = {"Bos gaurus": _row("extant_broad_region", "0.55"), "Bos": _row("extant_in_region")}
        assert _eco_support_from_regional("9904", TAX, reg) is False

    def test_implausible_species_under_supportive_genus_is_false(self):
        reg = {
            "Bos gaurus": _row("implausible_fossil_range", "0.5"),
            "Bos": _row("fossil_native"),
            "Bovidae": _row("fossil_native"),
        }
        assert _eco_support_from_regional("9904", TAX, reg) is False
        # The sibling with no row of its own still gets the genus support.
        assert _eco_support_from_regional("9913", TAX, reg) is True

    def test_genus_only_neutral_gives_no_support(self):
        reg = {"Bos": _row("genus_only_neutral", "1.0")}
        assert _eco_support_from_regional("9904", TAX, reg) is False
        assert _eco_support_from_regional("9903", TAX, reg) is False

    def test_unknown_category_gives_no_support(self):
        assert _eco_support_from_regional("9904", TAX, {"Bos gaurus": _row("present")}) is False
        assert _eco_support_from_regional("9904", TAX, {"Bos": _row("fossil_jurassicpark")}) is False

    def test_unknown_species_row_blocks_coarser_genus(self):
        reg = {"Bos gaurus": _row("present"), "Bos": _row("extant_in_region")}
        assert _eco_support_from_regional("9904", TAX, reg) is False

    def test_taxid_key_is_checked_like_name(self):
        assert _eco_support_from_regional("9904", TAX, {"9904": _row("extant_in_region")}) is True

    def test_self_match_at_any_rank(self):
        # A taxon's own row always applies, whatever its rank.
        assert _eco_support_from_regional("9895", TAX, {"Bovidae": _row("extant_in_region")}) is True
        assert _eco_support_from_regional("9903", TAX, {"Bos": _row("extant_in_region")}) is True

    def test_genus_rank_call_does_not_use_family(self):
        assert _eco_support_from_regional("9903", TAX, {"Bovidae": _row("extant_in_region")}) is False

    def test_lineage_without_genus_matches_self_only(self):
        reg = {"Bovidae": _row("extant_in_region")}
        assert _eco_support_from_regional("77001", TAX, reg) is False
        reg = {"Bovidae sp. incertae": _row("extant_in_region")}
        assert _eco_support_from_regional("77001", TAX, reg) is True

    def test_subspecies_uses_species_then_genus(self):
        assert _eco_support_from_regional("30522", TAX, {"Bos taurus": _row("extant_in_region")}) is True
        assert _eco_support_from_regional("30522", TAX, {"Bos": _row("extant_in_region")}) is True
        reg = {"Bos taurus": _row("implausible_fossil_range"), "Bos": _row("extant_in_region")}
        assert _eco_support_from_regional("30522", TAX, reg) is False
        assert _eco_support_from_regional("30522", TAX, {"Bovidae": _row("extant_in_region")}) is False

    # descendant-name matching (species rank only), unchanged behaviour
    def test_descendant_name_rescues_species(self):
        reg = {"Bos frontalis sub_a": _row("extant_in_region")}
        assert _eco_support_from_regional("9905", TAX, reg) is True

    def test_descendant_any_confirming_row_suffices(self):
        reg = {
            "Bos frontalis sub_a": _row("implausible_fossil_range"),
            "Bos frontalis sub_b": _row("extant_nearby_region"),
        }
        assert _eco_support_from_regional("9905", TAX, reg) is True

    def test_descendant_block_decides_before_genus(self):
        reg = {"Bos frontalis sub_a": _row("implausible_fossil_range"), "Bos": _row("extant_in_region")}
        assert _eco_support_from_regional("9905", TAX, reg) is False

    def test_descendants_not_used_for_genus_rank(self):
        reg = {"Bos gaurus": _row("extant_in_region")}
        assert _eco_support_from_regional("9903", TAX, reg) is False

    def test_own_row_beats_descendants(self):
        reg = {"Bos frontalis": _row("extant_broad_region"), "Bos frontalis sub_a": _row("extant_in_region")}
        assert _eco_support_from_regional("9905", TAX, reg) is False

    def test_min_tier_knob(self):
        reg = {"Bos": _row("extant_broad_region")}
        assert _eco_support_from_regional("9904", TAX, reg, "broad") is True
        assert _eco_support_from_regional("9904", TAX, reg, "nearby") is False
        reg = {"Bos": _row("extant_nearby_region")}
        assert _eco_support_from_regional("9904", TAX, reg, "native") is False
        assert _eco_support_from_regional("9904", TAX, reg, "nearby") is True

    def test_min_tier_broad_still_rejects_implausible_and_neutral(self):
        for cat in ("implausible_fossil_range", "genus_only_neutral", "mystery"):
            assert _eco_support_from_regional("9904", TAX, {"Bos gaurus": _row(cat)}, "broad") is False


class TestNormaliseMinTier:
    def test_defaults(self):
        assert _normalise_eco_min_tier(None) == "nearby"
        assert _normalise_eco_min_tier("") == "nearby"

    @pytest.mark.parametrize("v", ["native", "Nearby", " BROAD "])
    def test_valid(self, v):
        assert _normalise_eco_min_tier(v) == v.strip().lower()

    def test_invalid_warns_and_uses_default(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            assert _normalise_eco_min_tier("everywhere") == "nearby"
        assert any("eco_support_min_tier" in str(w.message) for w in caught)


# --------------------------------------------------------------------------
# summarize_assignments wiring
# --------------------------------------------------------------------------

def _assignments(taxid: str, n: int = 3):
    return [
        ReadAssignment(
            read_id=f"r{i}", sample_id="S1", assigned_taxid=taxid,
            assigned_name="", assigned_rank="",
            posterior=0.9, entropy=0.1,
            status="assigned", reason="",
            n_hits_raw=3, n_hits_used=3,
            best_hit_taxid=taxid, best_hit_name="",
            best_bitscore=300.0, best_pident=95.0, best_qcov=0.9, best_aln_len=50,
            best_subject_id="acc1",
            lca_taxid=taxid, lca_name="",
            damage_ct_5p=0.0, damage_ga_3p=0.0, damage_score=0.0,
            damage_computable=False,
        )
        for i in range(n)
    ]


def _summary_row(regional, summary_cfg=None, taxid="9904"):
    cfg = {"summary": {"min_direct_reads_for_output": 1, **(summary_cfg or {})}}
    rows = summarize_assignments(TAX, _assignments(taxid), config=cfg, regional_taxa=regional)
    return next(s for s in rows if s.taxid == taxid)


class TestSummarizeWiring:
    def test_class_row_no_longer_adds_support_line(self):
        base = _summary_row({})
        mammalia = _summary_row({"Mammalia": _row("fossil_pleistocene")})
        assert mammalia.eco_support is False
        assert mammalia.n_support_lines == base.n_support_lines
        assert mammalia.authenticity_tier == base.authenticity_tier

    def test_genus_native_adds_support_line(self):
        base = _summary_row({})
        row = _summary_row({"Bos": _row("fossil_pleistocene")})
        assert row.eco_support is True
        assert row.n_support_lines == base.n_support_lines + 1

    def test_min_tier_config_knob(self):
        reg = {"Bos": _row("extant_broad_region", "0.55")}
        assert _summary_row(reg).eco_support is False
        assert _summary_row(reg, {"eco_support_min_tier": "broad"}).eco_support is True

    def test_implausible_species_row_feeds_eco_implausibility_flag(self):
        reg = {"Bos gaurus": _row("implausible_fossil_range", "0.5"), "Bos": _row("fossil_native")}
        row = _summary_row(reg)
        assert row.eco_support is False
        assert row.eco_implausibility_flag is True
        # Bos taurus (no own row) still supported by the genus row.
        assert _summary_row(reg, taxid="9913").eco_support is True
