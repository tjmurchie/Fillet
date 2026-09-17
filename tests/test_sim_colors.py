"""Tests for the shared FP-category color module (fillet.sim_colors).

Guards against exactly the regression this module was created to prevent:
the GUI and offline figure scripts silently drifting to two different hex
values for the same category (project memory's pending-decisions item 27).
"""
from fillet.sim_colors import (
    FP_BUCKET_COLORS,
    SIM_FP_MODERATE,
    SIM_FP_MODERATE_ANCESTRAL,
    SIM_FP_MODERATE_SPECIES,
    SIM_FP_SEVERE,
    SIM_FP_SEVERE_ANCESTRAL,
    SIM_FP_SEVERE_SPECIES,
)


def test_all_values_are_hex_strings():
    for value in (
        SIM_FP_MODERATE_SPECIES,
        SIM_FP_MODERATE_ANCESTRAL,
        SIM_FP_SEVERE_SPECIES,
        SIM_FP_SEVERE_ANCESTRAL,
    ):
        assert isinstance(value, str)
        assert value.startswith("#")
        assert len(value) == 7


def test_species_and_ancestral_are_distinct_per_severity():
    assert SIM_FP_MODERATE_SPECIES != SIM_FP_MODERATE_ANCESTRAL
    assert SIM_FP_SEVERE_SPECIES != SIM_FP_SEVERE_ANCESTRAL


def test_moderate_and_severe_aliases_match_species_variant():
    # The un-split parent category aliases to its "species" (concrete-claim)
    # sub-value -- matches gui/main_window.py's own SIM_FP_MODERATE/SEVERE.
    assert SIM_FP_MODERATE == SIM_FP_MODERATE_SPECIES
    assert SIM_FP_SEVERE == SIM_FP_SEVERE_SPECIES


def test_fp_bucket_colors_matches_offline_script_key_convention():
    assert FP_BUCKET_COLORS == {
        "FP_moderate_ancestral": SIM_FP_MODERATE_ANCESTRAL,
        "FP_severe_ancestral": SIM_FP_SEVERE_ANCESTRAL,
        "FP_moderate_species": SIM_FP_MODERATE_SPECIES,
        "FP_severe_species": SIM_FP_SEVERE_SPECIES,
    }


def test_gui_qcolors_match_shared_hex_source(qtbot=None):
    """gui/main_window.py's QColor constants must resolve to these exact hex
    values -- this is the regression this module exists to prevent."""
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from fillet.gui import main_window

    assert main_window.SIM_FP_MODERATE_SPECIES.name() == SIM_FP_MODERATE_SPECIES
    assert main_window.SIM_FP_MODERATE_ANCESTRAL.name() == SIM_FP_MODERATE_ANCESTRAL
    assert main_window.SIM_FP_SEVERE_SPECIES.name() == SIM_FP_SEVERE_SPECIES
    assert main_window.SIM_FP_SEVERE_ANCESTRAL.name() == SIM_FP_SEVERE_ANCESTRAL
    assert main_window.SIM_FP_MODERATE.name() == SIM_FP_MODERATE
    assert main_window.SIM_FP_SEVERE.name() == SIM_FP_SEVERE
