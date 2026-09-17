"""Canonical simulation-category hex color constants.

Single source of truth for the simulation-truth category colors, shared
between the interactive GUI (``gui/main_window.py``) and offline
figure-generation scripts (e.g. ``build_taxcomp_*.py``,
``build_investigation_summary*.py`` under the project's working directory).
These values were derived via a real OKLab/CVD-simulation validation pass
against the GUI's actual dark tree-canvas surface (see project memory's
pending-decisions item 24) and should be treated as authoritative -- do not
hand-pick alternate hex values in a consuming script; import them from here.

Deliberately plain strings, not ``QColor``/matplotlib objects: this module
must stay importable from a headless plotting script with no Qt dependency,
and from the Qt GUI, which wraps these in ``QColor(...)`` itself.

Scope note (project memory item 27 follow-up): TN and unclassified are
DELIBERATELY excluded here. Both the GUI (item 24) and the offline
build_taxcomp_*.py/build_investigation_summary*.py scripts independently
treat those two as non-categorical "status" colors rather than hue-identity
competitors -- offline scripts render TN as an inert light-grey/dotted-hatch
fill and unclassified as a cross-hatched grey, a different visual language
than a tree-node hue, by deliberate prior design decision (see comments at
each call site), not an oversight. Only the hue-identity categories that
actually need to agree between the two consumers live here.
"""

SIM_FP_MODERATE_SPECIES = "#a86e00"
SIM_FP_MODERATE_ANCESTRAL = "#cba55b"
SIM_FP_SEVERE_SPECIES = "#b40005"
SIM_FP_SEVERE_ANCESTRAL = "#dc6366"

# TP-side / near-TP categories (green family + distinct yellow-green hue).
# Previously hardcoded independently in build_investigation_summary*.py
# (#1a7a3c/#5fd48a/#a8c93a/#f0c94a -- the LAST of those, #a8c93a, is literally
# the old pre-refresh SIM_NEAR_TP value the item-24 palette refresh replaced)
# and had drifted from the GUI's current, CVD-validated values the same way
# the 4 FP colors above had.
SIM_TP_EXACT = "#36af88"
SIM_TP_CONSERVATIVE = "#1f936d"
SIM_PTP = "#097250"
SIM_NEAR_TP = "#6baa08"

# Aliases matching gui/main_window.py's own SIM_FP_MODERATE/SIM_FP_SEVERE
# (the "species" sub-category is the severity signal itself, so the
# un-split parent name aliases to it).
SIM_FP_MODERATE = SIM_FP_MODERATE_SPECIES
SIM_FP_SEVERE = SIM_FP_SEVERE_SPECIES

# Matches the key convention already used by the offline
# build_taxcomp_all*.py scripts.
FP_BUCKET_COLORS = {
    "FP_moderate_ancestral": SIM_FP_MODERATE_ANCESTRAL,
    "FP_severe_ancestral": SIM_FP_SEVERE_ANCESTRAL,
    "FP_moderate_species": SIM_FP_MODERATE_SPECIES,
    "FP_severe_species": SIM_FP_SEVERE_SPECIES,
}
