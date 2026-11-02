"""Per-mode classification parameter profiles for Fillet.

Each profile is a nested dict of config-section → key → value.  Values act as
*defaults* and are only applied when the corresponding key is not already set by
a user TOML config or an explicit CLI flag.  Profiles are loaded via
``apply_mode_profile()`` in cli.py.

Mode overview
-------------
bacteria-genome
    Targeted whole-genome bacterial DB (e.g. ``--ref-mode organelles-prokaryotes``).
    Enables stk filter, SES+windows filter, min-windows, and name suppression.
    STK filter (0.10) is safe because reads spread across the whole genome
    (stk ≈ 0.001–0.05 for genuine bacteria vs 0.10–1.0 for rRNA cross-hits).
    SES+windows (40K / 15) removes conserved-locus FPs that passed stk but have
    extreme read concentration on a few windows.
    Unsafe for mixed-kingdom datasets — use 'mixed' mode for those.

animal-mito
    Mitochondrial reference DB for animal samples.  STK filter enabled; SES/min-
    windows disabled because animal mito genomes are short (~16 kb) and reads
    naturally concentrate there.

plant-chloroplast
    Chloroplast reference DB for plant samples.  Analogous to animal-mito.

fungi-its
    ITS/barcode reference DB for fungi.  Relaxed filters — ITS amplicons are
    short and hits are inherently concentrated.

mixed
    Multi-kingdom DB (bacteria + eukaryotes).  Noise-node suppression only; no
    automatic stk or SES filters because TP eukaryote taxa can have high stk
    (organellar reads stacking on mito/chloroplast) and high SES.

auto (default)
    No profile applied; all settings come from TOML config and CLI flags.
"""
from __future__ import annotations
from typing import Any, Dict

# Type alias for a profile dict
_Profile = Dict[str, Dict[str, Any]]

BACTERIA_GENOME: _Profile = {
    "summary": {
        # Hard-remove taxa whose reads pile on one genomic locus.
        # Safe for targeted whole-genome bacterial DBs: genuine bacteria spread
        # reads across their ~2–10 Mb genome (stk 0.001–0.05).
        "max_stack_concentration_filter": 0.10,
        # Hard-remove taxa with very few distinct covered windows per reference.
        # Fish/vertebrate cross-hits cover only 1–2 windows despite low stk.
        "min_mean_windows_per_ref": 2.0,
        # Combined SES+windows filter catches conserved-locus FPs that passed
        # the stk filter.  Safe for bacteria-only; UNSAFE for mixed-kingdom.
        # Threshold sweep (Phase 1): max_windows=5 gives zero TP-exact losses;
        # values > 5 start removing genuine low-coverage bacterial TP-ancestors.
        "ses_combined_filter": 40000,
        "ses_combined_max_windows_per_ref": 5,
        # Soft rank-promotion: taxa with mean_windows_per_ref < threshold have their
        # direct reads zeroed so reads float to the nearest ancestor with broader
        # genomic coverage.  Threshold=1.2 catches clear single-window stacking FPs
        # (Eupercaria, Otophysi, etc.) without touching genuine TP ancestors at 1.4+.
        "windows_rank_promote_threshold": 1.2,
        # Remove NCBI bucket nodes ("X (in: Y)", "uncultured X", "env. samples").
        "suppress_unclassified_nodes": True,
    },
}

ANIMAL_MITO: _Profile = {
    "summary": {
        # Animal mito genomes are ~16 kb.  Reads from the target species spread
        # across the whole mitogenome; stk ≈ 0.05–0.15 (expected).
        # Cross-hit FPs from conserved mito loci have stk ≈ 0.30–1.0.
        "max_stack_concentration_filter": 0.25,
        # Do NOT enable SES/min-windows for organelle data — reads naturally
        # concentrate on a single short reference genome.
        "windows_rank_promote_threshold": 1.2,
        "suppress_unclassified_nodes": True,
    },
}

PLANT_CHLOROPLAST: _Profile = {
    "summary": {
        "max_stack_concentration_filter": 0.25,
        "windows_rank_promote_threshold": 1.2,
        "suppress_unclassified_nodes": True,
    },
}

FUNGI_ITS: _Profile = {
    "summary": {
        # ITS amplicons are ~500 bp; stk is naturally high.  Only remove
        # extreme pile-ups (stk ≥ 0.70) that indicate primer artefacts.
        "max_stack_concentration_filter": 0.70,
        "suppress_unclassified_nodes": True,
        # ITS references are too short for stk/SES to be discriminative;
        # min_reads is the primary quality gate.  ≥5 is a structural lower
        # bound: 1 read on a 1.2 kb ITS cannot produce a reliable signal.
        "min_reads_fungi": 5,
    },
}

MIXED: _Profile = {
    "summary": {
        # No automatic hard filters for mixed-kingdom data: eukaryote TP-ancestors
        # can have high stk (organellar stacking) and high SES (LCA nodes).
        # Name suppression is always safe.
        # Soft rank-promotion removes clear single-window stacking FPs (mean_wins<1.2)
        # without touching genuine broad-LCA ancestors (Rodentia ~1.44, Carnivora ~2.0+).
        "windows_rank_promote_threshold": 1.2,
        "suppress_unclassified_nodes": True,
    },
}

MODE_PROFILES: Dict[str, _Profile] = {
    "bacteria-genome": BACTERIA_GENOME,
    "animal-mito": ANIMAL_MITO,
    "plant-chloroplast": PLANT_CHLOROPLAST,
    "fungi-its": FUNGI_ITS,
    "mixed": MIXED,
    "auto": {},
}

_MODE_CHOICES = list(MODE_PROFILES.keys())
