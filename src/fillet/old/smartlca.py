"""Backward-compatibility shim — import from fillet.relic_lca instead.

This module re-exports everything from :mod:`fillet.relic_lca` under its
original names so that code written against the old ``smartlca`` module
continues to work without modification.  It will be removed in a future
release.
"""
from .relic_lca import *  # noqa: F401,F403
from .relic_lca import (
    RelicLCAClassifier,
    RelicLCAClassifier as SmartLCAClassifier,
    ReadAssignment,
    TaxonSummary,
    summarize_assignments,
    assignments_to_rows,
    summaries_to_rows,
    compute_read_damage,
    compute_damage_pattern,
    _RANK_LEVEL,
)

__all__ = [
    "RelicLCAClassifier",
    "SmartLCAClassifier",
    "ReadAssignment",
    "TaxonSummary",
    "summarize_assignments",
    "assignments_to_rows",
    "summaries_to_rows",
    "compute_read_damage",
    "compute_damage_pattern",
    "_RANK_LEVEL",
]
