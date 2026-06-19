"""Backward-compatibility shim — import from fillet.relic_lca_bayes instead.

This module re-exports everything from :mod:`fillet.relic_lca_bayes` under its
original names so that code written against the old ``smartlca_bayes`` module
continues to work without modification.  It will be removed in a future
release.
"""
from .relic_lca_bayes import *  # noqa: F401,F403
from .relic_lca_bayes import (
    BayesianRelicLCAClassifier,
    BayesianRelicLCAClassifier as BayesianSmartLCAClassifier,
    annotate_dirichlet_ci,
    estimate_taxon_damage_rates,
    compute_dirichlet_ci,
)

__all__ = [
    "BayesianRelicLCAClassifier",
    "BayesianSmartLCAClassifier",
    "annotate_dirichlet_ci",
    "estimate_taxon_damage_rates",
    "compute_dirichlet_ci",
]
