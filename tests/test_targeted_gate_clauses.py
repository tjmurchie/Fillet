"""Targeted composite-gate clauses for plurality-collecting rows (2026-11 whole-read FP engagement):
  (1) min_composite_authenticity_v2_high_rank -- stricter v2 bar for internal rows above order rank whose
      direct reads are plurality calls (direct_lca_above_fraction >= composite_high_rank_min_lca_above_fraction);
  (2) plurality_collector_* -- remove any above-genus row whose direct reads are plurality calls AND a share of
      whose best raw hits lie outside the row;
Both are off by default (byte-identical output); the per-row fractions are always reported. Species/genus rows
are never touched (a species-level 'shadow row' clause was tested in the engagement and rejected).
"""
import pytest

from fillet.config import load_config
from fillet.relic_lca import ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxon, Taxonomy


def _tax():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "kingdom", "Metazoa"),
        "3": Taxon("3", "2", "superorder", "SuperA"),
        "4": Taxon("4", "3", "order", "OrdA"),
        "5": Taxon("5", "4", "family", "FamA"),
        "6": Taxon("6", "5", "genus", "GenA"),
        "7": Taxon("7", "6", "species", "GenA alpha"),
        "9": Taxon("9", "6", "species", "GenA sp. bucket"),
        "13": Taxon("13", "2", "superorder", "SuperB"),
        "14": Taxon("14", "13", "order", "OrdB"),
        "15": Taxon("15", "14", "family", "FamB"),
        "16": Taxon("16", "15", "genus", "GenB"),
        "17": Taxon("17", "16", "species", "GenB beta"),
    }
    t = Taxonomy(taxa)
    t._rebuild_children()
    return t


def _reads(taxid, n, lca, best, tag="r"):
    """n direct reads on *taxid*; candidate LCA *lca*; best raw hit *best* (a list cycles per read).
    Terminal damage 0.16 pooled (so v2 without coverage terms = (0.04 + 0.15) / 0.37 = 0.5135: above the
    production 0.50 bar, below a 0.60 bar); no subject coordinates."""
    out = []
    for i in range(n):
        b = best[i % len(best)] if isinstance(best, list) else best
        out.append(ReadAssignment(f"{tag}{taxid}_{i}", "s1", taxid, f"t{taxid}", "x", 1.0, 0.0, "assigned", "",
                                  1, 1, b, f"t{b}", 100.0, 99.0, 1.0, lca_taxid=lca,
                                  damage_ct_5p=0.16, damage_ga_3p=0.16, damage_score=0.16, damage_computable=True,
                                  damage_ct_denom=25, damage_ga_denom=25, damage_ct_count=4, damage_ga_count=4))
    return out


BASE_CFG = {"min_composite_authenticity": 0.20, "min_composite_authenticity_v2": 0.50, "min_composite_authenticity_v2_leaf": 0.35,
            "windows_rank_promote_threshold": 0.0}


def _run(reads, **extra):
    tax = _tax()
    log = {}
    rows = {r.taxid: r for r in summarize_assignments(tax, reads, config={"summary": dict(BASE_CFG, **extra)}, filter_removal_log=log)}
    return rows, {k[1]: v for k, v in log.items()}


def test_defaults_are_calibrated():
    """The high-rank bar is ON by default (0.60 / 0.25); the plurality collector stays off."""
    s = load_config(None)["summary"]
    assert s["min_composite_authenticity_v2_high_rank"] == 0.60
    assert s["composite_high_rank_min_lca_above_fraction"] == 0.25
    assert s["plurality_collector_min_direct_reads"] == 0
    assert "shadow_row_min_fraction" not in s


def test_row_fractions_are_reported():
    # superorder 3: 10 plurality reads (LCA = kingdom 2), 3 of them with the best hit outside (species 17)
    reads = _reads("3", 10, lca="2", best=["7", "7", "7", "7", "7", "7", "7", "17", "17", "17"]) + _reads("7", 10, lca="7", best="7")
    rows, _ = _run(reads)
    assert rows["3"].direct_lca_above_fraction == pytest.approx(1.0)
    assert rows["3"].direct_best_hit_outside_fraction == pytest.approx(0.3)
    assert rows["7"].direct_lca_above_fraction == 0.0
    assert rows["7"].direct_best_hit_outside_fraction == 0.0
    assert rows["3"].composite_authenticity_v2 == pytest.approx(0.19 / 0.37, abs=1e-6)


def test_high_rank_bar_removes_only_plurality_collecting_high_rank_rows():
    reads = (_reads("3", 10, lca="2", best="7") + _reads("7", 10, lca="7", best="7")        # SuperA: plurality calls, live descendant
             + _reads("13", 10, lca="13", best="17") + _reads("17", 10, lca="17", best="17")  # SuperB: LCA calls
             + _reads("4", 10, lca="2", best="7"))                                           # OrdA: plurality calls but rank = order
    rows, log = _run(reads)
    assert {"3", "13", "4"} <= set(rows), "all three pass the production 0.50 bar (v2 0.5135)"
    rows, log = _run(reads, min_composite_authenticity_v2_high_rank=0.60, composite_high_rank_min_lca_above_fraction=0.25)
    assert "3" not in rows and log["3"] == "min_composite_authenticity_v2_high_rank"
    assert "13" in rows, "LCA-call high-rank rows keep the production bar"
    assert "4" in rows, "order rank is not held to the high-rank bar"
    assert "7" in rows and "17" in rows, "species rows are untouched"
    # the clause fires only on INTERNAL rows: a high-rank row that is the last survivor keeps the leaf bar
    rows, log = _run(_reads("3", 10, lca="2", best="7"), min_composite_authenticity_v2_high_rank=0.60)
    assert "3" in rows


def test_plurality_collector_clause():
    collector = _reads("5", 100, lca="2", best=["7"] * 9 + ["17"])     # 10% best hits outside FamA
    honest = _reads("15", 100, lca="2", best="17")                      # plurality calls but every best hit inside
    reads = collector + honest + _reads("7", 10, lca="7", best="7") + _reads("17", 10, lca="17", best="17")
    rows, log = _run(reads)
    assert "5" in rows and "15" in rows
    rows, log = _run(reads, plurality_collector_min_direct_reads=100, plurality_collector_min_lca_above_fraction=0.5,
                     plurality_collector_min_best_hit_outside_fraction=0.03)
    assert "5" not in rows and log["5"] == "plurality_collector"
    assert "15" in rows, "no outside best hits -> not a collector"
    rows, log = _run(reads, plurality_collector_min_direct_reads=200)
    assert "5" in rows, "below the read floor the clause is inert"


def test_species_and_genus_rows_are_never_touched_by_the_clauses():
    """Both clauses live on the v2 (above-genus) side: a species-rank row with a 100% plurality /
    outside-best-hit signature is kept regardless of the knobs (species/genus rows stay v1-only)."""
    bucket = _reads("9", 100, lca="6", best="7")   # every best hit on the sister species 7
    reads = bucket + _reads("7", 60, lca="7", best="7")
    rows, log = _run(reads, min_composite_authenticity_v2_high_rank=0.99, plurality_collector_min_direct_reads=10,
                     plurality_collector_min_lca_above_fraction=0.5, plurality_collector_min_best_hit_outside_fraction=0.03)
    assert "9" in rows and "7" in rows
    assert rows["9"].direct_best_hit_outside_fraction == pytest.approx(1.0)
